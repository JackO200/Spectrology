(() => {
  const $ = selector => document.querySelector(selector);
  const ui = {
    engine: $('#traitEngineStatus'), service: $('#traitServiceStatus'), readiness: $('#traitReadiness'),
    browserNotice: $('#traitBrowserNotice'), setup: $('#traitSetup'),
    reference: $('#traitReferenceFile'), unknown: $('#traitUnknownFile'), referenceInfo: $('#traitReferenceInfo'),
    unknownInfo: $('#traitUnknownInfo'), traitOptions: $('#traitTargetOptions'), selectAllTraits: $('#selectAllTraitTargets'), clearTraits: $('#clearTraitTargets'), preprocessing: $('#traitPreprocess'),
    sampleColumn: $('#traitSampleColumn'), profile: $('#traitWavelengthProfile'), reflectance: $('#traitConfirmReflectance'),
    run: $('#runTraitPrediction'), progress: $('#traitProgress'), progressBar: $('#traitProgressBar'),
    progressText: $('#traitProgressText'), results: $('#traitResults'), resultTitle: $('#traitResultTitle'),
    resultSummary: $('#traitResultSummary'), metrics: $('#traitResultMetrics'),
    downloadCsv: $('#downloadTraitPredictions'), downloadModel: $('#downloadTraitModel')
  };
  let referenceUpload = null, unknownUpload = null, lastResult = null;
  const traits = [
    ['cab', 'Leaf total chlorophyll a+b · Cab', 'µg/cm²'],
    ['cw', 'Equivalent water thickness · Cw', 'cm'],
    ['LAI', 'Leaf area index · LAI', 'm²/m²'],
    ['cm', 'Leaf mass per area · Cm', 'g/cm²'],
    ['cp', 'Leaf protein · Cp', 'g/cm²'],
    ['car', 'Carotenoids · Car', 'µg/cm²'],
    ['anth', 'Anthocyanins · Anth', 'µg/cm²'],
    ['cbc', 'Carbon-based constituents · Cbc = Cm − Cp', 'g/cm²']
  ];
  function buildTraitOptions() {
    ui.traitOptions.replaceChildren();
    if (!referenceUpload) {
      const note = document.createElement('span'); note.className = 'response-empty';
      note.textContent = 'Upload the labeled GreenHyperSpectra trait reference to load available response variables.';
      ui.traitOptions.append(note); ui.selectAllTraits.disabled = true; ui.clearTraits.disabled = true;
      return;
    }
    ui.selectAllTraits.disabled = false; ui.clearTraits.disabled = false;
    traits.forEach(([key, labelText, unit], index) => {
      const label = document.createElement('label'), input = document.createElement('input'), text = document.createElement('span');
      label.className = `trait-model-option${index === 0 ? ' is-selected' : ''}`;
      input.type = 'checkbox'; input.value = key; input.checked = index === 0; input.disabled = false;
      text.textContent = `${labelText} (${unit})`;
      input.addEventListener('change', () => { label.classList.toggle('is-selected', input.checked); ready(); });
      label.append(input, text); ui.traitOptions.append(label);
    });
  }
  function selectedTraits() { return [...ui.traitOptions.querySelectorAll('input[type="checkbox"]:checked')].map(input => input.value); }
  function setTraitSelection(selected) {
    ui.traitOptions.querySelectorAll('input[type="checkbox"]').forEach(input => { input.checked = selected; input.closest('label')?.classList.toggle('is-selected', selected); });
    ready();
  }

  function setStatus(element, message, kind = '') {
    element.textContent = message;
    element.dataset.state = kind;
  }
  function formatBytes(size) {
    if (size < 1024 * 1024) return `${(size / 1024).toFixed(0)} KB`;
    return `${(size / (1024 * 1024)).toFixed(1)} MB`;
  }
  function ready() {
    const tanagerProfile = ui.profile.value === 'tanager1';
    const selected = selectedTraits(), canRun = Boolean(referenceUpload && selected.length && (unknownUpload || tanagerProfile) && ui.reflectance.checked);
    ui.run.disabled = !canRun;
    ui.run.firstChild.textContent = unknownUpload ? 'Fit reference and predict ' : tanagerProfile ? 'Fit reference and prepare mapping model ' : 'Fit reference and predict ';
    ui.readiness.textContent = !referenceUpload ? 'Select the labeled GreenHyperSpectra CSV.'
      : !selected.length ? 'Select at least one trait to estimate.'
      : !unknownUpload && !tanagerProfile ? 'Upload point spectra for sample predictions, or choose Tanager-1 scene mapping to prepare a scene model.'
        : !ui.reflectance.checked ? 'Confirm that uploaded values are reflectance with wavelength headers in nm.'
          : unknownUpload ? `Ready to fit ${selected.length} trait${selected.length === 1 ? '' : 's'} and predict the uploaded point spectra.` : `Ready to fit ${selected.length} trait${selected.length === 1 ? '' : 's'} and prepare a Tanager-1 mapping model. Upload the scene on Full-resolution mapping.`;
  }
  function upload(file, statusElement) {
    return new Promise((resolve, reject) => {
      const request = new XMLHttpRequest();
      request.open('POST', '/api/trait-prediction/files');
      request.setRequestHeader('X-Spectrology-Filename', encodeURIComponent(file.name));
      request.upload.onprogress = event => {
        if (event.lengthComputable) statusElement.textContent = `Uploading ${file.name} · ${Math.round(event.loaded / event.total * 100)}%`;
      };
      request.onerror = () => reject(new Error('Upload failed. Confirm Spectrology Local is running and try again.'));
      request.onload = () => {
        let body;
        try { body = JSON.parse(request.responseText); } catch { reject(new Error('The local service returned an unreadable upload response.')); return; }
        if (request.status < 200 || request.status >= 300) { reject(new Error(body.error || `Upload failed (${request.status}).`)); return; }
        resolve(body);
      };
      request.send(file);
    });
  }
  async function selectFile(file, role) {
    const status = role === 'reference' ? ui.referenceInfo : ui.unknownInfo;
    const short = role === 'reference' ? 'referenceUpload' : 'unknownUpload';
    try {
      setStatus(status, `Uploading ${file.name} · ${formatBytes(file.size)}…`);
      const uploaded = await upload(file, status);
      if (role === 'reference') referenceUpload = uploaded; else unknownUpload = uploaded;
      if (role === 'reference') buildTraitOptions();
      setStatus(status, `${uploaded.filename} · ${formatBytes(uploaded.bytes)} · stored temporarily on this computer`, 'success');
      setStatus(ui.service, 'Both tables are ready for local processing.', 'success');
    } catch (error) {
      if (role === 'reference') { referenceUpload = null; buildTraitOptions(); } else unknownUpload = null;
      setStatus(status, error.message, 'error');
      setStatus(ui.service, error.message, 'error');
    }
    ready();
  }
  function renderMetrics(result) {
    ui.metrics.replaceChildren();
    const items = [];
    for (const trait of result.traits) {
      const metric = result.trait_metrics[trait.key];
      const r2 = Number.isFinite(metric.nested_grouped_cv_r2) ? metric.nested_grouped_cv_r2.toFixed(3) : 'Not defined';
      items.push([`${trait.label} · nested grouped CV predictive R² (unitless)`, r2]);
      items.push([`${trait.label} · nested grouped CV RMSE`, `${metric.nested_grouped_cv_rmse.toPrecision(4)} ${trait.unit}`]);
    }
    items.push(['Reference samples', result.metrics.training_rows.toLocaleString()]);
    items.push(['Held-out data sources', result.metrics.group_count.toLocaleString()]);
    items.push(['Shared PLSR components', result.metrics.components.toLocaleString()]);
    items.push(['Shared wavelengths', `${result.wavelengths} · ${result.wavelength_min.toFixed(0)}–${result.wavelength_max.toFixed(0)} nm`]);
    for (const [label, value] of items) {
      const card = document.createElement('div'); card.className = 'metric';
      const name = document.createElement('label'); name.textContent = label;
      const output = document.createElement('strong'); output.textContent = value;
      card.append(name, output); ui.metrics.append(card);
    }
  }
  function download(filename, content, mime) {
    const url = URL.createObjectURL(new Blob([content], { type: mime }));
    const link = document.createElement('a'); link.href = url; link.download = filename; link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  async function run() {
    ui.run.disabled = true; ui.results.hidden = true; ui.progress.hidden = false;
    ui.progressBar.style.width = '12%';
    ui.progressText.textContent = 'Running nested source-grouped validation locally; larger reference tables can take a few minutes.';
    setStatus(ui.service, 'Fitting and validating the reference model on this computer…');
    try {
      const response = await fetch('/api/trait-prediction/run', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          reference_upload_id: referenceUpload.upload_id,
          unknown_upload_id: unknownUpload?.upload_id || null,
          traits: selectedTraits(), preprocessing: ui.preprocessing.value,
          sample_column: ui.sampleColumn.value.trim() || null,
          wavelength_profile: ui.profile.value
        })
      });
      ui.progressBar.style.width = '85%';
      const result = await response.json();
      if (!response.ok) throw new Error(result.error || `Prediction failed (${response.status}).`);
      lastResult = result;
      ui.progressBar.style.width = '100%';
      const traitNames = (result.traits || []).map(trait => `${trait.label} (${trait.unit})`).join('; ');
      ui.resultTitle.textContent = result.unknown_spectra ? `${result.trait_count} TRAIT PREDICTIONS READY` : `${result.trait_count} TRAIT MAPPING MODEL READY`;
      ui.resultSummary.textContent = result.unknown_spectra
        ? `${traitNames}. ${result.unknown_spectra.toLocaleString()} spectra predicted from ${result.unknown_filename}; ${result.dropped_unknown_rows.toLocaleString()} incomplete rows were omitted. The multi-response model used ${result.metrics.training_rows.toLocaleString()} rows from ${result.metrics.group_count} source datasets and ${result.metrics.components} shared PLSR components. ${result.note}`
        : `${traitNames}. Mapping model prepared for ${result.wavelengths} retained Tanager-1 bands (${result.wavelength_min.toFixed(0)}–${result.wavelength_max.toFixed(0)} nm). The model used ${result.metrics.training_rows.toLocaleString()} labeled rows from ${result.metrics.group_count} source datasets and ${result.metrics.components} shared PLSR components. Download this JSON, then upload it with your georeferenced scene on Full-resolution mapping. ${result.note}`;
      ui.downloadCsv.disabled = !result.unknown_spectra;
      renderMetrics(result);
      ui.results.hidden = false;
      setStatus(ui.service, 'Trait predictions are ready. Download the CSV or mapping model before closing Spectrology.', 'success');
    } catch (error) {
      setStatus(ui.service, error.message, 'error');
      ui.progressText.textContent = error.message;
    } finally {
      setTimeout(() => { ui.progress.hidden = true; }, 500);
      ready();
    }
  }
  async function init() {
    buildTraitOptions();
    try {
      const response = await fetch('/api/health', { cache: 'no-store' });
      if (!response.ok) throw new Error('Local service unavailable. Start Spectrology.command or Spectrology.bat.');
      const health = await response.json();
      if (health.service !== 'spectrology-local') throw new Error('GreenHyperSpectra trait prediction requires Spectrology Local.');
      ui.engine.textContent = 'LOCAL ENGINE READY';
      ui.engine.classList.add('is-ready');
      ui.service.textContent = `Spectrology Local ${health.version} is ready. The labeled reference (about 174 MB) and your spectra are processed on this computer.`;
      ui.reference.disabled = false; ui.unknown.disabled = false;
      ui.preprocessing.disabled = false; ui.profile.disabled = false;
    } catch (error) {
      ui.engine.textContent = 'LOCAL ENGINE REQUIRED';
      ui.service.textContent = error.message;
      ui.browserNotice.hidden = false;
      ui.setup.hidden = true;
    }
    ui.reference.addEventListener('change', () => { if (ui.reference.files[0]) selectFile(ui.reference.files[0], 'reference'); });
    ui.unknown.addEventListener('change', () => { if (ui.unknown.files[0]) selectFile(ui.unknown.files[0], 'unknown'); });
    ui.reflectance.addEventListener('change', ready);
    ui.profile.addEventListener('change', ready);
    ui.selectAllTraits.addEventListener('click', () => setTraitSelection(true));
    ui.clearTraits.addEventListener('click', () => setTraitSelection(false));
    ui.run.addEventListener('click', run);
    ui.downloadCsv.addEventListener('click', () => {
      if (lastResult) download(`spectrology_${lastResult.trait_keys.join('_')}_putative_predictions.csv`, lastResult.predictions_csv, 'text/csv');
    });
    ui.downloadModel.addEventListener('click', () => {
      if (lastResult) download(`spectrology_${lastResult.trait_keys.join('_')}_greenhyperspectra_mapping_model.json`, JSON.stringify(lastResult.mapping_model, null, 2), 'application/json');
    });
  }
  init();
})();
