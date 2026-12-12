/* Local full-resolution map client: uploads model/scene, queues Rasterio prediction,
   and queries a small overview plus on-demand pixel/ROI spectra from the local service. */
(() => {
  const $ = id => document.getElementById(id);
  const ui = {
    service: $('mappingServiceStatus'), model: $('mappingModelFile'), modelStatus: $('mappingModelStatus'),
    scene: $('mappingSceneFile'), sceneStatus: $('mappingSceneStatus'), subdataset: $('mappingSubdataset'),
    response: $('mappingResponse'), output: $('mappingOutputName'), scale: $('mappingValueScale'),
    offset: $('mappingValueOffset'), orderConfirm: $('mappingBandOrderConfirm'),
    partialRange: $('mappingPartialRangeConfirm'), partialRangeLabel: $('mappingPartialRangeLabel'),
    sceneMetadata: $('mappingSceneMetadata'),
    run: $('runMappingJob'), readiness: $('mappingReadiness'), progress: $('mappingProgress'),
    progressBar: $('mappingProgressBar'), progressText: $('mappingProgressText'), complete: $('mappingComplete'),
    completeTitle: $('mappingCompleteTitle'), completeSummary: $('mappingCompleteSummary'), open: $('openMapInspector'),
    inspector: $('mapInspector'), title: $('inspectorTitle'), summary: $('inspectorSummary'),
    downloadMap: $('downloadPredictionMap'), downloadMetadata: $('downloadMapMetadata'),
    mapCanvas: $('mappingPreview'), mode: $('mapViewMode'), min: $('mapPreviewMin'), max: $('mapPreviewMax'),
    legendScale: $('mapPreviewLegendScale'), showPrediction: $('showPredictionMap'), showScene: $('showFalseColorScene'),
    valid: $('mapPreviewValid'), drawRoi: $('toggleRoiDraw'), finishRoi: $('finishRoi'), clearRoi: $('clearRoi'),
    pixelStatus: $('mapPixelStatus'), rawMetadata: $('mapRawMetadata'), metadata: $('mapMetadataDetails'),
    spectrumCanvas: $('mapSpectrumPlot'), spectrumTitle: $('inspectedSpectrumTitle'),
    spectrumLine: $('spectrumMetadataLine'), downloadSpectrum: $('downloadSpectrumCsv')
  };
  if (!ui.model) return;

  let localReady = false, model = null, modelFileName = '', uploadId = '', sceneInfo = null;
  let previousPartialRangePossible = false;
  let mapId = '', mapInfo = null, preview = null, previewData = null, scenePreviewData = null, mapDisplayMode = 'prediction';
  let drawingRoi = false, roiVertices = [], currentSpectrum = null, resizeObserver = null;

  function setService(message, kind = '') {
    ui.service.textContent = message;
    ui.service.className = `mapping-service-banner ${kind}`;
  }
  async function api(path, options = {}) {
    const response = await fetch(path, { cache: 'no-store', ...options });
    const contentType = response.headers.get('content-type') || '';
    const value = contentType.includes('application/json') ? await response.json() : null;
    if (!response.ok) throw new Error(value?.error || `Local Canopy service returned ${response.status}.`);
    return { response, value };
  }
  function setReadyMessage() {
    let message = 'Load a mapping model and a georeferenced spectral scene.';
    const modelBandCount = model?.spectral?.columns?.length || 0;
    const sceneBandCount = sceneInfo?.bands || 0;
    const modelValues = model?.spectral?.axis_values || [];
    const modelUnit = model?.spectral?.axis_unit;
    const modelNm = modelUnit === 'nm' ? modelValues : modelUnit === 'um' ? modelValues.map(value => value * 1000) : modelUnit === 'cm1' ? modelValues.map(value => value > 0 ? 1e7 / value : NaN) : [];
    const sceneRangeNm = sceneInfo?.wavelength_range_nm;
    const hasWavelengthMetadata = Boolean(sceneInfo?.wavelengths && sceneInfo.wavelengths.length === sceneBandCount && sceneRangeNm && modelNm.length === modelBandCount && modelNm.every(Number.isFinite));
    const wavelengthMatchPossible = Boolean(hasWavelengthMetadata && Math.min(...modelNm) >= sceneRangeNm[0] && Math.max(...modelNm) <= sceneRangeNm[1]);
    const partialRangePossible = Boolean(hasWavelengthMetadata && !wavelengthMatchPossible
      && Math.max(...modelNm) > sceneRangeNm[0] && Math.min(...modelNm) < sceneRangeNm[1]
      && ['none', 'center'].includes(model?.preprocessing));
    if (partialRangePossible && !previousPartialRangePossible && ui.partialRange) ui.partialRange.checked = true;
    previousPartialRangePossible = partialRangePossible;
    if (ui.partialRangeLabel) ui.partialRangeLabel.hidden = !partialRangePossible;
    if (!partialRangePossible && ui.partialRange) ui.partialRange.checked = false;
    const modelBandIndexes = hasWavelengthMetadata
      ? modelNm.map((value, index) => value >= sceneRangeNm[0] && value <= sceneRangeNm[1] ? index : -1).filter(index => index >= 0)
      : [];
    const bandOrderMatchPossible = Boolean(modelBandCount && sceneBandCount === modelBandCount);
    if (!localReady) message = 'Start Canopy with Canopy.command or Canopy.bat to enable local mapping.';
    else if (model && !model.additional_predictors?.length && !uploadId) message = 'Choose a georeferenced spectral scene.';
    else if (uploadId && sceneInfo && !sceneInfo.georeferenced) message = sceneInfo.georeferencing_note || 'This subdataset needs a CRS and affine transform.';
    else if (model?.additional_predictors?.length) message = 'This model includes field-level predictors; export a spectral-only calibration for raster mapping.';
    else if (model && sceneInfo && hasWavelengthMetadata && !wavelengthMatchPossible && partialRangePossible) message = ui.partialRange.checked
      ? `Shared-range mode selected: ${modelBandIndexes.length.toLocaleString()} of ${modelBandCount.toLocaleString()} calibration bands cover ${sceneRangeNm[0].toFixed(1)}–${sceneRangeNm[1].toFixed(1)} nm. Out-of-range bands will be omitted; validate this reduced-support prediction.`
      : `Calibration range ${Math.min(...modelNm).toFixed(1)}–${Math.max(...modelNm).toFixed(1)} nm exceeds sensor coverage (${sceneRangeNm[0].toFixed(1)}–${sceneRangeNm[1].toFixed(1)} nm). Select the shared-range option to continue without extrapolation.`;
    else if (model && sceneInfo && hasWavelengthMetadata && !wavelengthMatchPossible) message = `Calibration range ${Math.min(...modelNm).toFixed(1)}–${Math.max(...modelNm).toFixed(1)} nm exceeds sensor coverage (${sceneRangeNm[0].toFixed(1)}–${sceneRangeNm[1].toFixed(1)} nm). Re-export a calibration within sensor coverage; Canopy will not extrapolate.`;
    else if (model && sceneInfo && !wavelengthMatchPossible && !bandOrderMatchPossible) message = `Selected subdataset has ${sceneBandCount.toLocaleString()} band${sceneBandCount === 1 ? '' : 's'}; this model requires ${modelBandCount.toLocaleString()}. Choose the full reflectance cube or a calibration with matching spectral bands.`;
    else if (model && sceneInfo) message = wavelengthMatchPossible ? `${sceneBandCount === modelBandCount ? 'Bands align.' : 'Sensor bands will be interpolated to the calibration wavelength grid within the shared range.'} Confirm signal scaling, then map.` : 'Confirm exact band order to enable mapping.';
    ui.readiness.textContent = message;
    const scale = Number(ui.scale.value), offset = Number(ui.offset.value);
    ui.orderConfirm.disabled = !bandOrderMatchPossible || wavelengthMatchPossible;
    if (!bandOrderMatchPossible || wavelengthMatchPossible) ui.orderConfirm.checked = false;
    const spectralRangeConfirmed = wavelengthMatchPossible || (partialRangePossible && ui.partialRange.checked);
    ui.run.disabled = !(localReady && model && uploadId && sceneInfo?.georeferenced && !model.additional_predictors?.length && Number.isFinite(scale) && scale !== 0 && Number.isFinite(offset) && (spectralRangeConfirmed || (bandOrderMatchPossible && ui.orderConfirm.checked)));
  }
  async function checkService() {
    if (location.protocol === 'file:') {
      setService('Directly opening the HTML keeps browser PLSR available. Use the Canopy desktop launcher for full-resolution local mapping.', 'warning');
      setReadyMessage(); return;
    }
    try {
      const { value } = await api('/api/health');
      if (value.service !== 'canopy-local' || !value.rasterio?.available) throw new Error('Rasterio is unavailable in the local Canopy service.');
      localReady = true;
      ui.model.disabled = false; ui.scene.disabled = false;
      setService(`Local Rasterio engine ready · ${value.rasterio.version} / GDAL ${value.rasterio.gdal}. Full-size source and output stay on this computer.`, 'success');
    } catch (error) { setService(`${error.message} Launch Canopy.command or Canopy.bat from the project folder.`, 'warning'); }
    setReadyMessage();
  }
  function uploadScene(file) {
    return new Promise((resolve, reject) => {
      const request = new XMLHttpRequest(); request.open('POST', '/api/geospatial/uploads');
      request.setRequestHeader('Content-Type', 'application/octet-stream');
      request.setRequestHeader('X-Canopy-Filename', encodeURIComponent(file.name));
      request.upload.onprogress = event => { if (event.lengthComputable) ui.sceneStatus.textContent = `Uploading locally · ${Math.round(event.loaded / event.total * 100)}% · ${(file.size / 1e9).toFixed(2)} GB`; };
      request.onload = () => { let value = {}; try { value = JSON.parse(request.responseText); } catch {} request.status >= 200 && request.status < 300 ? resolve(value) : reject(new Error(value.error || `Upload failed (${request.status}).`)); };
      request.onerror = () => reject(new Error('Could not reach the local Canopy service.'));
      request.send(file);
    });
  }
  function populateSubdatasets(result) {
    ui.subdataset.replaceChildren();
    if (result.subdatasets?.length) result.subdatasets.forEach((name, index) => {
      const label = name.startsWith('CANOPY_TANAGER_ORTHO_SR::')
        ? 'Tanager ortho surface reflectance · complete spectral cube'
        : `${index + 1} · ${name}`;
      ui.subdataset.add(new Option(label, String(index + 1)));
    });
    else ui.subdataset.add(new Option('Root raster', '0'));
    if (result.preferred_subdataset) ui.subdataset.value = String(result.preferred_subdataset);
    ui.subdataset.disabled = false;
  }
  function populateMetadata(info) {
    sceneInfo = info.metadata;
    ui.sceneMetadata.replaceChildren(); ui.sceneMetadata.hidden = false;
    const rows = [
      ['Raster grid', `${Number(sceneInfo.width).toLocaleString()} × ${Number(sceneInfo.height).toLocaleString()} px`],
      ['Bands / data type', `${sceneInfo.bands} · ${[...new Set(sceneInfo.dtype || [])].map(type => { const count = (sceneInfo.dtype || []).filter(value => value === type).length; return count > 1 ? `${type} × ${count}` : type; }).join(', ')}`],
      ['CRS', sceneInfo.crs || 'Not reported'],
      ['Georeferencing source', sceneInfo.georeferencing_source || 'Not detected'],
      ['Affine transform', (sceneInfo.transform || []).map(value => Number(value).toPrecision(7)).join(', ')],
      ['Bounds', (sceneInfo.bounds || []).map(value => Number(value).toPrecision(7)).join(', ')],
      ['Wavelength metadata', sceneInfo.wavelengths ? `${sceneInfo.wavelengths.length} bands · ${sceneInfo.wavelength_unit || 'unit not reported'}` : 'Not detected'],
      ['Wavelength coverage', sceneInfo.wavelength_range_nm ? `${sceneInfo.wavelength_range_nm[0].toFixed(1)}–${sceneInfo.wavelength_range_nm[1].toFixed(1)} nm` : 'Not detected'],
      ['NoData', sceneInfo.nodata ?? 'Not reported']
    ];
    rows.forEach(([name, value]) => { const block = document.createElement('div'), term = document.createElement('dt'), desc = document.createElement('dd'); term.textContent = name; desc.textContent = value; block.append(term, desc); ui.sceneMetadata.append(block); });
    ui.sceneStatus.textContent = `${sceneInfo.georeferenced ? `Georeferenced raster ready${sceneInfo.georeferencing_source?.startsWith('Tanager') ? ' · Tanager HDF-EOS5 grid recovered' : ''}` : 'Affine georeferencing not detected'} · ${Number(sceneInfo.width).toLocaleString()} × ${Number(sceneInfo.height).toLocaleString()} · ${sceneInfo.bands} bands · ${info.filename}`;
    setReadyMessage();
  }
  async function inspectSubdataset() {
    if (!uploadId) return;
    ui.sceneStatus.textContent = 'Inspecting raster metadata without reading pixel values…'; sceneInfo = null;
    try { const { value } = await api(`/api/geospatial/uploads/${uploadId}?subdataset=${ui.subdataset.value}`); populateMetadata(value); }
    catch (error) { ui.sceneStatus.textContent = error.message; sceneInfo = null; setReadyMessage(); }
  }
  async function loadModel(file) {
    if (!file) return;
    if (file.size > 12 * 1024 * 1024) { model = null; ui.modelStatus.textContent = 'Model JSON exceeds the 12 MB safety limit.'; setReadyMessage(); return; }
    try {
      const parsed = JSON.parse(await file.text());
      if (parsed.format !== 'canopy-spatial-model' || parsed.version !== 1) throw new Error('Choose a Canopy reusable spatial model JSON.');
      if (!parsed.response_names?.length || !parsed.spectral?.columns?.length || !parsed.coefficients?.length) throw new Error('This model JSON is missing response, spectral band, or coefficient information.');
      model = parsed; modelFileName = file.name; previousPartialRangePossible = false;
      ui.response.replaceChildren(); parsed.response_names.forEach((name, index) => ui.response.add(new Option(name, String(index))));
      ui.response.disabled = false;
      ui.modelStatus.textContent = `${parsed.response_names.length} response(s) · ${parsed.spectral.columns.length} spectral bands · ${parsed.selected_components} components · ${parsed.preprocessing} preprocessing · ${file.name}`;
      if (parsed.additional_predictors?.length) ui.modelStatus.textContent += ' · raster mapping unavailable with additional covariates';
    } catch (error) { model = null; ui.response.disabled = true; ui.modelStatus.textContent = `Could not load model: ${error.message}`; }
    setReadyMessage();
  }
  ui.model.addEventListener('change', event => { const file = event.currentTarget.files?.[0]; event.currentTarget.value = ''; loadModel(file); });
  ui.scene.addEventListener('change', async event => {
    const file = event.currentTarget.files?.[0]; event.currentTarget.value = ''; if (!file || !localReady) return;
    uploadId = ''; sceneInfo = null; previousPartialRangePossible = false; ui.partialRange.checked = true; ui.sceneMetadata.hidden = true; ui.run.disabled = true;
    ui.sceneStatus.textContent = `Preparing local upload · ${(file.size / 1e9).toFixed(2)} GB…`;
    try {
      const result = await uploadScene(file); uploadId = result.upload_id; populateSubdatasets(result); await inspectSubdataset();
    } catch (error) { ui.sceneStatus.textContent = error.message; setReadyMessage(); }
  });
  // Make the visible scene card a true drop target for very large local files.
  const sceneDropCard = ui.scene.closest('.mapping-file-card');
  sceneDropCard?.addEventListener('dragover', event => { event.preventDefault(); sceneDropCard.classList.add('is-dragging'); });
  sceneDropCard?.addEventListener('dragleave', event => { if (!sceneDropCard.contains(event.relatedTarget)) sceneDropCard.classList.remove('is-dragging'); });
  sceneDropCard?.addEventListener('drop', event => {
    event.preventDefault(); sceneDropCard.classList.remove('is-dragging');
    const file = event.dataTransfer?.files?.[0];
    if (!file || !localReady) return;
    uploadId = ''; sceneInfo = null; previousPartialRangePossible = false; ui.partialRange.checked = true; ui.sceneMetadata.hidden = true; ui.run.disabled = true;
    ui.sceneStatus.textContent = `Preparing local upload · ${(file.size / 1e9).toFixed(2)} GB…`;
    uploadScene(file).then(result => {
      uploadId = result.upload_id; populateSubdatasets(result); return inspectSubdataset();
    }).catch(error => { ui.sceneStatus.textContent = error.message; setReadyMessage(); });
  });
  ui.subdataset.addEventListener('change', inspectSubdataset);
  [ui.scale, ui.offset, ui.orderConfirm, ui.partialRange].filter(Boolean).forEach(element => element.addEventListener('input', setReadyMessage));
  ui.response.addEventListener('change', setReadyMessage);

  async function startMapping() {
    const request = {
      upload_id: uploadId, subdataset: Number(ui.subdataset.value), model,
      model_name: modelFileName, response_index: Number(ui.response.value),
      output_name: ui.output.value || 'canopy_trait_prediction.tif',
      confirm_band_order: ui.orderConfirm.checked,
      allow_partial_spectral_range: Boolean(ui.partialRange?.checked),
      value_scale: Number(ui.scale.value), value_offset: Number(ui.offset.value)
    };
    ui.run.disabled = true; ui.progress.hidden = false; ui.complete.hidden = true;
    ui.progressBar.style.width = '2%'; ui.progressText.textContent = 'Validating model, wavelengths, georeferencing, and disk space…';
    try {
      const { value: queued } = await api('/api/geospatial/map-jobs', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(request) });
      let job;
      do {
        await new Promise(resolve => setTimeout(resolve, 1000));
        ({ value: job } = await api(`/api/geospatial/jobs/${queued.job_id}`));
        ui.progressBar.style.width = `${Math.max(2, job.progress || 0)}%`;
        ui.progressText.textContent = job.message || job.stage;
      } while (job.state === 'queued' || job.state === 'running');
      if (job.state !== 'complete') throw new Error(job.error || job.message || 'The local mapping job failed.');
      ui.completeTitle.textContent = job.filename;
      ui.completeSummary.textContent = `${job.summary.width.toLocaleString()} × ${job.summary.height.toLocaleString()} native pixels · ${job.summary.valid_pixels.toLocaleString()} valid predictions · ${job.summary.band_alignment} · ${job.summary.crs}`;
      ui.open.href = `mapping.html?map=${encodeURIComponent(job.job_id)}#mapInspector`;
      ui.complete.hidden = false; ui.progressBar.style.width = '100%'; ui.progressText.textContent = 'Full-resolution map complete. The original raster grid and georeferencing were retained.';
    } catch (error) { ui.progressText.textContent = `Mapping stopped: ${error.message}`; }
    finally { setReadyMessage(); }
  }
  ui.run.addEventListener('click', startMapping);

  function color(value, low, high) {
    const ramp = [[40, 78, 71], [81, 124, 89], [159, 177, 119], [219, 204, 145], [176, 113, 73]];
    const t = Math.max(0, Math.min(1, (value - low) / (high - low || 1))) * (ramp.length - 1), i = Math.floor(t), f = t - i, a = ramp[i], b = ramp[Math.min(i + 1, ramp.length - 1)];
    return [0, 1, 2].map(k => Math.round(a[k] * (1 - f) + b[k] * f));
  }
  function canvasSize(canvas, aspect = 2) {
    const width = Math.max(320, Math.floor(canvas.clientWidth || 700));
    const height = Math.max(160, Math.floor(width / aspect));
    if (canvas.width !== width || canvas.height !== height) { canvas.width = width; canvas.height = height; }
    return { width, height };
  }
  function drawPreview() {
    const displayData = mapDisplayMode === 'scene' && scenePreviewData ? scenePreviewData : previewData;
    if (!displayData) return;
    const canvas = ui.mapCanvas, { width, height } = canvasSize(canvas, displayData.width / displayData.height), ctx = canvas.getContext('2d');
    const overview = document.createElement('canvas'); overview.width = displayData.width; overview.height = displayData.height;
    overview.getContext('2d').putImageData(displayData.image, 0, 0);
    ctx.clearRect(0, 0, width, height); ctx.drawImage(overview, 0, 0, width, height);
    if (roiVertices.length) {
      ctx.beginPath(); roiVertices.forEach((point, index) => { const x = point[0] / previewData.sourceWidth * width, y = point[1] / previewData.sourceHeight * height; index ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
      if (!drawingRoi && roiVertices.length > 2) ctx.closePath(); ctx.strokeStyle = '#f0a46e'; ctx.lineWidth = 2; ctx.stroke();
      roiVertices.forEach(point => { ctx.beginPath(); ctx.arc(point[0] / previewData.sourceWidth * width, point[1] / previewData.sourceHeight * height, 4, 0, Math.PI * 2); ctx.fillStyle = '#fff1d9'; ctx.fill(); });
    }
  }
  function setMapDisplay(mode) {
    mapDisplayMode = mode;
    ui.showPrediction.classList.toggle('is-active', mode === 'prediction');
    ui.showPrediction.setAttribute('aria-pressed', String(mode === 'prediction'));
    ui.showScene.classList.toggle('is-active', mode === 'scene');
    ui.showScene.setAttribute('aria-pressed', String(mode === 'scene'));
    if (mode === 'prediction' && previewData) {
      ui.min.textContent = previewData.low.toPrecision(5); ui.max.textContent = previewData.high.toPrecision(5);
      ui.legendScale.hidden = false; ui.valid.textContent = `${mapInfo.summary.valid_pixels.toLocaleString()} valid predictions`;
      ui.pixelStatus.textContent = 'Prediction view. Click a pixel or draw a polygon ROI to inspect its source spectrum.';
      ui.mapCanvas.setAttribute('aria-label', 'Predicted trait map overview. Click a pixel to inspect its spectrum; draw an ROI to summarize an area.');
      drawPreview(); return;
    }
    if (scenePreviewData) {
      ui.min.textContent = 'Original scene'; ui.max.textContent = 'False-color display';
      ui.legendScale.hidden = true; ui.valid.textContent = scenePreviewData.composition;
      ui.pixelStatus.textContent = `Original scene composite · ${scenePreviewData.composition} · display stretch only; map values are unchanged.`;
      ui.mapCanvas.setAttribute('aria-label', 'False-color composite of the original spectral scene. Click a pixel to inspect its spectrum.');
      drawPreview(); return;
    }
    loadScenePreview();
  }
  async function loadScenePreview() {
    if (!mapInfo?.scene_preview_url) { ui.pixelStatus.textContent = 'Original-scene preview is unavailable for this map session.'; setMapDisplay('prediction'); return; }
    ui.showScene.disabled = true; ui.pixelStatus.textContent = 'Rendering a downsampled false-color overview from the original scene…';
    try {
      const { response } = await api(mapInfo.scene_preview_url), bytes = await response.arrayBuffer();
      const width = Number(response.headers.get('X-Canopy-width')), height = Number(response.headers.get('X-Canopy-height'));
      const sourceWidth = Number(response.headers.get('X-Canopy-source-width')), sourceHeight = Number(response.headers.get('X-Canopy-source-height'));
      const composition = response.headers.get('X-Canopy-composition') || 'False-color band composite';
      const image = new ImageData(new Uint8ClampedArray(bytes), width, height);
      scenePreviewData = { image, width, height, sourceWidth, sourceHeight, composition };
      if (mapDisplayMode !== 'scene') return;
      ui.min.textContent = 'Original scene'; ui.max.textContent = 'False-color display';
      ui.legendScale.hidden = true; ui.valid.textContent = composition;
      ui.pixelStatus.textContent = `Original scene composite · ${composition} · display stretch only; map values are unchanged.`;
      ui.mapCanvas.setAttribute('aria-label', 'False-color composite of the original spectral scene. Click a pixel to inspect its spectrum.');
      drawPreview();
    } catch (error) { if (mapDisplayMode === 'scene') { ui.pixelStatus.textContent = `Could not render original-scene preview: ${error.message}`; setMapDisplay('prediction'); } }
    finally { ui.showScene.disabled = false; }
  }
  async function loadInspector(id) {
    mapId = id; scenePreviewData = null; mapDisplayMode = 'prediction';
    ui.showPrediction.classList.add('is-active'); ui.showPrediction.setAttribute('aria-pressed', 'true');
    ui.showScene.classList.remove('is-active'); ui.showScene.setAttribute('aria-pressed', 'false');
    ui.inspector.hidden = false; ui.title.textContent = 'Loading prediction map…'; ui.pixelStatus.textContent = 'Reading overview and map metadata from the local service…';
    try {
      const { value } = await api(`/api/geospatial/maps/${id}`); mapInfo = value;
      ui.title.textContent = `Predicted ${value.summary.response}`;
      ui.summary.textContent = `${value.summary.width.toLocaleString()} × ${value.summary.height.toLocaleString()} pixels · CRS ${value.summary.crs} · ${value.summary.band_alignment}`;
      ui.downloadMap.href = value.download_url; ui.downloadMap.download = value.filename;
      ui.rawMetadata.textContent = JSON.stringify(value.summary, null, 2);
      ui.metadata.replaceChildren();
      const details = [
        ['Source scene', value.source_filename], ['Response', `${value.summary.response}${value.summary.response_unit ? ` (${value.summary.response_unit})` : ''}`],
        ['Native grid', `${value.summary.width.toLocaleString()} × ${value.summary.height.toLocaleString()} pixels`], ['Valid predictions', value.summary.valid_pixels.toLocaleString()],
        ['Prediction min / mean / max', `${value.summary.prediction_min.toPrecision(6)} / ${value.summary.prediction_mean.toPrecision(6)} / ${value.summary.prediction_max.toPrecision(6)}`],
        ['CRS', value.summary.crs], ['Bounds', value.summary.bounds.map(n => Number(n).toPrecision(7)).join(', ')],
        ['Signal scaling', `source × ${value.summary.value_scale} + ${value.summary.value_offset}`],
        ['PLSR details', `${value.model.selected_components} components · ${value.model.preprocessing} · ${value.model.training?.samples ?? 'unknown'} calibration samples`]
      ];
      details.forEach(([label, text]) => { const block = document.createElement('div'), term = document.createElement('dt'), desc = document.createElement('dd'); term.textContent = label; desc.textContent = String(text); block.append(term, desc); ui.metadata.append(block); });
      const { response } = await api(value.preview_url), bytes = await response.arrayBuffer();
      const width = Number(response.headers.get('X-Canopy-width')), height = Number(response.headers.get('X-Canopy-height'));
      const sourceWidth = Number(response.headers.get('X-Canopy-source-width')), sourceHeight = Number(response.headers.get('X-Canopy-source-height'));
      const values = new Float32Array(bytes), sorted = [...values].filter(Number.isFinite).sort((a, b) => a - b);
      if (!sorted.length) throw new Error('No finite map values could be shown.');
      const low = sorted[Math.floor((sorted.length - 1) * .02)], high = sorted[Math.floor((sorted.length - 1) * .98)] || low;
      const image = new ImageData(width, height);
      for (let index = 0; index < values.length; index++) {
        const value = values[index], offset = index * 4;
        if (!Number.isFinite(value) || value === -9999) { image.data[offset + 3] = 0; continue; }
        const rgb = color(value, low, high); image.data[offset] = rgb[0]; image.data[offset + 1] = rgb[1]; image.data[offset + 2] = rgb[2]; image.data[offset + 3] = 255;
      }
      previewData = { image, width, height, sourceWidth, sourceHeight, low, high };
      ui.min.textContent = low.toPrecision(5); ui.max.textContent = high.toPrecision(5); ui.valid.textContent = `${value.summary.valid_pixels.toLocaleString()} valid source pixels`;
      ui.legendScale.hidden = false;
      drawPreview(); ui.pixelStatus.textContent = 'Click a map pixel to inspect its spectrum, or draw a polygon ROI.';
      ui.inspector.scrollIntoView({ behavior: 'smooth', block: 'start' });
    } catch (error) { ui.pixelStatus.textContent = `Could not load map inspector: ${error.message}`; }
  }
  ui.showPrediction.addEventListener('click', () => setMapDisplay('prediction'));
  ui.showScene.addEventListener('click', () => setMapDisplay('scene'));
  function setSpectrum(data, title, subtitle, standardDeviation = null) {
    if (standardDeviation) data.standard_deviation = standardDeviation;
    currentSpectrum = data; ui.spectrumTitle.textContent = title; ui.spectrumLine.textContent = subtitle; ui.downloadSpectrum.disabled = false;
    drawSpectrum(data, standardDeviation);
  }
  function drawSpectrum(data, standardDeviation = null) {
    if (!data || !previewData) return;
    standardDeviation ||= data.standard_deviation || null;
    const canvas = ui.spectrumCanvas, { width, height } = canvasSize(canvas, 2.35), ctx = canvas.getContext('2d'), dpr = window.devicePixelRatio || 1;
    if (canvas.width !== Math.floor(canvas.clientWidth * dpr)) { canvas.width = Math.floor(canvas.clientWidth * dpr); canvas.height = Math.floor(canvas.clientHeight * dpr); }
    const w = canvas.width, h = canvas.height, values = data.spectrum || data.mean, xvalues = data.wavelengths;
    if (!values?.length) return;
    const dark = document.documentElement.dataset.theme === 'dark';
    const gridColor = dark ? '#435449' : '#dfe6df', tickColor = dark ? '#c0cec2' : '#718076';
    const axisColor = dark ? '#d7e2d8' : '#526457', lineColor = dark ? '#a6d0a9' : '#476e53';
    const xMin = Math.min(...xvalues), xMax = Math.max(...xvalues), min = Math.min(...values.map((v, i) => v - (standardDeviation?.[i] || 0)), ...values), max = Math.max(...values.map((v, i) => v + (standardDeviation?.[i] || 0)), ...values);
    const pad = { l: 58 * dpr, r: 16 * dpr, t: 18 * dpr, b: 38 * dpr }, x = value => pad.l + (value - xMin) / (xMax - xMin || 1) * (w - pad.l - pad.r), y = value => h - pad.b - (value - min) / (max - min || 1) * (h - pad.t - pad.b);
    ctx.clearRect(0, 0, w, h); ctx.font = `${12 * dpr}px sans-serif`; ctx.lineWidth = dpr; ctx.strokeStyle = gridColor; ctx.fillStyle = tickColor; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    for (let tick = 0; tick <= 4; tick++) { const value = min + (max - min) * tick / 4, yy = y(value); ctx.beginPath(); ctx.moveTo(pad.l, yy); ctx.lineTo(w - pad.r, yy); ctx.stroke(); ctx.fillText(Number(value.toPrecision(4)).toString(), pad.l - 8 * dpr, yy); }
    ctx.strokeStyle = lineColor; ctx.lineWidth = 2 * dpr; ctx.beginPath(); values.forEach((value, index) => { const px = x(xvalues[index]), py = y(value); index ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }); ctx.stroke();
    if (standardDeviation) { ctx.fillStyle = dark ? 'rgba(139, 190, 145, .24)' : 'rgba(113, 158, 119, .18)'; ctx.beginPath(); values.forEach((value, index) => { const py = y(value + standardDeviation[index]); index ? ctx.lineTo(x(xvalues[index]), py) : ctx.moveTo(x(xvalues[index]), py); }); for (let index = values.length - 1; index >= 0; index--) ctx.lineTo(x(xvalues[index]), y(values[index] - standardDeviation[index])); ctx.closePath(); ctx.fill(); ctx.strokeStyle = lineColor; ctx.lineWidth = 2 * dpr; ctx.beginPath(); values.forEach((value, index) => { const px = x(xvalues[index]), py = y(value); index ? ctx.lineTo(px, py) : ctx.moveTo(px, py); }); ctx.stroke(); }
    ctx.fillStyle = tickColor; ctx.textAlign = 'center'; ctx.textBaseline = 'alphabetic';
    for (let tick = 0; tick <= 4; tick++) { const value = xMin + (xMax - xMin) * tick / 4; ctx.fillText(Number(value.toPrecision(5)).toString(), x(value), h - 9 * dpr); }
    ctx.fillStyle = axisColor; ctx.fillText(data.wavelength_unit === 'nm' ? 'Wavelength (nm)' : data.wavelength_unit === 'cm1' ? 'Wavenumber (cm⁻¹)' : data.wavelength_unit === 'um' ? 'Wavelength (µm)' : 'Band coordinate', (pad.l + w - pad.r) / 2, h - 1 * dpr);
  }
  function pixelAtEvent(event) {
    const rect = ui.mapCanvas.getBoundingClientRect(), x = Math.max(0, Math.min(1, (event.clientX - rect.left) / rect.width)), y = Math.max(0, Math.min(1, (event.clientY - rect.top) / rect.height));
    return [Math.min(previewData.sourceWidth - 1, Math.floor(x * previewData.sourceWidth)), Math.min(previewData.sourceHeight - 1, Math.floor(y * previewData.sourceHeight))];
  }
  ui.mapCanvas.addEventListener('click', async event => {
    if (!previewData || !mapId) return;
    const [col, row] = pixelAtEvent(event);
    if (drawingRoi) { roiVertices.push([col + .5, row + .5]); ui.finishRoi.disabled = roiVertices.length < 3; ui.clearRoi.disabled = false; drawPreview(); ui.pixelStatus.textContent = `ROI vertex ${roiVertices.length} · pixel column ${col}, row ${row}`; return; }
    ui.pixelStatus.textContent = `Reading spectrum at row ${row}, column ${col}…`;
    try { const { value } = await api(`/api/geospatial/maps/${mapId}/pixel?row=${row}&col=${col}`); if (value.prediction == null) { ui.pixelStatus.textContent = `NoData at row ${row}, column ${col} · map coordinate ${Number(value.x).toPrecision(7)}, ${Number(value.y).toPrecision(7)} · ${value.crs}`; return; } setSpectrum({ spectrum: value.sampled_spectrum, wavelengths: value.wavelengths, wavelength_unit: value.wavelength_unit }, `Pixel spectrum · row ${row}, column ${col}`, `Predicted ${mapInfo.summary.response}: ${value.prediction.toPrecision(6)} · map coordinate ${Number(value.x).toPrecision(7)}, ${Number(value.y).toPrecision(7)} · ${value.crs}`); }
    catch (error) { ui.pixelStatus.textContent = error.message; }
  });
  ui.drawRoi.addEventListener('click', () => { drawingRoi = !drawingRoi; roiVertices = []; ui.drawRoi.textContent = drawingRoi ? 'Cancel ROI' : 'Draw ROI'; ui.mode.textContent = drawingRoi ? 'ADD ROI VERTICES' : 'CLICK A PIXEL'; ui.finishRoi.disabled = true; ui.clearRoi.disabled = true; ui.pixelStatus.textContent = drawingRoi ? 'Click vertices around the area, then choose Summarize ROI.' : 'Click a map pixel or draw a polygon ROI.'; drawPreview(); });
  ui.clearRoi.addEventListener('click', () => { roiVertices = []; ui.finishRoi.disabled = true; ui.clearRoi.disabled = true; drawPreview(); });
  ui.finishRoi.addEventListener('click', async () => {
    if (roiVertices.length < 3) return;
    ui.finishRoi.disabled = true; ui.pixelStatus.textContent = 'Streaming the selected ROI through local raster windows…';
    try {
      const { value } = await api(`/api/geospatial/maps/${mapId}/roi`, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify({ vertices: roiVertices }) });
      drawingRoi = false; ui.drawRoi.textContent = 'Draw ROI'; ui.mode.textContent = 'ROI SUMMARY';
      setSpectrum({ mean: value.mean, wavelengths: value.wavelengths, wavelength_unit: value.wavelength_unit }, 'Mean ROI spectrum', `${value.sample_count.toLocaleString()} valid pixel spectra · sampled every ${value.spatial_stride_x} px × ${value.spatial_stride_y} px · ${value.source_metadata.crs}`, value.standard_deviation);
      ui.pixelStatus.textContent = 'ROI summary complete. The mean and ±1 SD profile are shown below.';
    } catch (error) { ui.pixelStatus.textContent = error.message; }
    finally { ui.finishRoi.disabled = false; }
  });
  ui.downloadSpectrum.addEventListener('click', () => {
    if (!currentSpectrum) return;
    const values = currentSpectrum.spectrum || currentSpectrum.mean, sd = currentSpectrum.standard_deviation;
    const rows = [['coordinate', currentSpectrum.wavelength_unit, 'signal', ...(sd ? ['standard_deviation'] : [])], ...values.map((value, index) => [currentSpectrum.wavelengths[index], currentSpectrum.wavelength_unit, value, ...(sd ? [sd[index]] : [])])];
    const csv = rows.map(row => row.map(value => `"${String(value ?? '').replaceAll('"', '""')}"`).join(',')).join('\r\n');
    const link = document.createElement('a'), url = URL.createObjectURL(new Blob([csv], { type: 'text/csv' })); link.href = url; link.download = 'canopy_pixel_or_roi_spectrum.csv'; link.click(); setTimeout(() => URL.revokeObjectURL(url), 1500);
  });
  ui.downloadMetadata.addEventListener('click', () => { if (!mapInfo) return; const blob = new Blob([JSON.stringify(mapInfo, null, 2)], { type: 'application/json' }), link = document.createElement('a'), url = URL.createObjectURL(blob); link.href = url; link.download = 'canopy_spatial_map_metadata.json'; link.click(); setTimeout(() => URL.revokeObjectURL(url), 1500); });
  function handleLocation() { const id = new URLSearchParams(location.search).get('map'); if (id) loadInspector(id); }
  window.addEventListener('resize', () => { if (previewData) drawPreview(); if (currentSpectrum) drawSpectrum(currentSpectrum); });
  new MutationObserver(() => { if (currentSpectrum) drawSpectrum(currentSpectrum); }).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  checkService(); handleLocation();
})();
