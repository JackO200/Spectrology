/*
 * TRY lookup page controller.
 * Reads the user's spectral table and authorized TRY extract in-browser,
 * summarizes selected species-trait records, and downloads an aligned Y CSV.
 * This page deliberately does not contact the TRY service or upload user data.
 */
(() => {
  const $ = id => document.getElementById(id);
  const state = { spectra: null, tryIndex: new Map(), speciesNames: [], source: '' };
  const normalizeKey = value => String(value ?? '').normalize('NFKC').trim().replace(/\s+/g, ' ').toLowerCase();
  const numeric = value => value != null && String(value).trim() !== '' && Number.isFinite(Number(String(value).trim()));

  // Parse quoted delimited text without dependencies so the standalone page
  // works from an HTML file as well as from the local Spectrology launcher.
  function parseTable(text) {
    const first = text.split(/\r?\n/, 1)[0] || '';
    const delimiter = first.includes('\t') ? '\t' : first.includes(';') && !first.includes(',') ? ';' : ',';
    const records = []; let row = [], cell = '', quoted = false;
    for (let index = 0; index < text.length; index++) {
      const character = text[index];
      if (quoted) {
        if (character === '"' && text[index + 1] === '"') { cell += '"'; index++; }
        else if (character === '"') quoted = false;
        else cell += character;
      } else if (character === '"') quoted = true;
      else if (character === delimiter) { row.push(cell.trim()); cell = ''; }
      else if (character === '\n' || character === '\r') {
        if (character === '\r' && text[index + 1] === '\n') index++;
        row.push(cell.trim()); if (row.some(value => value !== '')) records.push(row);
        row = []; cell = '';
      } else cell += character;
    }
    row.push(cell.trim()); if (row.some(value => value !== '')) records.push(row);
    if (records.length < 2) throw new Error('File needs a header and at least one data row.');
    const headers = records[0].map((value, index) => value || `column_${index + 1}`);
    if (new Set(headers).size !== headers.length) throw new Error('Column names must be unique.');
    const rows = records.slice(1).map((values, index) => {
      if (values.length > headers.length && values.slice(headers.length).some(value => value !== '')) throw new Error(`Row ${index + 2} has extra values. Check delimiters and quotes.`);
      while (values.length < headers.length) values.push('');
      return Object.fromEntries(headers.map((header, column) => [header, values[column] ?? '']));
    });
    return { headers, rows };
  }
  async function readFile(file, progress) {
    const bytes = await file.arrayBuffer();
    let encoding = 'utf-8'; const view = new Uint8Array(bytes);
    if (view[0] === 0xff && view[1] === 0xfe) encoding = 'utf-16le';
    else if (view[0] === 0xfe && view[1] === 0xff) encoding = 'utf-16be';
    else if (file.name.toLowerCase().includes('try')) encoding = 'windows-1252';
    progress?.(`Reading ${file.name} · ${(file.size / 1e6).toFixed(1)} MB`);
    return new TextDecoder(encoding).decode(bytes);
  }
  function findColumn(headers, candidates) {
    const normalized = headers.map(value => value.toLowerCase().replace(/[^a-z0-9]/g, ''));
    for (const candidate of candidates) {
      const index = normalized.indexOf(candidate.toLowerCase().replace(/[^a-z0-9]/g, ''));
      if (index >= 0) return headers[index];
    }
    return '';
  }
  function setOptions(select, values, selected = '') {
    select.replaceChildren(...values.map(value => new Option(value, value)));
    if (values.includes(selected)) select.value = selected;
    select.disabled = values.length === 0;
  }
  function syncSpectralColumns() {
    const table = state.spectra; if (!table) return;
    const id = $('tryIdColumn').value;
    const isSpectralHeader = header => /^(?:band|b)[ _-]*\d+$/i.test(header) || /^(?:(?:wave(?:length)?|wl|x)[ _:-]*)?[+-]?(?:\d+(?:\.\d*)?|\.\d+)\s*(?:nm|nanometers?|um|µm|micrometers?|cm\s*(?:\^?-?1|⁻¹|−1))$/i.test(header);
    const columns = table.headers.filter(header => header !== id && !isSpectralHeader(header) && table.rows.some(row => String(row[header] ?? '').trim() !== ''));
    const preferred = columns.find(header => /(species|taxon|scientific.?name|accepted.?name|accspecies)/i.test(header));
    setOptions($('trySpeciesColumn'), columns, preferred || columns[0] || '');
    updateStatus();
  }
  function speciesEntry(query) { return state.tryIndex.get(normalizeKey(query)); }
  function updateStatus(message = '') {
    const ready = Boolean(state.spectra && state.tryIndex.size);
    const status = $('tryDataStatus');
    if (message) status.textContent = message;
    else if (ready) status.textContent = `Ready · ${state.spectra.rows.length.toLocaleString()} spectral rows · ${state.speciesNames.length.toLocaleString()} accepted TRY species · ${state.source}.`;
    const enabled = ready;
    $('tryIdColumn').disabled = !state.spectra;
    $('trySpeciesColumn').disabled = !state.spectra;
    $('trySpeciesQuery').disabled = !enabled;
    $('trySummary').disabled = !enabled;
    const idColumn = $('tryIdColumn');
    if (state.spectra && !idColumn.options.length) {
      const likely = state.spectra.headers.find(header => /^(sample_?id|plot_?id|specimen_?id|id)$/i.test(header)) || state.spectra.headers[0];
      setOptions(idColumn, state.spectra.headers, likely);
      syncSpectralColumns();
    }
    $('tryExport').disabled = !(ready && $('trySpeciesColumn').value && $('tryTraitSelect').value);
  }
  async function loadSpectra(file) {
    try {
      const table = parseTable(await readFile(file));
      const likely = table.headers.find(header => /^(sample_?id|plot_?id|specimen_?id|id)$/i.test(header)) || table.headers.find(header => !/^([+-]?(\d+(\.\d*)?|\.\d+))\s*(nm|um|µm|cm-?1)?$/i.test(header));
      if (!likely) throw new Error('Could not identify a sample ID column.');
      state.spectra = table; setOptions($('tryIdColumn'), table.headers, likely);
      $('trySpectraInfo').textContent = `${file.name} · ${table.rows.length.toLocaleString()} rows · ${table.headers.length} columns`;
      syncSpectralColumns(); updateStatus(`Spectral table loaded · ${table.rows.length.toLocaleString()} rows. Choose the sample ID and species columns.`);
    } catch (error) { state.spectra = null; updateStatus(`Spectral table could not be read: ${error.message}`); }
  }
  async function loadTry(file) {
    if (!file) return;
    if (file.size > 50 * 1024 * 1024) { updateStatus('TRY file exceeds the 50 MB browser lookup limit. Request or prepare a smaller filtered extract.'); return; }
    try {
      $('tryDataStatus').textContent = `Reading TRY extract · ${file.name}`;
      const table = parseTable(await readFile(file, message => { $('tryDataStatus').textContent = message; }));
      const speciesColumn = findColumn(table.headers, ['AccSpeciesName', 'acceptedSpeciesName', 'SpeciesName']);
      const speciesIdColumn = findColumn(table.headers, ['AccSpeciesID', 'acceptedSpeciesID']);
      const traitColumn = findColumn(table.headers, ['TraitName']);
      const standardValue = findColumn(table.headers, ['StdValue']);
      const originalValue = findColumn(table.headers, ['OrigValueStr']);
      const standardUnit = findColumn(table.headers, ['StdUnit']);
      const originalUnit = findColumn(table.headers, ['OrigUnitStr']);
      const datasetColumn = findColumn(table.headers, ['Dataset']);
      const referenceColumn = findColumn(table.headers, ['Reference']);
      const errorColumn = findColumn(table.headers, ['ErrorRisk']);
      if ((!speciesColumn && !speciesIdColumn) || !traitColumn || (!standardValue && !originalValue)) throw new Error('Expected accepted species name/ID, TraitName, and StdValue or OrigValueStr columns.');
      const index = new Map(), names = new Set();
      for (const row of table.rows) {
        const name = String(row[speciesColumn] || '').trim(), id = String(row[speciesIdColumn] || '').trim();
        const trait = String(row[traitColumn] || '').trim();
        if (!trait || (!name && !id)) continue;
        const raw = standardValue && numeric(row[standardValue]) ? row[standardValue] : row[originalValue];
        if (!numeric(raw)) continue;
        const unit = String((standardValue && numeric(row[standardValue]) ? row[standardUnit] : row[originalUnit]) || '').trim();
        const label = `${trait}${unit ? ` · ${unit}` : ''}`;
        const record = { value: Number(raw), unit, dataset: row[datasetColumn] || '', reference: row[referenceColumn] || '', errorRisk: row[errorColumn] || '' };
        for (const key of [name, id].filter(Boolean).map(normalizeKey)) {
          if (!index.has(key)) index.set(key, { name: name || id, traits: new Map() });
          const species = index.get(key);
          if (!species.traits.has(label)) species.traits.set(label, []);
          species.traits.get(label).push(record);
        }
        if (name) names.add(name);
      }
      state.tryIndex = index; state.speciesNames = [...names].sort((a, b) => a.localeCompare(b)); state.source = file.name;
      $('trySpeciesSuggestions').replaceChildren(...state.speciesNames.map(name => new Option(name, name)));
      $('trySpeciesResults').textContent = 'Enter a species name to inspect available numeric trait records.';
      $('tryDataStatus').textContent = `TRY index ready · ${state.speciesNames.length.toLocaleString()} accepted species · ${file.name}. Data remain in this browser session.`;
      updateStatus();
    } catch (error) { state.tryIndex.clear(); state.speciesNames = []; updateStatus(`TRY extract could not be indexed: ${error.message}`); }
  }
  function summary(values, method) {
    const sorted = values.map(record => record.value).filter(Number.isFinite).sort((a, b) => a - b);
    if (!sorted.length) return null;
    if (method === 'mean') return sorted.reduce((sum, value) => sum + value, 0) / sorted.length;
    const middle = Math.floor(sorted.length / 2);
    return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
  }
  function renderSpecies() {
    const query = $('trySpeciesQuery').value.trim(), entry = speciesEntry(query), select = $('tryTraitSelect');
    select.replaceChildren();
    if (!entry) { select.add(new Option('Choose a matching species first', '')); select.disabled = true; $('trySpeciesResults').textContent = state.tryIndex.size ? 'No exact accepted-name or species-ID match. Choose a suggestion and confirm its spelling.' : 'Load a TRY extract first.'; updateStatus(); return; }
    const traits = [...entry.traits.keys()].sort((a, b) => a.localeCompare(b));
    setOptions(select, traits, traits[0] || '');
    renderRecords(); updateStatus();
  }
  function renderRecords() {
    const entry = speciesEntry($('trySpeciesQuery').value), trait = $('tryTraitSelect').value;
    if (!entry || !trait) return;
    const records = entry.traits.get(trait) || [], value = summary(records, $('trySummary').value);
    const paragraph = document.createElement('p'); paragraph.className = 'try-summary-line';
    paragraph.textContent = `${entry.name} · ${trait} · ${$('trySummary').value}: ${value == null ? 'not available' : value.toPrecision(6)} · ${records.length.toLocaleString()} records`;
    const table = document.createElement('table'); table.className = 'try-record-table';
    table.innerHTML = '<thead><tr><th>Value</th><th>Unit</th><th>Dataset</th><th>Reference</th><th>Error risk</th></tr></thead>';
    const body = document.createElement('tbody');
    records.slice(0, 8).forEach(record => { const row = document.createElement('tr'); [record.value, record.unit || 'not reported', record.dataset || 'not reported', record.reference || 'not reported', record.errorRisk || 'not reported'].forEach(item => { const cell = document.createElement('td'); cell.textContent = String(item); row.append(cell); }); body.append(row); });
    table.append(body); $('trySpeciesResults').replaceChildren(paragraph, table); updateStatus();
  }
  function downloadResponse() {
    const spectral = state.spectra, idColumn = $('tryIdColumn').value, speciesColumn = $('trySpeciesColumn').value;
    const entry = speciesEntry($('trySpeciesQuery').value), trait = $('tryTraitSelect').value;
    if (!spectral || !entry || !trait) return;
    const lookup = new Map();
    for (const [key, species] of state.tryIndex) { const records = species.traits.get(trait); if (records?.length) lookup.set(key, summary(records, $('trySummary').value)); }
    const slug = trait.replace(/[^a-z0-9]+/gi, '_').replace(/^_|_$/g, '');
    const outputName = `TRY_${slug}_${$('trySummary').value}`;
    const rows = [[idColumn, speciesColumn, outputName], ...spectral.rows.map(row => [row[idColumn], row[speciesColumn], lookup.get(normalizeKey(row[speciesColumn])) ?? ''])];
    const quote = value => `"${String(value ?? '').replaceAll('"', '""')}"`;
    const csv = rows.map(row => row.map(quote).join(',')).join('\r\n');
    const link = document.createElement('a'); link.href = URL.createObjectURL(new Blob([csv], { type: 'text/csv;charset=utf-8' }));
    link.download = `spectrology_try_${slug}_${$('trySummary').value}.csv`; link.click(); setTimeout(() => URL.revokeObjectURL(link.href), 1000);
    const matched = rows.slice(1).filter(row => numeric(row[2])).length;
    $('tryApplyStatus').textContent = `Downloaded response CSV · ${matched.toLocaleString()} of ${spectral.rows.length.toLocaleString()} spectral rows have a matching trait value. Unmatched rows have a blank response.`;
  }
  $('trySpectraFile').addEventListener('change', event => { const file = event.target.files[0]; if (file) loadSpectra(file); });
  $('tryDataFile').addEventListener('change', event => { const file = event.target.files[0]; if (file) loadTry(file); });
  $('tryIdColumn').addEventListener('change', syncSpectralColumns);
  $('trySpeciesQuery').addEventListener('input', renderSpecies);
  $('tryTraitSelect').addEventListener('change', renderRecords);
  $('trySummary').addEventListener('change', renderRecords);
  $('tryExport').addEventListener('click', downloadResponse);
})();
