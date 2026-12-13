/* Local scene job client: uploads one selected file, inspects subdatasets, queues preparation, and polls progress. */
(() => {
  const byId = id => document.getElementById(id);
  const elements = {
    banner: byId('localServiceBanner'), file: byId('localRasterFile'), uploadMeta: byId('localUploadMeta'),
    subdataset: byId('localSubdataset'), outputName: byId('localOutputName'), factor: byId('localFactor'),
    resampling: byId('localResampling'), bands: byId('localBands'), minX: byId('localMinX'), minY: byId('localMinY'),
    maxX: byId('localMaxX'), maxY: byId('localMaxY'), clearBounds: byId('clearLocalBounds'),
    metadata: byId('localRasterMetadata'), prepare: byId('localPrepareButton'), state: byId('localJobState'),
    message: byId('localJobMessage'), progress: byId('localJobProgress'), bar: byId('localJobProgressBar'),
    progressText: byId('localJobProgressText'), result: byId('localJobResult'), resultTitle: byId('localJobResultTitle'),
    resultSummary: byId('localJobResultSummary'), download: byId('localJobDownload')
  };
  if (!elements.file) return;

  let localReady = false;
  let uploadId = '';
  let uploadMetadata = null;

  function status(message, kind = '') {
    elements.banner.textContent = message;
    elements.banner.className = `local-service-banner ${kind}`;
  }
  function setBusy(busy, label = '') {
    elements.file.disabled = busy || !localReady;
    elements.subdataset.disabled = busy || !uploadId;
    elements.prepare.disabled = busy || !localReady || !uploadId || !uploadMetadata;
    elements.state.textContent = label || (busy ? 'WORKING' : localReady ? 'READY' : 'SERVICE OFF');
  }
  async function api(path, options = {}) {
    const response = await fetch(path, { cache: 'no-store', ...options });
    const value = await response.json().catch(() => ({}));
    if (!response.ok) throw new Error(value.error || `Local service returned ${response.status}.`);
    return value;
  }
  function uploadFile(file) {
    return new Promise((resolve, reject) => {
      const request = new XMLHttpRequest();
      request.open('POST', '/api/geospatial/uploads');
      request.setRequestHeader('Content-Type', 'application/octet-stream');
      request.setRequestHeader('X-Spectrology-Filename', encodeURIComponent(file.name));
      request.upload.onprogress = event => {
        if (event.lengthComputable) elements.uploadMeta.textContent = `Sending to local service · ${Math.round(event.loaded / event.total * 100)}% · ${(file.size / 1e9).toFixed(2)} GB`;
      };
      request.onload = () => {
        let value = {};
        try { value = JSON.parse(request.responseText); } catch {}
        if (request.status >= 200 && request.status < 300) resolve(value);
        else reject(new Error(value.error || `Local upload failed (${request.status}).`));
      };
      request.onerror = () => reject(new Error('Could not connect to the local processing service. Start Spectrology.command and retry.'));
      request.send(file);
    });
  }
  function showMetadata(info) {
    const metadata = info.metadata;
    uploadMetadata = metadata;
    elements.metadata.hidden = false;
    const fields = [
      ['Raster dimensions', `${Number(metadata.width).toLocaleString()} × ${Number(metadata.height).toLocaleString()} px`],
      ['Bands / type', `${metadata.bands} · ${metadata.dtype.join(', ')}`],
      ['CRS', metadata.crs || 'Not reported'],
      ['Extent', metadata.bounds.map(value => Number(value).toPrecision(7)).join(', ')],
      ['Pixel transform', metadata.transform.map(value => Number(value).toPrecision(6)).join(', ')],
      ['NoData', metadata.nodata ?? 'Not reported']
    ];
    elements.metadata.replaceChildren();
    fields.forEach(([label, value]) => {
      const item = document.createElement('div');
      const term = document.createElement('dt'); term.textContent = label;
      const detail = document.createElement('dd'); detail.textContent = value;
      item.append(term, detail); elements.metadata.append(item);
    });
    const [minx, miny, maxx, maxy] = metadata.bounds.map(Number);
    elements.minX.value = minx; elements.minY.value = miny; elements.maxX.value = maxx; elements.maxY.value = maxy;
    elements.message.textContent = `${info.filename} · ${Number(metadata.width).toLocaleString()} × ${Number(metadata.height).toLocaleString()} · ${metadata.bands} bands · CRS ${metadata.crs || 'not reported'}`;
    elements.prepare.disabled = false;
  }
  async function inspectSelectedSubdataset() {
    if (!uploadId) return;
    setBusy(true, 'INSPECTING');
    elements.metadata.hidden = true;
    elements.message.textContent = 'Reading raster metadata only…';
    try {
      const result = await api(`/api/geospatial/uploads/${uploadId}?subdataset=${elements.subdataset.value}`);
      showMetadata(result);
    } catch (error) {
      uploadMetadata = null;
      elements.prepare.disabled = true;
      elements.message.textContent = error.message;
    } finally { setBusy(false); }
  }
  async function checkService() {
    if (location.protocol === 'file:') {
      status('Directly opening index.html still supports browser PLSR. To start Python/Rasterio, double-click Spectrology.command (macOS/Linux) or Spectrology.bat (Windows); a browser page cannot launch a local process.', 'warning');
      elements.message.textContent = 'Start Spectrology with its local launcher, then return to this processing page.';
      elements.state.textContent = 'LAUNCHER REQUIRED';
      return;
    }
    try {
      const info = await api('/api/health');
      if (info.service !== 'spectrology-local') throw new Error('This is the static browser version, not the local Spectrology service.');
      if (!info.rasterio?.available) throw new Error('The local web app is running, but Rasterio is missing. Start with Spectrology.command to install its optional local dependency.');
      localReady = true;
      elements.file.disabled = false;
      elements.state.textContent = 'LOCAL READY';
      status(`Local engine ready · Rasterio ${info.rasterio.version} · GDAL ${info.rasterio.gdal} · files stay on this computer.`, 'success');
      elements.message.textContent = 'Choose a large HDF5, NetCDF, or GeoTIFF scene to inspect it locally.';
    } catch (error) {
      status(`${error.message} Use Spectrology.command or Spectrology.bat in the project folder to launch the local app.`, 'warning');
      elements.message.textContent = 'The HTML page cannot start Python itself; the launcher starts the local service and opens Spectrology.';
      elements.state.textContent = 'SERVICE OFF';
    }
  }

  elements.file.addEventListener('change', async () => {
    const file = elements.file.files?.[0];
    if (!file || !localReady) return;
    setBusy(true, 'UPLOADING');
    uploadId = ''; uploadMetadata = null;
    elements.result.hidden = true;
    elements.metadata.hidden = true;
    elements.uploadMeta.textContent = `Uploading ${(file.size / 1e9).toFixed(2)} GB to this computer…`;
    elements.message.textContent = 'The local service is storing the source file temporarily; large uploads may take a while.';
    try {
      const result = await uploadFile(file);
      uploadId = result.upload_id;
      const subdatasets = result.subdatasets || [];
      elements.subdataset.replaceChildren();
      if (subdatasets.length) subdatasets.forEach((name, index) => elements.subdataset.add(new Option(`${index + 1} · ${name}`, String(index + 1))));
      else elements.subdataset.add(new Option('Root raster', '0'));
      elements.subdataset.disabled = false;
      elements.uploadMeta.textContent = `${result.filename} · ${(result.bytes / 1e9).toFixed(2)} GB stored in temporary local workspace · ${subdatasets.length} subdatasets`;
      await inspectSelectedSubdataset();
    } catch (error) {
      elements.uploadMeta.textContent = error.message;
      elements.message.textContent = error.message;
      elements.state.textContent = 'UPLOAD FAILED';
    } finally {
      elements.file.disabled = false;
      elements.prepare.disabled = !uploadMetadata;
      elements.file.value = '';
    }
  });
  elements.subdataset.addEventListener('change', inspectSelectedSubdataset);
  elements.clearBounds.addEventListener('click', () => {
    [elements.minX, elements.minY, elements.maxX, elements.maxY].forEach(input => { input.value = ''; });
  });
  elements.prepare.addEventListener('click', async () => {
    if (!uploadId || !uploadMetadata) return;
    const boundValues = [elements.minX.value, elements.minY.value, elements.maxX.value, elements.maxY.value];
    const bounds = boundValues.every(value => value !== '') ? boundValues.map(Number) : null;
    if (boundValues.some(value => value !== '') && !bounds) {
      elements.message.textContent = 'Enter all four crop bounds, or clear all fields to use the full extent.';
      return;
    }
    const request = {
      upload_id: uploadId, subdataset: Number(elements.subdataset.value),
      output_name: elements.outputName.value || 'spectrology_prepared_scene.tif',
      factor: Number(elements.factor.value), resampling: elements.resampling.value,
      bands: elements.bands.value.trim(), bounds
    };
    setBusy(true, 'QUEUED');
    elements.result.hidden = true;
    elements.progress.hidden = false;
    elements.bar.style.width = '3%';
    elements.progressText.textContent = 'Validating the selected subdataset and queueing a local job…';
    elements.message.textContent = 'Spectrology is preparing the selected raster windows.';
    try {
      const queued = await api('/api/geospatial/jobs', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(request) });
      let job;
      do {
        await new Promise(resolve => setTimeout(resolve, 900));
        job = await api(`/api/geospatial/jobs/${queued.job_id}`);
        elements.state.textContent = job.state.toUpperCase();
        elements.bar.style.width = `${Math.max(3, job.progress || 0)}%`;
        elements.progressText.textContent = job.message || job.stage;
      } while (job.state === 'queued' || job.state === 'running');
      if (job.state !== 'complete') throw new Error(job.error || job.message || 'The local raster job did not complete.');
      const result = job.summary;
      elements.resultTitle.textContent = job.filename;
      elements.resultSummary.textContent = `${result.source_width.toLocaleString()} × ${result.source_height.toLocaleString()} source pixels → ${result.output_width.toLocaleString()} × ${result.output_height.toLocaleString()} output · ${result.selected_bands_1_based.length} bands · ${result.crs || 'CRS not reported'} · ${result.resampling} resampling`;
      elements.download.href = job.download_url;
      elements.download.download = job.filename;
      elements.result.hidden = false;
      elements.message.textContent = 'Preparation complete. Download the GeoTIFF and open it in the Spectrology scene explorer or mapping workflow.';
      elements.state.textContent = 'COMPLETE';
    } catch (error) {
      elements.message.textContent = error.message;
      elements.state.textContent = 'JOB FAILED';
      elements.progressText.textContent = error.message;
    } finally { setBusy(false); }
  });

  checkService();
})();
