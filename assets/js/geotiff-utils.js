/* Shared GeoTIFF loading and wavelength/georeferencing metadata helpers. */
(() => {
  let loadPromise;

  function ensureGeoTIFF() {
    if (window.GeoTIFF) return Promise.resolve(window.GeoTIFF);
    if (!loadPromise) {
      loadPromise = new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.src = 'https://cdn.jsdelivr.net/npm/geotiff@3.0.5/dist-browser/geotiff.js';
        script.async = true;
        script.onload = () => window.GeoTIFF
          ? resolve(window.GeoTIFF)
          : reject(new Error('GeoTIFF library loaded without its browser API.'));
        script.onerror = () => reject(new Error('Could not load the GeoTIFF reader from jsDelivr. Check the internet connection and CDN access.'));
        document.head.append(script);
      }).catch(error => { loadPromise = null; throw error; });
    }
    return loadPromise;
  }

  // Read GeoTIFF wavelength metadata from common GDAL and ENVI descriptions.
  async function inspectGeoTIFF(image) {
    const directory = image.fileDirectory;
    const safeTag = name => { try { return directory.getValue(name); } catch { return null; } };
    const description = String(safeTag('ImageDescription') || '');
    const gdal = await image.getGDALMetadata().catch(() => null);
    const metadataText = `${description}\n${typeof gdal === 'string' ? gdal : JSON.stringify(gdal || {})}`;
    const count = image.getSamplesPerPixel();
    const wavelengths = Array(count).fill(null);
    let wavelengthUnit = '';

    for (const match of metadataText.matchAll(/<Item\b([^>]*)>([\s\S]*?)<\/Item>/gi)) {
      const attributes = match[1];
      const value = match[2].replace(/<[^>]*>/g, '').trim();
      const name = (attributes.match(/name=["']([^"']+)["']/i) || [])[1] || '';
      const sample = Number((attributes.match(/sample=["']?(\d+)["']?/i) || [])[1]);
      if (/wavelength/i.test(name)) {
        if (Number.isInteger(sample) && sample >= 0 && sample < count) wavelengths[sample] = Number(value);
        else {
          const values = value.match(/[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?/gi);
          if (values?.length === count) values.forEach((item, index) => { wavelengths[index] = Number(item); });
        }
      }
      if (/wavelength.?units?/i.test(name)) wavelengthUnit = value;
    }

    const envi = description.match(/\bwavelength\s*=\s*\{([^}]*)\}/i);
    if (envi) {
      const values = envi[1].match(/[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?/gi) || [];
      if (values.length === count) values.forEach((value, index) => { wavelengths[index] = Number(value); });
    }
    const unitMatch = description.match(/\bwavelength\s*units?\s*=\s*([^\r\n]+)/i);
    if (unitMatch) wavelengthUnit = unitMatch[1].replace(/[{}"']/g, '').trim();
    const jsonWavelengths = metadataText.match(/["'](?:wavelengths?|center_wavelengths?)["']\s*:\s*\[([^\]]+)\]/i);
    if (!wavelengths.every(Number.isFinite) && jsonWavelengths) {
      const values = jsonWavelengths[1].match(/[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?/gi) || [];
      if (values.length === count) values.forEach((value, index) => { wavelengths[index] = Number(value); });
    }
    const complete = wavelengths.length === count && wavelengths.every(Number.isFinite);
    if (complete && !wavelengthUnit) wavelengthUnit = Math.max(...wavelengths) < 50 ? 'µm' : 'nm';
    const keys = image.getGeoKeys?.() || {};
    const origin = image.getOrigin?.();
    const resolution = image.getResolution?.();
    const bbox = image.getBoundingBox?.();
    const transform = safeTag('ModelTransformation');
    const pixelScale = safeTag('ModelPixelScale');
    const tiePoint = safeTag('ModelTiepoint');
    const noData = safeTag('GDAL_NODATA');
    const georefTags = {};
    if (transform) georefTags.ModelTransformation = Array.from(transform);
    if (pixelScale) georefTags.ModelPixelScale = Array.from(pixelScale);
    if (tiePoint) georefTags.ModelTiepoint = Array.from(tiePoint);
    return {
      width: image.getWidth(), height: image.getHeight(), bands: count, origin, resolution, bbox, keys,
      noData: noData == null ? null : Number(noData), wavelengths: complete ? wavelengths : null,
      wavelengthUnit, description: description.slice(0, 2000), gdal, georefTags
    };
  }

  function wavelengthNm(value, unit) {
    const normalizedUnit = String(unit || '').toLowerCase();
    if (/cm|wavenumber/.test(normalizedUnit)) return 1e7 / value;
    if (/µm|μm|um|micron|micro/.test(normalizedUnit)) return value * 1000;
    if (/nm|nano/.test(normalizedUnit)) return value;
    return null;
  }

  window.SpectrologyGeoTIFF = { ensureGeoTIFF, inspectGeoTIFF, wavelengthNm };
})();
