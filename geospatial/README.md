# Local raster preparation for Canopy

Canopy's static browser page cannot load Python packages or remove the current
450 MB in-memory limit for mission HDF5/NetCDF scene viewing. This optional
command-line helper uses Rasterio/GDAL to inspect GDAL-readable subdatasets,
crop them, optionally reduce spatial resolution, and write a tiled GeoTIFF in
windows. The source cube is not read into one full-size NumPy array.

This is a format-preparation utility, not a radiometric or atmospheric
correction. It does not apply sensor scale factors, quality masks, atmospheric
correction, BRDF/topographic correction, or wavelength harmonization. Check
the product guide and selected subdataset before preparing data. Keep the
original source and the printed JSON settings with the analysis record.

## Install

Create an isolated Python environment and install the optional dependency:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r geospatial/requirements.txt
```

Rasterio depends on GDAL. If pip cannot find a compatible wheel for your
platform, use conda-forge (`conda install -c conda-forge rasterio`) or the
installation instructions for your operating system.

## Find and inspect HDF5 raster subdatasets

```sh
python geospatial/prepare_hdf5.py path/to/scene.h5 --inspect
```

If the container has multiple raster subdatasets, the command prints their
GDAL names and indices. Choose the reflectance dataset explicitly; HDF5 files
often contain ancillary masks, wavelengths, geolocation arrays, and other
layers alongside the image cube.

## Crop and convert to tiled GeoTIFF

Use the selected subdataset number (1-based). Bounds are in the subdataset's
CRS. Omitting `--bounds` retains the whole scene. Omitting `--factor` keeps
native spatial resolution. For example:

```sh
python geospatial/prepare_hdf5.py path/to/scene.h5 canopy_scene.tif \
  --subdataset 3 \
  --bounds 500000 7100000 501000 7101000 \
  --factor 2
```

The tool reads and writes 256×256 output windows. A factor of 2 approximately
halves each spatial dimension; the output GeoTIFF retains the selected bands,
georeferencing, nodata value, tags, and band descriptions when available.
Overviews are added for interactive display. The JSON summary reports source
and output dimensions, crop window, transform, bands, and CRS. Canopy can then
open the GeoTIFF for scene preview and spatial prediction without the HDF5
whole-file reader limit.

## Important limitations

- Rasterio only handles HDF5 content that the installed GDAL build exposes as
  a raster dataset/subdataset. Some sensor products need a sensor-specific
  reader. Use `--inspect` first; if the image variables are absent, do not
  guess an HDF5 path or axis order.
- `--factor` performs spatial resampling, not spectral resampling or correction.
  The output is lower resolution when factor is greater than 1; record that in
  the study protocol and manifest.
- CRS bounds must use the input subdataset's CRS. The helper does not reproject.
- Check wavelength metadata, reflectance scale factors, bad-band lists, and
  quality masks independently. If Canopy cannot read wavelength labels from
  the output, verify identical band order before mapping.
- The output is tiled GeoTIFF with overviews. Use GDAL's COG driver separately
  if a formal Cloud Optimized GeoTIFF is needed for remote range access.

## Spectral correction workflows

For airborne/spaceborne imaging spectroscopy corrections and transforms, see
the separate [Canopy in-house processing guide](../processing.html), which
documents HyTools. HyTools supports ENVI, NEON AOP HDF5, EMIT NetCDF, and AVIRIS
NetCDF workflows, including spectral resampling, BRDF/topographic correction,
sunglint correction, masking, and chunk/pixel extraction. It is a separate
Python package; Canopy does not import or execute it inside the browser.
