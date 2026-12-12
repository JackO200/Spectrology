# Compact scene examples

## NEON AOP / San Joaquin Experimental Range

`neon_sjer_demo.h5` is a 100 × 100 pixel, 107-band subset for the Canopy scene explorer. It was cropped from NEON's public teaching subset for the San Joaquin Experimental Range (SJER), which itself retains every fourth band and a 500 × 500 pixel area from a 2019 NEON AOP reflectance tile. The crop retains NEON wavelength and coordinate metadata and adjusts the map origin and extent to its 100 m footprint. It is small enough to load directly from the guided examples in a browser or Canopy local session.

The file is for format, scene, and point-spectrum exploration. It is not a PLSR calibration or field-validated map. The example button loads the bundled file in the browser and does not send users to an external download page.

Sources:

- NEON, `NEON_D17_SJER_DP3_257000_4112000_reflectance.h5`, San Joaquin Experimental Range, March 2019.
- NEON teaching subset and preparation description: <https://www.neonscience.org/resources/learning-hub/tutorials/subset-hdf5-hyperspectral-r>.
- NEON hyperspectral data series: <https://www.neonscience.org/resources/learning-hub/tutorials/introduction-hyperspectral-remote-sensing-data-r>.

The subsetting script is `tools/prepare_guided_subsets.py`. The original full NEON teaching tile is about 652 MB; the intermediate NEON teaching subset was about 50 MB. Neither is included here.

## EMIT methane-plume browse tile

`emit_mars_rgb_demo.tif` is a compact 256 × 256, four-band GeoTIFF tile associated with an EMIT methane-plume example over Turkmenistan (2023-04-17). It opens directly in the scene explorer for a quick GeoTIFF and pixel-inspection walkthrough. It is a visualization product, not the EMIT 285-band Level 2A reflectance cube: the three values at a clicked pixel are RGB channels, not wavelength-resolved reflectance, and are not suitable for spectral classification.

Source: [MARS-Hyperspectral-EMIT-mini](https://huggingface.co/datasets/previtus/MARS-Hyperspectral-EMIT-mini), derived tile `EMIT_L1B_RAD_001_20230417T095836_2310707_011_EMIT_CH4_PlumeComplex-15/rgb.tif`. The dataset page specifies CC BY-NC-SA 4.0; see its license and attribution terms before reusing the sample.

Full EMIT Level 2A reflectance is a separate 285-band product. NASA's product documentation describes granules around 1.8 GB and requires Earthdata authentication for downloads. The guided example therefore presents the compact RGB sample as a viewer demo and keeps a separate link to NASA for users who need the full hyperspectral cube.
