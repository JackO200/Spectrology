# Guided scene examples and metadata

## NEON AOP / San Joaquin Experimental Range

`neon_sjer_demo.h5` is a 100 × 100 pixel, 107-band subset for the Spectrology scene explorer. It was cropped from NEON's public teaching subset for the San Joaquin Experimental Range (SJER), which itself retains every fourth band and a 500 × 500 pixel area from a 2019 NEON AOP reflectance tile. The crop retains NEON wavelength and coordinate metadata and adjusts the map origin and extent to its 100 m footprint. The compact file is supported in the browser Scene Explorer for metadata inspection, false-color preview, and point-spectrum extraction. Full-resolution mapping remains a Spectrology Local workflow.

The file is a compact scene sample, not a PLSR calibration or field-validated map. Open the bundled crop in Scene Explorer for browser preview and pixel spectra. Use Spectrology Local to map the full native grid. The larger source tile is not included.

Sources:

- NEON, `NEON_D17_SJER_DP3_257000_4112000_reflectance.h5`, San Joaquin Experimental Range, March 2019.
- NEON teaching subset and preparation description: <https://www.neonscience.org/resources/learning-hub/tutorials/subset-hdf5-hyperspectral-r>.
- NEON hyperspectral data series: <https://www.neonscience.org/resources/learning-hub/tutorials/introduction-hyperspectral-remote-sensing-data-r>.

The subsetting script is `tools/prepare_guided_subsets.py`. The original full NEON teaching tile is about 652 MB; the intermediate NEON teaching subset was about 50 MB. Neither is included here.

## EMIT methane-plume browse tile

`emit_mars_rgb_demo.tif` is a compact 256 × 256, four-band GeoTIFF tile associated with an EMIT methane-plume example over Turkmenistan (2023-04-17). It opens directly in the scene explorer for a quick GeoTIFF and pixel-inspection walkthrough. It is a visualization product, not the EMIT 285-band Level 2A reflectance cube: the three values at a clicked pixel are RGB channels, not wavelength-resolved reflectance, and are not suitable for spectral classification.

Source: [MARS-Hyperspectral-EMIT-mini](https://huggingface.co/datasets/previtus/MARS-Hyperspectral-EMIT-mini), derived tile `EMIT_L1B_RAD_001_20230417T095836_2310707_011_EMIT_CH4_PlumeComplex-15/rgb.tif`. The dataset page specifies CC BY-NC-SA 4.0; see its license and attribution terms before reusing the sample.

Full EMIT Level 2A reflectance is a separate 285-band product. NASA's product documentation describes granules around 1.8 GB and requires Earthdata authentication for downloads. The compact RGB asset is retained as a scene-viewer sample; the guided local trait-mapping example uses the orthorectified Tanager-1 scene described below.

## Tanager-1 Indonesia coastal example

The supplied local file `tanager1_indonesia_ortho_sr_hdf5.h5` is an
orthorectified HDF-EOS5 surface-reflectance cube. Its metadata report 426 bands
over an 850 × 810 pixel grid, wavelength centers from 376.44 to 2499.00 nm,
UTM zone 50N (EPSG:32650), nodata, per-band `good_wavelengths`, and pixel-level
cloud, cirrus, and nodata masks. The HYP grid covers about 24.3 × 25.5 km at
30 m pixel spacing. The strip ID is `20250302_025947_00_4001_strip`.

Spectrology's local mapper recognizes the full `surface_reflectance` array and its
HDF-EOS georeferencing. `examples/tanager/tanager1-band-centers.json` records
only the supplied Indonesia scene's wavelength centers and quality flags; the
1.1 GB cube is not copied into the compact sample ZIP. The all-workflow
download also starts a download of a public 922 MB orthorectified Tanager
scene, which can exercise the same mapper with its own metadata. Attribute Planet Labs PBC and the Tanager
Open Data program when reusing the scene; the Open Data catalog documents
CC BY 4.0 terms. See the [Tanager catalog](https://www.planet.com/data/stac/browser/tanager-core-imagery/catalog.json)
and [Planet product documentation](https://docs.planet.com/data/imagery/tanager/).

To run the guided trait example, start Spectrology Local and open Trait prediction.
Load GreenHyperSpectra's labeled CSV, select Cab and Vector normalization,
choose the Tanager-1 wavelength profile, confirm reflectance, leave the
point-spectra file empty, fit the model, and download its mapping JSON. Then
open Full-resolution mapping, upload that JSON and the georeferenced HDF5,
select the orthorectified surface-reflectance cube and Cab response, check the
source scale and band alignment, and run the map. This does not make the
Indonesia scene field-validated.
The Tanager band profile omits scene bands flagged as poor and excludes strong
atmospheric absorption intervals. The local mapper recognizes nodata, but does
not automatically apply the scene's cloud/cirrus masks or create a land/water
vegetation mask. Review and apply spatial quality masks before interpreting a
vegetation trait map.

GreenHyperSpectra is an external labeled database (about 7,900 spectrology spectra
from 50 data sources) distributed under CC BY-NC 4.0. Spectrology links to its
original [Hugging Face dataset](https://huggingface.co/datasets/Avatarr05/GreenHyperSpectra)
and does not redistribute its labeled CSV. Trait predictions from a new sensor
or region are exploratory until validated against local field measurements.
Cite Cherif et al. (2025), [GreenHyperSpectra: A multi-source hyperspectral
dataset for global vegetation trait prediction](https://arxiv.org/abs/2507.06806),
and the source datasets used for the selected trait.
