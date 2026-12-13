# Canopy

Canopy is a spectral ecology workbench for fitting and interpreting partial least squares regression (PLSR) models from spectral measurements and ecological traits. It supports browser-based CSV analysis and an optional local Python/Rasterio workflow for large, georeferenced scenes.

## Choose a workflow

| Workflow | Use it for | Start here |
| --- | --- | --- |
| Browser | PLSR from CSV/TSV/TXT, validation, plots, batch runs, model exports, and supported scene previews with point spectra | Open `index.html` or `scene-explorer.html` (or the GitHub Pages site). A network connection is needed to load the Python runtime and optional scene readers. |
| Local | Everything in the browser workflow, plus HDF5/NetCDF/GeoTIFF preparation and full-resolution mapping | Run `Canopy.command` (macOS) or `Canopy.bat` (Windows). Python 3.10+ is required; the launcher creates `.venv`, installs Rasterio, starts the local service, and opens Canopy. |

The **Local tools · Rasterio** status link and links to local-only pages appear only when Canopy detects the running local service. Static browser pages cannot start Python or process large raster scenes.

## PLSR workflow

1. Upload a spectral table (`X`) and a traits or reference table (`Y`). Tables need one header row, one row per sample, numeric signal/response columns, and a shared sample ID.
2. Select the response traits, optional non-spectral predictors from `X`, preprocessing, validation design, and grouping column where appropriate.
3. Run PLSR. Canopy aligns rows by ID, excludes rows missing required values, selects the component count in inner folds, and reports metrics from nested outer folds, observed-versus-predicted plots, loadings, and optional VIP/correlation/heatmap summaries.
4. Export the run record, predictions, figures, and tables from the results page.

### Inputs and modeling notes

- CSV, TSV, and delimited TXT files are supported. Spectral column headers can use wavelength, wavenumber, or named band labels; set axis units when they cannot be inferred.
- Blank or duplicate IDs prevent reliable alignment. Rows are excluded only when an ID, selected response, selected predictor, or selected grouping value required by the run is missing; missing values in unused columns do not discard otherwise usable rows. Exclusions are counted in the run record.
- Additional sample-level fields such as species, site, or treatment can be selected as predictors. Categorical fields are one-hot encoded. These variables are not available for raster mapping.
- Repeated k-fold and leave-one-out outer validation are available, with inner folds selecting the component count. A grouping column keeps observations from the same site, plot, campaign, or other group together in both layers. The app reports predictive R² (1 − SSE/SST), Pearson r separately, and RMSE/bias in original response units. Shared multi-response fits standardize responses by default; the setting is recorded and can be changed.
- **Experimental setup · transfer questions** adds directed pairwise group transfer. The transfer grouping and target breakdown fields can come from either X or Y. Canopy tunes components using only the source group, evaluates each other group (A→B and B→A), and can break target results down by a field such as species. Optional inner grouping keeps replicate plants or plots together during source tuning. The matrix reports transfer metrics plus standardized spectral and trait-distribution shift summaries. These are descriptive diagnostics inspired by Huang et al.'s domain-shift framing; they do not estimate a causal concept-shift effect or implement transfer-learning corrections. When only two groups are available, the separate nested performance summary uses sample-level folds; use the pairwise results to assess the between-group transfer directly. The final production model is still fit on all complete matched rows.
- Reported performance comes from nested validation; component-selection diagnostics from the full dataset are separate and should not be interpreted as independent performance. Nested validation estimates performance within the supplied sampling design. Independent external samples remain necessary to assess transfer to a new sensor, site, season, or species.

### Sequential batches

For each dataset, load its X/Y pair, choose the analysis settings, and select **Add current pair**. Repeat for the remaining pairs, then select **Run batch sequentially**. Canopy processes one saved pair at a time and downloads successful run outputs together in a ZIP, organized by pair. Each queued item preserves the settings that were active when it was added.

## Local scene preparation and mapping

Use the local launcher for geospatial workflows. **In-house processing** inspects GDAL-readable HDF5/NetCDF subdatasets and can crop, keep selected bands, or change spatial resolution before writing a tiled GeoTIFF. This is file preparation; it does not perform radiometric or atmospheric correction, apply sensor scale factors, or predict traits.

For trait mapping, first run a spectral-only PLSR calibration. Choose **Export local mapping inputs (.zip)** to save the model, spectral band catalog, matched calibration matrix, and run manifest. On the **Full-resolution mapping** page in local mode, select the exported model and a compatible, georeferenced scene. Choose one or more response traits; Canopy predicts them together in one streamed scene pass and writes one multiband, native-grid GeoTIFF with a band for each trait. The inspector can switch between trait layers, show a display-only false-color preview of the original scene, and inspect or export pixel/ROI spectra and map metadata.

The **Local Trait Prediction** page can fit one reference PLSR model from the labeled GreenHyperSpectra CSV, predict a user's wavelength-labeled spectra, or prepare a model for the Tanager-1 wavelength profile. It uses nested source-grouped validation (inner component selection within outer held-out datasets) and can export a mapping JSON for the local raster mapper. GreenHyperSpectra is not bundled; users download and load its labeled table under the dataset's CC BY-NC 4.0 terms. Its cross-source validation does not establish accuracy for a new sensor or site.

After browser PLSR completes in Canopy Local, the advanced custom pipeline can pass that run's inputs, manifest, and diagnostics into a selected Python script. It runs with the local user's permissions, so only trusted code should be used; see the custom-analysis contract.

Scene support depends on the GDAL-readable layout and georeferencing in the file. Review wavelengths or band order, units, scale/offset, masks, and calibration domain before mapping. Scenes without a usable CRS/affine transform or supported image subdataset may need sensor-specific preparation first. When wavelength ranges overlap only partially, raw or mean-centered models can opt into shared-range mapping: Canopy interpolates within sensor coverage, omits calibration wavelengths outside that range, and records the reduced spectral support. Validate these predictions against independent field data; SNV/vector models require a calibration covering the full range. The map uses the final full-data fit and does not estimate per-pixel uncertainty or establish transferability.

## Examples, custom analysis, and data

- [`examples.html`](examples.html) provides guided practice using the AraDiv Arabidopsis spectra/traits dataset, in-browser PFTC6 Norway and Griffith spectral classification demos, compact NEON/EMIT scene examples, and local trait/raster workflows. **Download all workflow data** starts six separate downloads: the compact sample ZIP, GreenHyperSpectra reference, three Norway source tables, and a public Tanager orthorectified scene (about 1.1 GB total). The data guide identifies which workflows each input supports in browser and Canopy Local. The 6.67 GB Dryad archive is excluded; user-provided inputs remain separate.
- [`scene-explorer.html`](scene-explorer.html) is the standalone scene page for supported browser previews, metadata inspection, and point-spectrum export. It handles compact supported HDF5/NetCDF cubes and windowed GeoTIFF previews; full-resolution mapping remains a Canopy Local workflow.
- [`custom-analysis/README.md`](custom-analysis/README.md) documents the advanced post-PLSR Python pipeline. Canopy Local supplies the completed run’s matched data, manifest, and diagnostics to a selected `run_canopy(context)` script and collects outputs. This runs as ordinary local Python under the user's account, not in a sandbox; run only trusted code. The static browser site does not execute scripts.
- The landing page’s **Need data?** section links to [NASA Earthdata Search](https://search.earthdata.nasa.gov/search) and Planet’s [Tanager-1 STAC catalog](https://www.planet.com/data/stac/browser/tanager-core-imagery/catalog.json).
- TRY trait records are user-supplied. The separate `try.html` page reads a user-provided extract locally, builds a species-level mean or median response CSV, and does not connect to restricted TRY records. Follow TRY access terms and preserve source, units, and provenance.

## Repository layout

```text
index.html, examples.html,           Root-level GitHub Pages entry points
scene-explorer.html, ...             including the standalone scene viewer
assets/
  css/styles.css                     Shared visual system and dark mode
  js/                                 Browser workflows and local-service clients
local/
  canopy_local.py                    Loopback Python service and local job APIs
  trait_prediction.py                Source-grouped trait-reference model
geospatial/                           Rasterio scene processing and dependencies
custom-analysis/                      Post-PLSR pipeline contract, runner, template
examples/                             Dataset guides, compact data, and provenance
tools/                                Reproducible example-data preparation scripts
Canopy.command, Canopy.bat            macOS and Windows launchers
```

HTML pages stay at the repository root as stable GitHub Pages URLs. Supporting browser assets and local Python code are grouped by role; launchers start `local/canopy_local.py` while the service serves pages from the repository root.

## Method and dataset references

These peer-reviewed papers informed Canopy’s workflow context, visualizations, examples, and interpretation notes. They are starting points for study design, not universal prescriptions. Each citation links to its DOI record.

- Asner, G. P., et al. (2011). [Spectroscopy of canopy chemicals in humid tropical forests](https://doi.org/10.1016/j.rse.2011.08.020). *Remote Sensing of Environment*, 115(12), 3587–3598.
- Burnett, A. C., et al. (2021). [A best-practice guide to predicting plant traits from leaf-level hyperspectral data using partial least squares regression](https://doi.org/10.1093/jxb/erab295). *Journal of Experimental Botany*, 72(18), 6175–6189. Guides calibration design, validation, and interpretation for plant spectroscopy.
- Couture, J. J., et al. (2016). [Spectroscopic determination of ecologically relevant plant secondary metabolites](https://doi.org/10.1111/2041-210X.12596). *Methods in Ecology and Evolution*, 7, 1402–1412.
- Geladi, P., & Kowalski, B. R. (1986). [Partial least-squares regression: A tutorial](https://doi.org/10.1016/0003-2670(86)80028-9). *Analytica Chimica Acta*, 185, 1–17. Foundational overview of PLS regression.
- Wang, Z., et al. (2020). [Foliar functional traits from imaging spectroscopy across biomes in eastern North America](https://doi.org/10.1111/nph.16711). *New Phytologist*, 228(2), 494–511.
- Cavender-Bares, J., et al. (2022). [Remotely detected aboveground plant function predicts belowground processes in two prairie diversity experiments](https://doi.org/10.1002/ecm.1488). *Ecological Monographs*, 92(1), e01488. Figure 5 informed the correlation-matrix layout; Canopy calculates correlations from each run’s data.
- Przybylska, M. S., et al. (2023). [AraDiv: a dataset of functional traits and leaf hyperspectral reflectance of Arabidopsis thaliana](https://doi.org/10.1038/s41597-023-02189-w). *Scientific Data*, 10, 314. Practice data: [INDOReS dataset record](https://data.indores.fr/dataset.xhtml?persistentId=doi:10.48579/PRO/SW1OQD).
- Williams, L. J., et al. (2025). [Tree diversity shapes the spectral signature of light transmittance in developing forests](https://doi.org/10.1002/ecy.70032). *Ecology*, 106(3), e70032.
- Vandvik, V., et al. (2025). [Plant traits and associated ecological data from global change experiments and climate gradients in Norway](https://doi.org/10.1038/s41597-025-05509-4). *Scientific Data*, 12, 1477.
- Cherif, E., et al. (2025). [GreenHyperSpectra: A multi-source hyperspectral dataset for global vegetation trait prediction](https://arxiv.org/abs/2507.06806). Dataset: [Hugging Face · CC BY-NC 4.0](https://huggingface.co/datasets/Avatarr05/GreenHyperSpectra).
- Cavender-Bares, J., et al. (2025). [Spectral biology across scales in changing environments](https://doi.org/10.1002/ecy.70078). *Ecology*, 106(7), e70078.
- Moreno-Martínez, A., et al. (2026). [Leveraging remote sensing and crowd-sourced biodiversity data for enhanced plant functional trait mapping](https://doi.org/10.1038/s41467-026-72111-6). *Nature Communications*, 17, 5488.
- Rogers, A., et al. (2026). [Linking spectra to plant traits: a Virtual Issue](https://doi.org/10.1093/jxb/erag554). *Journal of Experimental Botany*, 77(22), 7545–7551.
- Huang, Y., et al. (2026). [Enhancing transferability of foliar trait retrieval models: A comparative analysis of transfer learning strategies and domain shift characterization](https://doi.org/10.1016/j.rse.2026.115336). *Remote Sensing of Environment*, 337, article 115336. The paper informs Canopy's descriptive comparison of spectral distributions, trait distributions, and cross-domain prediction errors; Canopy does not implement the paper's transfer-learning corrections.

The [AraDiv dataset record](https://data.indores.fr/dataset.xhtml?persistentId=doi:10.48579/PRO/SW1OQD), [Tanager-1 data catalog](https://www.planet.com/data/stac/browser/tanager-core-imagery/catalog.json), and [TRY database](https://www.try-db.org/de/de.php) are data resources rather than methods papers.
