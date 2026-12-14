# Spectrology

Spectrology is an open spectral ecology workbench for researchers who connect field or laboratory measurements with imaging spectroscopy. It supports trait calibration with partial least squares regression (PLSR), comparison against labeled reference spectra, and full-resolution trait mapping in the optional local workflow.

The project is designed to make analysis choices visible and repeatable: input matching, preprocessing, response selection, validation groups, component selection, and outputs are recorded for each run. Spectrology is a research tool, not a universal calibration or sensor-correction product. Predictions depend on representative paired data and study-appropriate validation.

## Versions and capabilities

Spectrology has a browser version and an optional local version. The interface is still opened in a web browser in both cases; the local version adds a loopback Python service for workflows that need desktop-class geospatial and Python processing.

| Capability | Browser version · GitHub Pages or static site | Local version · macOS / Windows launcher |
| --- | --- | --- |
| Main spectra–trait workflow | Yes. Match spectral X and numeric trait Y tables; fit multi-response PLSR; select preprocessing, validation, grouping, and optional covariates; inspect nested held-out metrics. | Yes. Same workflow and outputs. The main PLSR engine runs in the browser using Pyodide in both versions. |
| Ecological group comparison | Yes. Compare spectra by a categorical field with group means, PCA biplot/loadings, PLS-DA, and band-wise ANOVA. | Yes. |
| Optional ecological-scale transfer | Yes. Pairwise source → target PLSR transfer, with a directed performance matrix and optional target breakdown. | Yes. |
| Batch runs and reproducibility exports | Yes. Sequential PLSR batch runs, predictions, tables, figures, run summary, and JSON run record. | Yes. |
| Reference comparison and TRY lookup | Yes. Compare unknown spectra against labeled references; prepare an aligned response CSV from a user-provided authorized TRY extract. | Yes. |
| Guided examples and data-format guidance | Yes. | Yes. |
| GreenHyperSpectra trait prediction | No. | Yes. Fit/use the supplied reference calibration and generate trait predictions and a mapping model. |
| Full-resolution geospatial mapping | No. Browser scene previews are not supported. | Yes. Apply compatible spectral-only calibration models to georeferenced rasters and export GeoTIFF layers; inspect map pixels and regions of interest. |
| ACE scene classification | No. | Yes. Classify georeferenced scenes against labeled reference spectra and export class and relative-margin layers. |
| HDF5/NetCDF preparation | No. | Yes. Inspect, crop, or resample supported GDAL-readable data to GeoTIFF. This is file preparation, not sensor correction. |
| Custom Python pipeline after PLSR | No. | Yes. Load the starter or a `.py` file into an editable Python pane with syntax colors, line numbers, indentation, expand/collapse, and Black formatting. Scripts receive named access to the completed run’s inputs and outputs; they are not sandboxed. |

### Start the browser version

For the browser version, open `index.html` in your web browser. The main calibration, classification, comparison, and TRY workflows do not require the local Python service. An internet connection is needed to load the Pyodide/NumPy runtime and any externally hosted resources. The analysis tables are processed in the browser and are not uploaded to Spectrology servers. Browser memory limits can constrain very large tables; use Spectrology Local for large geospatial scenes.

### Start Spectrology Local

Double-click `Spectrology.command` on macOS or `Spectrology.bat` on Windows. Python 3.10 or newer is required. On first start, the launcher creates a `.venv`, installs dependencies from `geospatial/requirements.txt` (including the local raster tools and Black formatter), starts a loopback-only service, and opens the interface. Internet access is needed on first setup to install packages and load the browser runtime.

Local workflows process files on this computer. Temporary service job files are removed when Spectrology Local exits, so download outputs before closing it. The browser-based main workflow still runs in the browser; local-only pages send files to the loopback service on the same computer.

## License and citation

Spectrology's original source code and project documentation are licensed under the [BSD 3-Clause License](LICENSE). You may use, modify, and redistribute them, provided redistributions retain the copyright notice, license conditions, and disclaimer. The license also prohibits using the copyright holder's or contributors' names to endorse derived products without permission.

If you use Spectrology in research, please cite it using [`CITATION.cff`](CITATION.cff). This citation request is separate from the license's redistribution requirements.

The project license does not replace licenses or attribution requirements for third-party datasets, dependencies, or other included materials. See the relevant example guides and source dataset terms before reusing those materials.

## Main analysis: spectral data to traits

1. Load an X table with one row per sample, a shared sample ID, and numeric spectral bands. Load a Y table with the same IDs and one or more numeric traits or reference-spectrum columns.
2. Select response variables, signal and axis units, preprocessing, validation strategy, grouping, and any additional sample-level predictors from X.
3. Run PLSR. Spectrology matches rows by ID, excludes rows missing fields required by the selected workflow, selects the component count within training folds, and scores predictions on held-out outer folds.
4. Review model metrics and plots, then export the run record, predictions, tables, and figures.

Spectrology accepts CSV, TSV, and delimited TXT tables. Spectral axes can use wavelength (nm or µm), wavenumber (cm⁻¹), or named band order. Set the axis unit explicitly when it cannot be inferred from column names. X and Y must describe the same samples; reference spectra used as Y must be aligned by sample ID.

## Preparing CSV files

Spectrology works best when each file is a clean, rectangular table with one header row and one row per measured sample (or scan), with spectral bands in separate columns (wide format). Long tables with one wavelength/value pair per row need reshaping first. At least five complete matched samples and two numeric bands are required. Save as UTF-8 CSV; TSV and delimited TXT are also accepted. Excel workbooks (`.xlsx`) are not imported directly.

### Recommended: two matched tables

**Spectra (X)** — one row per sample, one column per numeric spectral band, plus a unique sample ID:

```csv
sample_id,400 nm,410 nm,420 nm
leaf_001,0.061,0.067,0.074
leaf_002,0.058,0.064,0.071
```


**Traits (Y)** — the same sample IDs and one or more measured numeric responses. Categorical labels can also be included for group comparison:

```csv
sample_id,leaf_N_pct,species,plant_id,site
leaf_001,2.14,Quercus alba,plant_01,site_A
leaf_002,1.87,Quercus rubra,plant_02,site_A
```


The ID column must have the same header in both files and values that match exactly after trimming spaces. Keep IDs unique and nonblank within each table. If you have repeated scans from one plant, give each scan its own `sample_id` and put the shared plant identifier in a separate `plant_id` column; select that column as the validation grouping field when the intended prediction is to new plants. Nested grouped PLSR requires at least three distinct groups. PLS-DA group comparison currently uses sample-level folds.

### One combined table also works

Put IDs, spectral bands, numeric traits, and optional categories in one CSV. Upload it through the spectral-measurements card; Spectrology uses the same rows for X and Y.

```csv
sample_id,plant_id,site,species,400 nm,410 nm,420 nm,leaf_N_pct
leaf_001,plant_01,site_A,Quercus alba,0.061,0.067,0.074,2.14
leaf_002,plant_02,site_A,Quercus rubra,0.058,0.064,0.071,1.87
```


### Band headers and values

- Physical spectral headers can be wavelengths in `nm` or `µm`, wavenumbers in `cm⁻¹`, and may include a prefix such as `wavelength_`; examples include `400 nm`, `0.4 µm`, `1000 cm-1`, or `wavelength_700`.
- Generic headers such as `Band_1`, `B2`, or `Band 3` are accepted as band order. Choose **Band order** in Spectral axis units when no physical axis is encoded in the headers. At least two numeric spectral columns are required.
- Keep spectral and trait values numeric and consistently scaled. Put units in the column name or signal-unit control rather than appending units to individual cells. Use a decimal point and avoid thousands separators, formulas, merged cells, title rows, totals, and notes below the table.
- Blank cells and common missing markers (`NA`, `N/A`, `NaN`, `null`, `missing`, `-9999`) are recognized. A row missing a selected band, response, predictor, or grouping value is excluded; missing unselected fields do not remove it.
- A categorical field such as `species`, `site`, or `treatment` can be selected for spectral comparison. For validation, choose a separate grouping column that represents the independent unit you want to predict to (for example, plant, plot, or site).

Before a run, confirm that the detected band count is plausible, select the intended sample-ID column, and review the matched-sample count. A practical starter pair is available in **Guided examples**. The app reports nonnumeric bands, duplicate IDs, unmatched rows, and required-field exclusions before fitting.

### Why PLSR

Spectra commonly have many more bands than samples, with neighboring bands carrying overlapping information. PLSR reduces the predictor matrix to a small number of response-informed latent components. This helps fit a calibration when bands are strongly collinear and retains patterns that relate to the selected trait. Spectrology uses a NIPALS PLSR implementation, supports multiple responses, and standardizes responses by default for shared multi-trait fits; predictions and errors are returned in original response units.

PLSR is an empirical, approximately linear calibration. It does not establish a biochemical mechanism or replace radiative-transfer modeling. More components can fit noise, so Spectrology selects components in inner folds and reports nested held-out performance. Cross-validation estimates performance for the chosen samples and split design; it does not guarantee transfer to new sites, species, seasons, instruments, or spectral ranges.

### Validation and transfer experiments

- **Repeated k-fold or leave-one-out:** inner folds select component count; outer held-out folds estimate predictive performance. The run record stores the seed, folds, repeats, selected components, and outer-fold selections.
- **Grouped validation:** keep samples from a site, plot, campaign, species, or other group together when that better reflects the intended prediction. Group fields can come from the spectral or response table.
- **Pairwise group transfer:** optionally fit within each source group and evaluate each other target group in both directions (A→B and B→A). Results can be broken down by a second field, such as species, and source tuning can keep replicates together. The output includes predictive metrics, standardized spectral and trait-distribution shift summaries, and a source-CV-to-target error difference. These are descriptive diagnostics; Spectrology does not implement transfer-learning corrections or claim a causal estimate of concept shift. The final production model is still fitted on all complete matched samples.

Rows with missing values in unused columns remain eligible. Missing IDs, selected responses, selected predictors, or selected grouping fields exclude the affected sample. The run record reports the exclusions. Additional predictors from X can be numeric or one-hot encoded categorical variables; they are sample-level covariates and cannot be used by the spectral-only raster mapper. Only select a predictor that will also be available for future prediction.

### Results and exports

Categorical spectral comparison is available alongside PLSR. Choose a group field such as species from either table to plot group mean spectra with ±1 SD, inspect a centered-spectrum PCA biplot and wavelength-loading table, rank bands by one-way ANOVA F score, and estimate group classification with sample-level cross-validated PLS-DA. Clear all numeric responses to run the categorical comparison by itself. PCA is unsupervised; PLS-DA accuracy is exploratory and sample-level splits can overstate performance when related replicates occur across folds. Group comparison results can be downloaded as a ZIP with group spectra, scores, confusion counts, and band F scores.

The results view includes the mean spectrum, response-specific metrics, observed-versus-predicted plot, PLS loadings, optional VIP summaries and spectral band–trait correlation matrix, and an optional observed/predicted heatmap. Observed-versus-predicted plots show a red dashed 1:1 reference and a green fitted trend through nested held-out predictions. When VIP is enabled, the analysis report includes a VIP spectral profile and a ranked top-12 band table for each response. The VIP profile labels its top 12 bands and shows numeric axis ticks. The correlation matrix is exploratory: nominal p-values are unadjusted for multiple comparisons. VIP and loadings help inspect model associations; they do not by themselves identify causal chemistry.

**Download analysis report** saves a stand-alone HTML summary for PLSR, categorical group comparison, or a combined run. It includes an executive summary, input and sample-alignment metadata, response-grouped plots and tables, a readable run summary, the reproducibility record, and interpretation caveats. Report figures and tables use the Spectrology light style regardless of the page theme. The report has a clickable contents menu and scrollable containers for wide or long tables, including PCA loadings and correlation matrices.

**Download all outputs** creates a ZIP with the HTML report, run manifest and summary, matched input tables, model matrices, nested held-out predictions, response metrics, component-selection diagnostics and predictions, component loadings, and files for selected follow-on analyses. Figures are exported in light-style SVG under `figures/svg/` and PNG under `figures/png/`. For multi-response PLSR runs, the bundle includes an observed-versus-predicted figure for each response, in addition to the currently selected response plot. When VIP is enabled, it also includes a VIP spectral profile per response and a top-12 VIP band HTML table at `tables/vip_top_12_<response>.html`. Group comparison figures are included when that analysis was run. Heatmaps and correlation matrices are also available as HTML tables, with correlation data in CSV when enabled. Optional files appear only when the associated analysis was run. Spatial mapping outputs include a GeoTIFF and PNG preview when a map exists; spectral-only fits can also export a reusable mapping model and local-mapping input package.

Download controls show a status message while local files are prepared and when the browser download starts, so longer ZIP exports provide visible feedback. Sequential batch runs process queued X/Y pairs one at a time and organize completed outputs by pair.

## Page-by-page workflow guide

The main workflow is available in both versions. Pages that require local processing remain listed in the interface but display a service-unavailable message until Spectrology Local is running.

| Page | Function | Browser | Local |
| --- | --- |:---:|:---:|
| Analysis workflow | Match spectra with measured traits; run PLSR, categorical spectral comparison, optional pairwise transfer, batch fits, and export results. | ✓ | ✓ |
| Guided examples | Explore included compact practice data and follow linked dataset-specific instructions. | ✓ | ✓ |
| Reference comparison | Compare unknown spectra with labeled references using PLSR classification or an ACE-like diagonal-covariance score. | ✓ | ✓ |
| TRY trait lookup | Search a user-provided, authorized TRY extract and prepare an aligned species-level response CSV. It does not query the restricted TRY database. | ✓ | ✓ |
| GreenHyperSpectra trait prediction | Fit or use the GreenHyperSpectra reference calibration to estimate traits from wavelength-labeled spectra and prepare a mapping model. | — | ✓ |
| Full-resolution mapping | Apply a compatible spectral-only PLSR model to georeferenced scenes; export native-grid GeoTIFF trait layers and inspect pixel/ROI spectra. | — | ✓ |
| ACE scene classification | Classify a georeferenced scene against labeled reference spectra and export class IDs plus a relative ACE margin. | — | ✓ |
| In-house processing | Inspect and prepare supported GDAL-readable HDF5/NetCDF inputs. HyTools is a separate package for sensor-aware correction and harmonization. | — | ✓ |
| Custom analysis | Run a user-selected Python script after PLSR with named access to matched data, predictions, metrics, and the run manifest. | — | ✓ |

### Custom Python pipeline

After a successful PLSR run, Spectrology Local can pass the run to a custom Python script. Load the built-in starter or choose a `.py` file; the in-page editor lets you review and edit the actual source that will run. The editor includes Python syntax colors, line numbers, automatic indentation, and an expanded view. **Format Python** applies Black formatting. The formatter parses and reformats source but does not execute it.

The script entry point is `run_spectrology(context)`. Spectrology exposes named input paths in `context["files"]`, run settings in `context["manifest"]`, and a destination folder in `context["output_dir"]`. Core inputs include `run_manifest.json`, `matched_raw_spectra.csv`, `matched_responses.csv`, `matched_model_matrix.csv`, `nested_validation_predictions.csv`, `response_metrics.csv`, component diagnostics, and PLS loadings. VIP scores, band–trait correlations, and pairwise transfer results are included when those analyses were run. The output guide in the app and [custom-analysis documentation](custom-analysis/README.md) describe each file and give a Python example.

Use the nested held-out predictions for residual inspection and follow-on summaries, not as an independent test set. Keep tuning and feature selection inside training folds when estimating performance, and preserve sample IDs, response units, band labels, and relevant manifest settings in derived outputs. Save deliverables inside `context["output_dir"]`; Spectrology collects them with the script log in a downloadable ZIP. Custom scripts run as normal Python processes under the user’s account and are **not sandboxed**. Run only code you trust and install any other required packages in Spectrology’s local Python environment.

## Geospatial data: formats and limits

Hyperspectral scene inspection and mapping use Spectrology Local. Browser-based scene previews have been removed because their format and size limits made them unreliable for practical scene work.

The local Rasterio workflow reads supported GDAL subdatasets in spatial windows and can map a full-size source without first shrinking it. It supports compatible georeferenced HDF5/NetCDF image datasets and multiband GeoTIFF, including a metadata fallback for Tanager orthorectified HDF-EOS5 products. A usable CRS and affine transform are generally required. Raw swaths with only GCP/RPC/geolocation arrays, unsupported sensor layouts, or multi-file ENVI scenes may need sensor-specific orthorectification or conversion first.

Before mapping, confirm band order or wavelength alignment, signal units and scale/offset, masks, nodata, CRS, calibration range, and preprocessing. Shared-range matching can interpolate within overlapping wavelength support for compatible raw or mean-centered models; it does not extrapolate or account for full sensor spectral-response functions. SNV/vector models require full calibration-range support. New mapping models can export an additional spectral-applicability layer: a normalized combination of PLS-score distance and orthogonal spectral residual, referenced to the empirical 95th percentile of the calibration spectra. Values above 1 flag spectra outside that fitted reference envelope. This is a novelty diagnostic, not a probability, confidence score, prediction interval, or accuracy guarantee; it flags the most unusual in-fit calibration spectra and mapped pixels, does not detect changes in the trait–spectrum relationship, and is unavailable for legacy models and reduced wavelength support. Mapping still does not calculate per-pixel predictive uncertainty, atmospheric correction, or sensor-transfer accuracy.

The in-house `prepare_hdf5.py` helper can inspect, crop, or optionally resample GDAL-readable subdatasets to tiled GeoTIFF. It is file preparation, not radiometric/atmospheric correction. HyTools is not bundled or run by Spectrology; install and use it separately according to its sensor-specific documentation.

## Data and reproducibility

- Example datasets and download guidance are documented in [`examples.html`](examples.html) and the guides under `examples/`. The compact AraDiv practice pair is included; larger Norway and airborne/spaceborne sources are linked for download rather than committed as large files.
- The main page links to [NASA Earthdata Search](https://search.earthdata.nasa.gov/search) and Planet’s [Tanager-1 STAC catalog](https://www.planet.com/data/stac/browser/tanager-core-imagery/catalog.json).
- Large scenes, downloaded datasets, archives, and local work products are excluded by [`.gitignore`](.gitignore). The tutorials retain source links, licenses, and data provenance.
- Use the run record with exported predictions and figures to preserve input names, alignment counts, settings, validation design, software details, and model metrics. Preserve dataset citations, response units, sensor scale factors, quality masks, and any external preprocessing steps as part of the study record.

## Project structure

```text
index.html, examples.html                         Browser workbench and practice pages
mapping.html, trait-prediction.html              Local PLSR mapping workflows
processing.html, ace-mapping.html                Local processing and ACE classification
compare.html, try.html                            Reference comparison and TRY extract helper
assets/css/styles.css                             Shared layout, visualization, and dark theme
assets/js/app.js                                  Main UI plus annotated embedded Python PLSR engine
assets/js/*                                       Scene, mapping, TRY, ACE, local-service interfaces
local/spectrology_local.py                             Loopback service, uploads, and local job management
local/trait_prediction.py                         Local grouped trait-reference modeling
geospatial/                                       Rasterio preparation and windowed raster prediction
custom-analysis/                                  Post-PLSR custom Python interface and template
examples/, tools/                                 Small practice data, provenance, and preparation scripts
Spectrology.command, Spectrology.bat                        macOS and Windows local launchers
```

The primary PLSR calculations are in the clearly marked `SPECTROLOGY_PYTHON_ANALYSIS` block near the top of `assets/js/app.js`. The JavaScript handles upload, settings, visualization, and exports; the embedded Python source is passed to Pyodide in a worker. The optional local raster and custom-code engines remain separate Python modules so their geospatial and user-script workflows can be inspected independently.

## Method, application, and dataset references

These references informed the model explanation, spectral ecology context, validation guidance, visualizations, or practice workflows. They do not prescribe a universally correct study design.

- Asner, G. P., et al. (2011). [Spectroscopy of canopy chemicals in humid tropical forests](https://doi.org/10.1016/j.rse.2011.08.020). *Remote Sensing of Environment*, 115(12), 3587–3598.
- Burnett, A. C., et al. (2021). [A best-practice guide to predicting plant traits from leaf-level hyperspectral data using partial least squares regression](https://doi.org/10.1093/jxb/erab295). *Journal of Experimental Botany*, 72(18), 6175–6189.
- Couture, J. J., et al. (2016). [Spectroscopic determination of ecologically relevant plant secondary metabolites](https://doi.org/10.1111/2041-210X.12596). *Methods in Ecology and Evolution*, 7, 1402–1412.
- Geladi, P., & Kowalski, B. R. (1986). [Partial least-squares regression: A tutorial](https://doi.org/10.1016/0003-2670(86)80028-9). *Analytica Chimica Acta*, 185, 1–17.
- Roberts, D. R., et al. (2017). [Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure](https://doi.org/10.1111/ecog.02881). *Ecography*, 40(8), 913–929.
- Zou, S., Gader, P., & Zare, A. (2019). [Hyperspectral tree crown classification using the multiple instance adaptive cosine estimator](https://doi.org/10.7717/peerj.6405). *PeerJ*, 7, e6405. Spectrology’s ACE pages describe their simplified reference-classification scope separately from this multiple-instance method.
- Wang, Z., et al. (2020). [Foliar functional traits from imaging spectroscopy across biomes in eastern North America](https://doi.org/10.1111/nph.16711). *New Phytologist*, 228(2), 494–511.
- Cavender-Bares, J., et al. (2022). [Remotely detected aboveground plant function predicts belowground processes in two prairie diversity experiments](https://doi.org/10.1002/ecm.1488). *Ecological Monographs*, 92(1), e01488. Figure 5 informed the correlation-matrix layout; Spectrology calculates values from each run’s data.
- Przybylska, M. S., et al. (2023). [AraDiv: a dataset of functional traits and leaf hyperspectral reflectance of Arabidopsis thaliana](https://doi.org/10.1038/s41597-023-02189-w). *Scientific Data*, 10, 314. Practice data: [INDOReS record](https://data.indores.fr/dataset.xhtml?persistentId=doi:10.48579/PRO/SW1OQD).
- Williams, L. J., et al. (2025). [Tree diversity shapes the spectral signature of light transmittance in developing forests](https://doi.org/10.1002/ecy.70032). *Ecology*, 106(3), e70032.
- Vandvik, V., et al. (2025). [Plant traits and associated ecological data from global change experiments and climate gradients in Norway](https://doi.org/10.1038/s41597-025-05509-4). *Scientific Data*, 12, 1477.
- Shu, M., et al. (2025). [Leveraging hyperspectral phenotyping for accurate, non-destructive prediction of metabolite profiles in poplar under drought stress](https://doi.org/10.1016/j.envexpbot.2025.106218). *Environmental and Experimental Botany*, 237, 106218.
- Cherif, E., et al. (2025). [GreenHyperSpectra: A multi-source hyperspectral dataset for global vegetation trait prediction](https://arxiv.org/abs/2507.06806). Dataset: [Hugging Face · CC BY-NC 4.0](https://huggingface.co/datasets/Avatarr05/GreenHyperSpectra).
- Cavender-Bares, J., et al. (2025). [Spectral biology across scales in changing environments](https://doi.org/10.1002/ecy.70078). *Ecology*, 106(7), e70078.
- Moreno-Martínez, A., et al. (2026). [Leveraging remote sensing and crowd-sourced biodiversity data for enhanced plant functional trait mapping](https://doi.org/10.1038/s41467-026-72111-6). *Nature Communications*, 17, 5488.
- Rogers, A., et al. (2026). [Linking spectra to plant traits: a Virtual Issue](https://doi.org/10.1093/jxb/erag554). *Journal of Experimental Botany*, 77(22), 7545–7551.
- Huang, Y., et al. (2026). [Enhancing transferability of foliar trait retrieval models: A comparative analysis of transfer learning strategies and domain shift characterization](https://doi.org/10.1016/j.rse.2026.115336). *Remote Sensing of Environment*, 337, article 115336. Spectrology uses its domain-shift framing for descriptive group-transfer diagnostics; it does not implement the paper’s transfer-learning corrections.
