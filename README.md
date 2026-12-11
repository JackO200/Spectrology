# Canopy — Spectral Ecology Workbench

A static, browser-based spectral ecology app for aligning spectral measurements with measured traits or reference spectra, fitting PLSR models, visualizing cross-validated predictions, and exporting analysis outputs. Input files remain in the browser. The interface is JavaScript; the numerical analysis is a standalone Python module executed locally through Pyodide in a Web Worker.

## Run locally

The analysis worker fetches `analysis.py` and the pinned Pyodide runtime, so browsers must load the app over HTTP(S); opening `index.html` as `file://` will not work. For local use, run `python3 -m http.server 8000` from the repository directory and open `http://localhost:8000`. No build step is required. The first model run downloads the pinned Pyodide runtime and NumPy; subsequent runs reuse the worker. Drop one CSV into its matching card, or drop both files anywhere on the page; the app shows read progress, row counts, detected IDs, and upload errors. Analysis stays disabled until both files are loaded. GitHub Pages serves the same static app; it needs access to the Pyodide CDN for analysis. The data tables themselves are not sent to a server. To import the numerical module in Python 3.10 or later, install its single dependency with `python -m pip install -r requirements.txt` and import `run_analysis` from `analysis`.

## Repository map and developer orientation

Canopy is intentionally a small static site with three distinct layers: JavaScript owns the interface, a worker bridges the browser to Python, and Python owns the numerical model. There is no application API server. These are the responsibilities of the tracked source files:

| Path | Purpose in this repository |
| --- | --- |
| [`index.html`](index.html) | Main new-run experience: upload controls, model settings, results containers, cycling ASCII landscape hero, post-run custom-analysis handoff, and methods reading list. Element IDs connect the markup to `app.js`. |
| [`app.js`](app.js) | Browser interface logic. Owns in-memory input/result state, CSV ingestion, ID and spectral-axis checks, analysis settings, upload/run status, SVG plots, download exports, and interactive controls. It sends the selected data and settings to the worker and renders the returned result. |
| [`analysis-worker.js`](analysis-worker.js) | Runs off the UI thread. Loads the pinned Pyodide runtime and NumPy, imports `analysis.py`, forwards fold progress, and returns model output or a readable error to `app.js`. |
| [`analysis.py`](analysis.py) | Inspectable numerical engine. Implements missing-value exclusions, sample-ID alignment, preprocessing, NIPALS PLSR, repeated random or group-aware validation, component selection, metrics, optional Wold-style VIP, and Pearson band–trait correlation/significance values for the matrix view. It can also be imported in a regular Python project with NumPy installed. |
| [`requirements.txt`](requirements.txt) | Python dependency for running or importing the analysis module outside the browser. |
| [`styles.css`](styles.css) | Visual design system and responsive rules. The first block defines the shared shell and components; named later blocks style upload states, examples, run status, the paper carousel, accessibility/readability adjustments, and the animated ASCII landscape canvas. |
| [`examples.html`](examples.html) | Separate practice/tutorial page for AraDiv, Norway PFTC6, source links, data caveats, and the synthetic interface demo. |
| [`examples/aradiv/`](examples/aradiv/) | Small attributed CSV pair used for local practice, plus provenance and regeneration notes. These two CSVs are deliberate exceptions to the broad CSV ignore rule. |
| [`examples/pftc6-norway/README.md`](examples/pftc6-norway/README.md) | Links and ecological/sampling context for larger Norway datasets; source files are not stored in this repository. |
| [`tools/prepare_aradiv_practice.py`](tools/prepare_aradiv_practice.py) | Rebuilds the compact AraDiv practice pair from the repository's source TSV exports using a fixed seed and documented accession sampling. |
| [`custom-analysis/README.md`](custom-analysis/README.md) | Extension contract for researcher-managed analyses, including sample alignment, fold-safe preprocessing, outputs, and provenance. |
| [`.gitignore`](.gitignore) | Keeps downloaded source tables, large raster/archive formats, and local analysis outputs out of version control while allowing the small AraDiv practice pair. |
| [`.nojekyll`](.nojekyll) | Empty marker that asks GitHub Pages to serve this static site without Jekyll processing. |

### Analysis path through the code

1. The upload controls in `index.html` select or receive files. In `app.js`, `fileText`, `parseCSV`, `readFile`, and `handleDroppedFiles` read UTF-8/UTF-16 text, parse quoted delimited tables, classify paired drops, and update visible upload states.
2. `detectId`, `autoSharedId`, `indexById`, `parseBandHeader`, and `bandAxis` establish the shared sample key and spectral coordinate. `completeSamples` and the selected response fields exclude rows with missing required values; `inspectInputs` explains what remains before enabling analysis.
3. On **Run PLSR**, `runPythonAnalysis` in `app.js` sends both parsed tables, selected columns, and model settings to `analysis-worker.js`. The worker loads `analysis.py`, where `run_analysis`, `_fit_nipals`, `_predict`, `_metric`, and `_vip` perform complete-case alignment, preprocessing, multi-response PLSR, cross-validation, component selection, scoring, optional VIP, and the optional band–trait Pearson correlation matrix. The correlation matrix uses raw signals, reports nominal two-sided p-values, and marks p < 0.05 / p < 0.001 cells without a multiple-testing correction. Fold progress is sent back to the page while the Python model runs.
4. `render`, `renderTrait`, `drawSpectrum`, `drawLoadings`, `drawVIP`, `drawCorrelationMatrix`, and `drawPredictionHeatmap` populate the result view with native SVG and HTML. R² is squared observed–predicted correlation and RMSE is in response units, matching the supplied R workflow. The optional Wold-style VIP calculation follows the formula in the supplied R workflow; selecting a response updates its CV metrics, scatterplot, VIP curve, and observed/predicted heatmap together. The paper-inspired correlation matrix uses raw spectra and selected responses with unadjusted, two-sided Pearson tests; use it as an exploratory view, especially when many bands or grouped samples are involved. The export controls save cross-validated predictions and the JSON manifest, which records settings, alignment, omissions, metrics, and limitations.

### Key data and modeling conventions

- Tables are represented in memory as `{ headers, data }`: a list of column names plus one object per row. Input files are not uploaded to a service.
- Sample IDs are trimmed. Empty/missing IDs do not enter the join; repeated nonblank IDs are an error. Rows stay loaded during ingestion. For each run, the user selects response variables; rows are excluded only when an ID, required spectral band, selected response, or selected group value is missing. Missing values in unselected response traits do not remove a sample. The app recognizes `NA`, blanks, and `-9999` (the marker used in the supplied R workflow) as missing; exclusions and detected markers are reported in the UI and manifest.
- The predictor matrix `X` is samples × bands. The response matrix `Y` is samples × traits or reference wavelengths. A shared sample ID aligns rows; row order alone does not.
- Component count is selected using the same cross-validation predictions used for the displayed score. Mean spectra are summarized as mean ± 1 SD; wavelength and response axes use labeled ticks. VIP, the sample-level observed/predicted heatmap, and the spectral band–trait correlation matrix can be enabled before fitting. Correlation shading uses nominal two-sided Pearson p-values: significant positive cells use green, negative cells use orange, and p < 0.001 values are bold. These per-band tests are exploratory and unadjusted for multiple comparisons or sample grouping. The README's analysis section explains why this can be optimistic and when nested or independent validation is needed.
- UI-only changes should preserve IDs referenced by `app.js`. When adding an input or output, update the corresponding validation and manifest fields as well as the markup.

## AraDiv guided practice

The separate [`examples.html`](examples.html) page includes a link to open AraDiv preloaded in the workbench and downloadable paired CSVs in [`examples/aradiv/`](examples/aradiv/). The subset contains 160 plants from 80 accessions, with 2,151 spectral bands and leaf nitrogen response values. Follow the five minute guide on [`examples.html`](examples.html); use `verbatimOccurrenceID` to align the files and `accession_group` for grouped validation. The source paper’s leaf nitrogen values were themselves NIRS-predicted, so this is workflow practice rather than an independent chemistry validation. See the [dataset guide](examples/aradiv/README.md) for attribution, license, and reproducible preparation steps.

## PFTC6 Norway guided practice

The app links to the authors’ cleaned handheld hyperspectral readings and Elevation Gradient / Global Change Experiment morphological and chemical trait tables. These files are hosted by OSF and download from the guided examples page; they are not copied into this repository. The hyperspectral table contains 577 readings from 12 species. Pair rows by a shared individual sample identifier and confirm the selected tables represent the same samples before fitting. The paper describes different study systems and levels of replication, so select site or plot grouping only when it matches the intended transfer question. See [`examples/pftc6-norway/README.md`](examples/pftc6-norway/README.md) for provenance, links, and preparation notes.

Download the [handheld spectra CSV](https://osf.io/xek87/download), [morphological traits CSV](https://osf.io/z4brx/download), or [chemical traits CSV](https://osf.io/g7625/download) from OSF. The app links these files from the guided examples page and the detailed [PFTC6 guide](examples/pftc6-norway/README.md). Large source files and local copies are excluded from Git by [`.gitignore`](.gitignore); the compact AraDiv practice subset remains available in the repository for the one-click example.

## CSV format

Each delimited text table (CSV, TSV, or tabular TXT) needs one header row. Use one row per sample and a shared, unique ID column (prefer `sample_id`). The spectral table should contain one numeric signal column per band. Band headers may be wavelengths in nm or µm, wavenumbers in cm⁻¹, or named channels such as `Band_1`; use the Spectral axis units control when labels are ambiguous or use band order. The app identifies approximate common UV, visible, NIR, SWIR, mid-IR, long-wave IR, and far-IR ranges when a physical axis is available. These labels are orientation aids; range conventions vary by field and sensor. Record signal type and units, axis units, and instrument context in the study protocol. Rows are joined on trimmed ID values. Rows with blank IDs are excluded and counted in the run status and reproducibility record; repeated nonblank IDs are reported as duplicates. Unmatched rows are reported and excluded. At model run time, Python excludes rows containing common missing markers (`NA`, `N/A`, `NaN`, `null`, `#N/A`, `missing`, `-9999`) or blanks in the ID, required spectral bands, selected responses, or selected grouping field; missing values in unused response columns do not remove a sample. The excluded-row counts are reported in the manifest. Other nonnumeric values in required numeric columns stop the fit so they can be corrected deliberately.

## Analysis behavior

The baseline fits multi-response PLSR by NIPALS. Available preprocessing choices are no user-selected transform, mean centering, and sample-wise standard normal variate (SNV). Predictor and response means are estimated within each training fold by the model. Repeated k-fold or leave-one-out validation produces held-out predictions; the component count is selected by lowest mean RMSE across responses. Because component selection and score reporting reuse the same resampling scheme, the displayed score can be optimistic. Use nested resampling or an independent, appropriately grouped test set for confirmatory skill estimates. An optional grouping column supports group-aware folds (for example, site, plot, campaign, or acquisition batch); all rows in a group remain in one fold. Choose this when the intended prediction target requires transfer to unseen groups.

A manifest records configuration, counts, metrics, seed, filenames, and known limitations. The prediction export contains each matched sample's observed and cross validated predicted responses. The built-in quick demo is synthetic and is provided only to explore the interface; the guided AraDiv and PFTC6 Norway walkthroughs are on [`examples.html`](examples.html) and use real research datasets.

## Custom analysis

See [`custom-analysis/README.md`](custom-analysis/README.md) for the integration contract. Custom workflows are currently documented as a handoff to a researcher-managed Python environment; this static page does not execute pasted Python or load arbitrary scripts. The contract specifies input matrices, sample identity, fold-safe preprocessing, output schema, and provenance so a custom adapter or server-side runner can be integrated later.

## References

The Reading section links the supplied literature and identifies two publisher records whose bibliographic details could not be verified from the accessible pages. Add the exact citation and study-specific design decisions to your analysis protocol before using the app for a research workflow.
