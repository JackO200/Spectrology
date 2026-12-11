# Custom analysis extension contract

Canopy's starter page runs a local browser PLSR example. Custom analysis code is a documented handoff, not evaluated in the browser. This keeps analysis environments explicit and lets researchers use packages and validation designs appropriate to their data.

## Inputs

- `X`: numeric sample-by-wavelength matrix, with band labels and axis metadata retained (wavelength, wavenumber, or band index).
- `Y`: numeric sample-by-trait or sample-by-reference-wavelength matrix.
- `sample_ids`: identifiers after an explicit join and quality check.
- `config`: a versioned record of preprocessing, split strategy, grouping, seed, and component selection.

## Outputs

Return tidy observed and predicted values with sample ID, response name, fold/repeat, and held-out flag; metrics per response (at minimum R² and RMSE); fitted-model details; and a short methods note. Save software/package versions and a checksum or stable identifier for each input.

## Reproducibility and validation

1. Keep replicate, plot, site, campaign, or acquisition groups together where the intended prediction target requires it.
2. Fit every data-dependent transformation inside each training fold. Do not use held-out samples to choose wavelengths or tune preprocessing.
3. Record random seed, fold assignments, response units, axis units or band-index interpretation, and missing-value handling.
4. Report validation performance with residual plots and the data range. A random split does not demonstrate geographic, temporal, species, or sensor transfer.

The Python snippet on the landing page is illustrative pseudocode. Replace placeholders with a tested pipeline in your own environment.
