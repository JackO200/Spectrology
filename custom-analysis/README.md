# Advanced post-PLSR Python pipelines

Spectrology Local can hand the completed browser PLSR run to a user-selected Python
script. This is an advanced extension point for researchers who already have
code and understand its inputs, assumptions, and dependencies.

## Run a pipeline

1. Start Spectrology with `Spectrology.command` (macOS) or `Spectrology.bat` (Windows).
2. Run PLSR on the main Analysis workflow page.
3. In **Continue with your own Python analysis**, select a `.py` script and
   choose **Run custom analysis**.
4. Download the output ZIP when the run completes. It includes files created by
   the script and its `custom_run.log` stdout/stderr log.

The in-page editor supports Python syntax highlighting, line numbers, standard
editor shortcuts, expand/collapse, and **Format Python** (Black, 88-character
line length). The formatter parses/formats source; it does not execute it.

Spectrology invokes the script in Spectrology Local's Python environment. The service
does not automatically install packages for a script. Install dependencies in
the local environment before running the pipeline. The included
[`template.py`](template.py) uses only the Python standard library and
demonstrates a response-wise summary of Spectrology's held-out predictions.

## Script interface

Define this function in the selected file:

```python
def run_spectrology(context):
    # Read Spectrology inputs and write deliverables inside context["output_dir"].
    return {"message": "Analysis complete"}  # optional JSON-serializable summary
```

`context` contains:

| Key | Value |
| --- | --- |
| `run_id` | Spectrology manifest creation timestamp, or `unknown` |
| `manifest` | Parsed `run_manifest.json` dictionary with model, validation, input, and axis metadata |
| `manifest_path` | `pathlib.Path` to `run_manifest.json` |
| `input_dir` | `pathlib.Path` to the read/write input directory |
| `output_dir` | `pathlib.Path` where your script must save deliverables |
| `files` | Dictionary from each input filename to its `pathlib.Path` |

Inputs currently supplied:

- `run_manifest.json`: complete Spectrology run record.
- `matched_raw_spectra.csv`: matched samples × original spectral bands, with
  `sample_id` as the first column.
- `matched_responses.csv`: matching sample IDs and selected response values.
- `matched_model_matrix.csv`: predictor columns and selected responses used by
  the fitted model, in the same sample order.
- `nested_validation_predictions.csv`: one row per matched sample and response;
  includes `observed` and `nested_held_out_predicted` in response units.
- `response_metrics.csv`: nested predictive metrics by response.
- `component_validation_scores.csv` and
  `component_selection_cv_predictions_all_components.csv`: component
  diagnostics.
- `pls_component_1_loadings.csv`, and, when selected in the run,
  `vip_scores.csv` and `band_trait_correlations.csv`.
- `pairwise_group_transfer.csv` when ecological-scale transfer assessment was
  enabled for the run.

Use `context["files"]["nested_validation_predictions.csv"]` to open a named
input and `context["output_dir"] / "my_result.csv"` to write a result. Spectrology
collects regular files created in the output directory, including files in
subdirectories. Return values must be JSON serializable (or convertible by
`str`) and should summarize results rather than duplicate large outputs.

The CSVs are supplied as paths, not in-memory data frames. For example, use
`pandas.read_csv(context["files"]["nested_validation_predictions.csv"])` when
pandas is installed, or Python's built-in `csv.DictReader` as shown in
[`template.py`](template.py). The nested predictions are held-out predictions
from this run's cross-validation. They are useful for residual inspection and
follow-on summaries, but they are not a separate independent test set. Keep
feature selection and tuning inside training folds when estimating performance.
Preserve sample IDs, response units, spectral band labels, and relevant manifest
settings in derived outputs so they remain traceable to the analysis.

## Permissions and limits

The Python file is executed as a local child process under the same operating
system account as Spectrology. **It is not sandboxed.** The script can access the
filesystem, network, and installed Python packages available to that account.
Only run code you trust. Spectrology's Python process runs the script only after the
user selects it and clicks the run button.

The current implementation limits scripts to 1 MB, the zipped input bundle to
512 MB, execution to 30 minutes, and collected outputs to 1 GB. The local job
service serializes custom pipelines with raster jobs. Scripts must write their
deliverables under the supplied output directory; Spectrology packages those files
and the log into a ZIP. Files remain in Spectrology's temporary local work directory
until the service exits.

## Reproducibility guidance

- Read the manifest and record any additional parameters, package versions,
  seeds, and transformations in your output files.
- Treat the predictions as nested cross-validation outputs. Do not tune a new
  analysis on these same predictions and then report them as independent
  validation.
- Keep transformations, feature selection, and tuning inside training folds
  when estimating predictive performance.
- Explain how custom outputs relate to Spectrology's sample IDs, response units,
  band axis, missing-data handling, and grouping strategy.
