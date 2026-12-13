"""Starter for an advanced Canopy post-PLSR Python pipeline.

Canopy calls ``run_canopy(context)`` after a completed PLSR run. It supplies
matched input CSV files and the run manifest as paths; write any deliverables
inside ``context["output_dir"]``. This example summarizes held-out residuals.
"""

import csv
import json
from pathlib import Path


def run_canopy(context):
    """Create a small response-level residual summary and return run metadata."""
    inputs = context["files"]
    output_dir = Path(context["output_dir"])
    predictions_path = inputs["nested_validation_predictions.csv"]

    # Each row is one matched sample and response from Canopy's nested CV.
    grouped = {}
    with predictions_path.open("r", encoding="utf-8-sig", newline="") as source:
        for row in csv.DictReader(source):
            response = row["response"]
            observed = float(row["observed"])
            predicted = float(row["nested_held_out_predicted"])
            values = grouped.setdefault(response, {"n": 0, "squared_error": 0.0, "bias_sum": 0.0})
            values["n"] += 1
            values["squared_error"] += (predicted - observed) ** 2
            values["bias_sum"] += predicted - observed

    summary_path = output_dir / "custom_residual_summary.csv"
    with summary_path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.writer(target)
        writer.writerow(["response", "samples_n", "nested_rmse", "nested_bias"])
        for response, values in grouped.items():
            n = values["n"]
            writer.writerow([response, n, (values["squared_error"] / n) ** 0.5, values["bias_sum"] / n])

    # Read Canopy's manifest directly when method choices or input metadata matter.
    manifest = json.loads(Path(context["manifest_path"]).read_text(encoding="utf-8"))
    return {
        "message": "Created a residual summary from Canopy nested held-out predictions.",
        "responses_summarized": list(grouped),
        "sample_rows": sum(values["n"] for values in grouped.values()),
        "canopy_validation": manifest.get("settings", {}).get("validation"),
        "output_file": summary_path.name,
    }
