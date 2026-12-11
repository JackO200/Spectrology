/*
 * Browser bridge between the Canopy UI and the standalone Python analysis.
 * Pyodide and NumPy run in a dedicated worker so cross-validation does not
 * block the page. Input tables are sent from memory and never uploaded.
 */
const PYODIDE_VERSION = "314.0.8";
const PYODIDE_CDN = `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`;
let runtimePromise;

async function getRuntime() {
  if (!runtimePromise) {
    importScripts(`${PYODIDE_CDN}pyodide.js`);
    runtimePromise = (async () => {
      const runtime = await loadPyodide({ indexURL: PYODIDE_CDN });
      await runtime.loadPackage("numpy");
      const response = await fetch(new URL("analysis.py", self.location.href));
      if (!response.ok) throw new Error(`Could not load analysis.py (${response.status}).`);
      runtime.FS.writeFile("/analysis.py", await response.text());
      return runtime;
    })().catch((error) => {
      runtimePromise = undefined;
      throw error;
    });
  }
  return runtimePromise;
}

self.onmessage = async ({ data }) => {
  if (data?.type !== "run") return;
  try {
    const runtime = await getRuntime();
    runtime.globals.set("payload_json", JSON.stringify(data.payload));
    const encoded = await runtime.runPythonAsync(`
import json, sys
sys.path.insert(0, "/")
from analysis import run_analysis
from js import postMessage

def report_progress(completed, total):
    postMessage(json.dumps({"type": "progress", "completed": completed, "total": total}))

result = run_analysis(json.loads(payload_json), report_progress)
json.dumps(result, allow_nan=False)
`);
    const jsonText = encoded.toJs ? encoded.toJs() : String(encoded);
    if (encoded.destroy) encoded.destroy();
    runtime.globals.delete("payload_json");
    self.postMessage({ type: "result", result: JSON.parse(jsonText) });
  } catch (error) {
    self.postMessage({ type: "error", message: error?.message || String(error) });
  }
};
