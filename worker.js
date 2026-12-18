// Runs the Python dnastore codec in the browser with Pyodide, off the main thread.
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v0.29.5/full/";
const PY_FILES = ["__init__.py", "gf.py", "codec.py", "simulate.py", "browser.py"];
importScripts(PYODIDE + "pyodide.js");

const ready = (async () => {
  postMessage({ status: "Đang tải Python (Pyodide)…" });
  const py = await loadPyodide({ indexURL: PYODIDE });
  postMessage({ status: "Đang tải numpy…" });
  await py.loadPackage("numpy");
  py.FS.mkdirTree("/home/pyodide/dnastore");
  for (const f of PY_FILES) {
    const r = await fetch("dnastore/" + f, { cache: "no-cache" });
    if (!r.ok) throw new Error("không tải được " + f);
    py.FS.writeFile("/home/pyodide/dnastore/" + f, await r.text());
  }
  py.runPython("import sys; sys.path.insert(0, '/home/pyodide'); from dnastore import browser");
  return py.globals.get("browser");
})();

onmessage = async ({ data: { id, fn, args } }) => {
  try {
    const b = await ready;
    if (fn === "ready") return postMessage({ id, result: b.options() });
    const result = JSON.parse(b[fn](...args));
    const files = {};
    for (const name of result.files || []) {
      const proxy = b.get_file(name);
      files[name] = proxy.toJs();
      proxy.destroy();
    }
    postMessage({ id, result, files });
  } catch (e) {
    postMessage({ id, error: String(e.message || e).split("\n").filter(Boolean).pop() });
  }
};
