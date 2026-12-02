/* Run the real `seqcontrol audit` in the browser.

   Python and numpy are compiled to WebAssembly (Pyodide); the seqcontrol wheel is the
   one built from this repository and served beside this page. The audit itself is
   seqcontrol.audit — this file only moves data in and out of it and computes no number
   of its own, exactly as space/app.py does for the HuggingFace Space.

   Nothing is uploaded. The page is static files; the CSV is read inside the tab. */

(function () {
  "use strict";

  var PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.8/full/";

  // Above this, a browser is the wrong place: the audit is fast but WebAssembly is
  // slower than native, and the page would appear to hang. The command line has no cap.
  var MAX_ROWS = 50000;

  var state = { csv: null, name: null, pyodide: null, loading: null, result: null };

  var $ = function (id) { return document.getElementById(id); };

  function setStatus(text, isError) {
    var s = $("status");
    s.textContent = text || "";
    s.className = "status" + (isError ? " err" : "");
  }

  function log(line) {
    var box = $("log");
    box.hidden = false;
    box.textContent += (box.textContent ? "\n" : "") + line;
    box.scrollTop = box.scrollHeight;
  }

  function ready() {
    $("run").disabled = state.csv === null;
  }

  /* ---------- choosing a file ---------- */

  /* Data rows, i.e. not counting the header or a trailing newline. */
  function rowCount(text) {
    return Math.max(0, text.replace(/\n+$/, "").split("\n").length - 1);
  }

  function useCsv(text, name, fromExample) {
    state.csv = text;
    state.name = name;
    $("file-name").textContent = name + " (" + rowCount(text).toLocaleString() + " rows)";
    Array.prototype.forEach.call(document.querySelectorAll(".ex"), function (b) {
      b.setAttribute("aria-pressed", String(fromExample === b.dataset.file));
    });
    setStatus("");
    ready();
  }

  $("csv-input").addEventListener("change", function (e) {
    var f = e.target.files && e.target.files[0];
    if (!f) return;
    var r = new FileReader();
    r.onload = function () { useCsv(String(r.result), f.name, null); };
    r.onerror = function () { setStatus("could not read that file", true); };
    r.readAsText(f);
  });

  /* The repository's own example tables, so the page works with nothing to hand. */
  function buildExamples(data) {
    var host = $("examples");
    var labels = {};
    data.sets.forEach(function (s) { labels[s.example] = s.description || s.name; });

    data.examples.forEach(function (file) {
      var b = el("button", "ex");
      b.type = "button";
      b.dataset.file = file;
      b.textContent = labels[file] || file;
      b.setAttribute("aria-pressed", "false");
      b.addEventListener("click", function () {
        setStatus("fetching " + file + "…");
        fetch("examples/" + file)
          .then(function (r) {
            if (!r.ok) throw new Error("HTTP " + r.status);
            return r.text();
          })
          .then(function (t) {
            useCsv(t, file, file);
            var set = data.sets.filter(function (s) { return s.example === file; })[0];
            if (set) {
              $("predictor").value = "Evo 2 " + data.model + " (" + data.window_bp + " bp windows)";
              $("variant-set").value = set.n + " variants, " + (set.description || set.name);
              $("label-source").value = "MITOMAP and ClinVar, as described in the repository";
            }
          })
          .catch(function (e) { setStatus("could not fetch " + file + ": " + e.message, true); });
      });
      host.appendChild(b);
    });
  }

  function el(tag, cls) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    return n;
  }

  /* ---------- Pyodide ---------- */

  function loadScript(src) {
    return new Promise(function (resolve, reject) {
      var s = document.createElement("script");
      s.src = src;
      s.onload = resolve;
      s.onerror = function () { reject(new Error("could not load " + src)); };
      document.head.appendChild(s);
    });
  }

  function bootPython(data) {
    if (state.pyodide) return Promise.resolve(state.pyodide);
    if (state.loading) return state.loading;

    var wheel = new URL("wheels/" + data.wheel, location.href).href;

    state.loading = loadScript(PYODIDE + "pyodide.js")
      .then(function () {
        log("loading Python (WebAssembly)…");
        setStatus("loading Python…");
        return window.loadPyodide({ indexURL: PYODIDE });
      })
      .then(function (py) {
        state.pyodide = py;
        log("Pyodide " + py.version + " ready");
        setStatus("loading numpy…");
        log("loading numpy and micropip…");
        return py.loadPackage(["numpy", "micropip"]).then(function () { return py; });
      })
      .then(function (py) {
        setStatus("installing seqcontrol…");
        log("installing " + data.wheel + "…");
        py.globals.set("_wheel_url", wheel);
        // deps=False: the wheel declares typer for the command line, which the page
        // never uses. The audit itself needs only numpy and the standard library.
        return py.runPythonAsync(
          "import micropip\n" +
          "await micropip.install(_wheel_url, deps=False)\n"
        ).then(function () { return py; });
      })
      .then(function (py) {
        return py.runPythonAsync(PY_GLUE).then(function () {
          log("seqcontrol ready");
          return py;
        });
      })
      .catch(function (e) {
        state.loading = null;
        throw e;
      });

    return state.loading;
  }

  /* The Python side. It calls seqcontrol.audit and nothing else, and returns the card
     and the full JSON as text. */
  var PY_GLUE = [
    "import json, pathlib",
    "from seqcontrol import audit as _A",
    "from seqcontrol.card import render_card as _render",
    "from seqcontrol import __version__ as _ver",
    "",
    "def _run(csv_text, name, predictor, variant_set, label_source,",
    "         gene_col, label_col, score_col, direction, n_boot, min_pairs):",
    "    path = pathlib.Path('/tmp') / name",
    "    path.parent.mkdir(parents=True, exist_ok=True)",
    "    path.write_text(csv_text, encoding='utf-8')",
    "    table = _A.read_scores(path, score_col, label_col, gene_col, direction)",
    "    result = _A.audit(",
    "        table,",
    "        predictor.strip() or 'unnamed predictor',",
    "        variant_set.strip() or 'unnamed variant set',",
    "        label_source.strip() or 'not stated',",
    "        None,",
    "        int(n_boot),",
    "        0,",
    "        int(min_pairs),",
    "        10,",
    "    )",
    "    result['command'] = (",
    "        'seqcontrol audit %s --predictor \"%s\" --variant-set \"%s\" '",
    "        '--label-source \"%s\" --direction %s --n-boot %d --seed 0 --min-pairs %d --bins 10'",
    "        % (name, predictor, variant_set, label_source, direction, int(n_boot), int(min_pairs))",
    "    )",
    "    card = _render(result)",
    "    skipped = getattr(table, 'skipped', None)",
    "    note = ''",
    "    if skipped:",
    "        note = ', '.join('%s %s' % (v, k) for k, v in skipped.items())",
    "    return json.dumps({",
    "        'card': card,",
    "        'json': json.dumps(result, indent=2) + '\\n',",
    "        'skipped': note,",
    "        'version': _ver,",
    "    })",
    ""
  ].join("\n");

  /* ---------- running ---------- */

  function download(name, text, type) {
    var blob = new Blob([text], { type: type || "text/plain;charset=utf-8" });
    var url = URL.createObjectURL(blob);
    var a = document.createElement("a");
    a.href = url;
    a.download = name;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(function () { URL.revokeObjectURL(url); }, 2000);
  }

  function showResult(payload, seconds) {
    state.result = payload;
    var host = $("card");
    var md = payload.card;
    if (payload.skipped) {
      md = "> Rows left out of the audit: " + payload.skipped + ".\n\n" + md;
    }
    host.innerHTML = window.seqcontrol.markdown(md);
    $("result").hidden = false;
    setStatus("done in " + seconds.toFixed(1) + " s");
    log("audit finished in " + seconds.toFixed(1) + " s");
    $("result").scrollIntoView({ behavior: "smooth", block: "start" });
  }

  function run(data) {
    var rows = rowCount(state.csv);
    if (rows > MAX_ROWS) {
      setStatus("", false);
      $("card").innerHTML = window.seqcontrol.markdown(
        "**That table has about " + rows.toLocaleString() + " rows, and this page stops at " +
        MAX_ROWS.toLocaleString() + ".**\n\nThe audit itself handles far more — the whole " +
        "ClinVar missense bench, 61,116 variants, runs on the command line — but WebAssembly " +
        "is slower than native and the tab would look frozen. Run it locally instead:\n\n" +
        "```bash\npip install git+https://github.com/Dar-kSun/seqcontrol.git\n" +
        "seqcontrol audit yourfile.csv\n```"
      );
      $("result").hidden = false;
      return;
    }

    $("run").disabled = true;
    var t0 = performance.now();

    bootPython(data)
      .then(function (py) {
        setStatus("auditing " + rows.toLocaleString() + " rows…");
        var fn = py.globals.get("_run");
        var out = fn(
          state.csv,
          state.name || "scores.csv",
          $("predictor").value,
          $("variant-set").value,
          $("label-source").value,
          $("col-gene").value.trim() || "gene",
          $("col-label").value.trim() || "label",
          $("col-score").value.trim() || "score",
          $("direction").value,
          Number($("n-boot").value) || 200,
          Number($("min-pairs").value) || 0
        );
        var payload = JSON.parse(out);
        fn.destroy();
        showResult(payload, (performance.now() - t0) / 1000);
      })
      .catch(function (e) {
        var msg = String(e && e.message ? e.message : e);
        // A Python traceback ends with the line that matters; show that, keep the rest in the log.
        var lines = msg.trim().split("\n");
        var last = lines[lines.length - 1];
        setStatus(last.slice(0, 160), true);
        log(msg);
        $("card").innerHTML = window.seqcontrol.markdown(
          "**That did not run.**\n\n```\n" + last + "\n```\n\nIf the file is a score table, " +
          "check the column names under *Column names and options*. The full message is in the " +
          "log above."
        );
        $("result").hidden = false;
      })
      .then(function () { $("run").disabled = state.csv === null; });
  }

  /* ---------- wire up ---------- */

  window.seqcontrol.ready.then(function (data) {
    buildExamples(data);
    $("run").addEventListener("click", function () { run(data); });
    $("dl-json").addEventListener("click", function () {
      if (state.result) {
        download((state.name || "scores").replace(/\.csv$/i, "") + "_audit.json",
          state.result.json, "application/json");
      }
    });
    $("dl-md").addEventListener("click", function () {
      if (state.result) {
        download((state.name || "scores").replace(/\.csv$/i, "") + "_card.md",
          state.result.card, "text/markdown");
      }
    });
    ready();
  });
})();
