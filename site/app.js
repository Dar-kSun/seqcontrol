/* seqcontrol front page: render the committed measurements, and a small markdown
   renderer for audit cards. No third-party JavaScript.

   Every number shown here comes from site/data.json, which scripts/build_site.py
   generates from results/*.json. Nothing is written into this file by hand. */

(function () {
  "use strict";

  var LO = 0.5, HI = 1.0; // the AUROC axis: chance to perfect

  function pct(v) {
    var t = (v - LO) / (HI - LO);
    return Math.max(0, Math.min(1, t)) * 100;
  }

  function num(v, d) {
    if (v === null || v === undefined || !isFinite(v)) return "—";
    return v.toFixed(d === undefined ? 3 : d);
  }

  /* "value [low, high]", or just the value where the results carry no interval. */
  function fmt(est, d) {
    if (!est) return "—";
    if (!est.ci95) return num(est.value, d);
    return num(est.value, d) + " [" + num(est.ci95[0], d) + ", " + num(est.ci95[1], d) + "]";
  }

  function el(tag, cls, text) {
    var n = document.createElement(tag);
    if (cls) n.className = cls;
    if (text !== undefined) n.textContent = text;
    return n;
  }

  /* ---------- the leakage chart ---------- */

  function chartRow(s) {
    var row = el("div", "chart-row");

    var lab = el("div", "chart-label");
    lab.appendChild(el("span", "name", s.name));
    lab.appendChild(el("span", "meta", s.n + " variants · " + s.genes + " genes"));
    row.appendChild(lab);

    var track = el("div", "track");

    // The gene-only bracket: leave-one-out (biased low) to in-sample (biased high).
    var a = pct(s.gene_prior_loo.value), b = pct(s.gene_prior_in_sample.value);
    var band = el("div", "band");
    band.style.left = Math.min(a, b) + "%";
    band.style.width = Math.abs(b - a) + "%";
    band.title =
      "A score that knows only the gene reaches " +
      num(s.gene_prior_loo.value) + " (leave-one-variant-out, biased low) to " +
      num(s.gene_prior_in_sample.value) + " (in-sample, biased high).";
    track.appendChild(band);

    // The model's AUROC with its 95% interval.
    if (s.auroc.ci95) {
      var ci = el("div", "ci");
      ci.style.left = pct(s.auroc.ci95[0]) + "%";
      ci.style.width = (pct(s.auroc.ci95[1]) - pct(s.auroc.ci95[0])) + "%";
      track.appendChild(ci);
    }
    var dot = el("div", "dot");
    dot.style.left = pct(s.auroc.value) + "%";
    dot.title = "Model AUROC on the whole set: " + fmt(s.auroc);
    track.appendChild(dot);

    // The within-gene AUROC, where the set has enough pairs to report one.
    if (s.within_gene_auroc) {
      var w = el("div", "within");
      w.style.left = pct(s.within_gene_auroc.value) + "%";
      w.title = "Within-gene AUROC (" + s.within_gene_pairs + " pairs): " +
        fmt(s.within_gene_auroc);
      track.appendChild(w);
    }

    var tag = el("div", "row-read");
    if (s.within_gene_auroc) {
      tag.appendChild(el("span", "pill ok", "within-gene " + num(s.within_gene_auroc.value)));
      tag.appendChild(el("span", "pill-n", s.within_gene_pairs + " pairs"));
    } else {
      tag.appendChild(el("span", "pill warn", "INSUFFICIENT_DATA"));
      tag.appendChild(el("span", "pill-n", "only " + s.within_gene_pairs + " within-gene pairs"));
    }
    track.appendChild(tag);

    row.appendChild(track);
    return row;
  }

  function axisRow() {
    var row = el("div", "axis-row");
    row.appendChild(el("div", "chart-label axis-name", "AUROC"));
    var track = el("div", "track axis");
    for (var v = 0.5; v <= 1.0001; v += 0.1) {
      var t = el("span", "tick", v.toFixed(1));
      t.style.left = pct(v) + "%";
      track.appendChild(t);
    }
    row.appendChild(track);
    return row;
  }

  function legend() {
    var box = el("div", "legend");
    function item(swatchCls, text, kind) {
      var s = el("span");
      var sw = el("span", (kind || "swatch") + " " + swatchCls);
      s.appendChild(sw);
      s.appendChild(document.createTextNode(text));
      return s;
    }
    box.appendChild(item("sw-band", "gene-only score, bracketed"));
    box.appendChild(item("sw-dot", "model AUROC, 95% interval", "dot-swatch"));
    box.appendChild(item("sw-within", "within-gene AUROC", "dot-swatch"));
    return box;
  }

  function renderChart(data) {
    var host = document.getElementById("leakage-chart");
    host.textContent = "";
    data.sets.forEach(function (s) { host.appendChild(chartRow(s)); });
    host.appendChild(axisRow());
    host.appendChild(legend());

    var head = data.sets.filter(function (s) { return s.headline; })[0] || data.sets[0];
    document.getElementById("chart-caption").textContent =
      "Evo 2 " + data.model + ", " + data.window_bp + " bp windows; " + data.n_boot +
      " gene-cluster resamples. On the " + head.name + " set the bracket reaches past the model, " +
      "and only " + head.within_gene_pairs + " pathogenic-benign pairs share a gene — too few to " +
      "tell the two apart, so the audit reports no within-gene AUROC at all.";
  }

  /* ---------- stat tiles ---------- */

  function tile(value, key, cls) {
    var d = el("div", "stat" + (cls ? " " + cls : ""));
    d.appendChild(el("span", "v", value));
    d.appendChild(el("span", "k", key));
    return d;
  }

  function renderStats(data) {
    var host = document.getElementById("stat-row");
    host.textContent = "";
    var byId = {};
    data.sets.forEach(function (s) { byId[s.id] = s; });
    var head = byId.trna || data.sets[0];
    var prot = byId.protein;

    host.appendChild(tile(num(head.auroc.value), "AUROC on " + head.n + " mtDNA tRNA variants"));
    host.appendChild(tile(
      num(head.gene_prior_loo.value) + "–" + num(head.gene_prior_in_sample.value),
      "what a score knowing only the gene reaches", "flag"));
    host.appendChild(tile(String(head.within_gene_pairs),
      "pairs sharing a gene: too few to decide", "flag"));
    if (prot) {
      host.appendChild(tile(num(prot.within_gene_auroc.value),
        "within-gene AUROC where there are " + prot.within_gene_pairs + " pairs", "good"));
    }
  }

  /* ---------- controls table ---------- */

  function renderControls(data) {
    var t = document.getElementById("controls-tbl");
    var head = el("thead");
    var hr = el("tr");
    ["Control", "Native AUROC", "Under the control", "CDI"].forEach(function (h) {
      hr.appendChild(el("th", null, h));
    });
    head.appendChild(hr);
    t.insertBefore(head, t.firstChild);

    var body = el("tbody");
    data.controls.forEach(function (c) {
      var tr = el("tr");
      var nameCell = el("td", "name");
      nameCell.appendChild(document.createTextNode(c.name));
      nameCell.appendChild(el("span", "what", c.what));
      tr.appendChild(nameCell);
      tr.appendChild(el("td", null, fmt(c.auroc_native)));
      tr.appendChild(el("td", null, fmt(c.auroc_control)));
      tr.appendChild(el("td", null, fmt(c.cdi, 2)));
      body.appendChild(tr);
    });
    t.appendChild(body);
  }

  function renderProvenance(data) {
    document.getElementById("provenance").textContent =
      "seqcontrol " + data.seqcontrol_version + " · model " + data.model +
      " · every number on this page is generated from results/*.json by scripts/build_site.py";
    var n = data.sets.map(function (s) { return s.n; }).reduce(function (a, b) { return a + b; }, 0);
    document.getElementById("lim-n").textContent =
      "Mitochondrial DNA was chosen because its answer key is trustworthy, not because it is " +
      "large: " + n + " variants across the three sets here, the largest of them " +
      Math.max.apply(null, data.sets.map(function (s) { return s.n; })) +
      ". A null result at these sizes is not evidence of no effect.";
  }

  /* ---------- a small markdown renderer for audit cards ---------- */

  function esc(s) {
    return s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  function inline(s) {
    return esc(s)
      .replace(/`([^`]+)`/g, "<code>$1</code>")
      .replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>")
      .replace(/(^|[\s(])_([^_]+)_($|[\s).,;:])/g, "$1<em>$2</em>$3")
      .replace(/\[([^\]]+)\]\(([^)]+)\)/g, function (m, text, href) {
        if (!/^(https?:|#|\.|\/)/.test(href)) return text;
        return '<a href="' + href + '" rel="noopener">' + text + "</a>";
      });
  }

  function splitRow(line) {
    var cells = line.trim().replace(/^\|/, "").replace(/\|$/, "").split("|");
    return cells.map(function (c) { return c.trim(); });
  }

  function isDivider(line) {
    return /^\s*\|?[\s:-]*-[\s:|-]*\|?\s*$/.test(line) && line.indexOf("-") !== -1;
  }

  function markdown(src) {
    var lines = String(src).replace(/\r\n/g, "\n").split("\n");
    var out = [], i = 0, para = [];

    function flushPara() {
      if (para.length) {
        out.push("<p>" + inline(para.join(" ")) + "</p>");
        para = [];
      }
    }

    while (i < lines.length) {
      var line = lines[i];

      if (/^```/.test(line)) {
        flushPara();
        var code = [];
        i++;
        while (i < lines.length && !/^```/.test(lines[i])) { code.push(lines[i]); i++; }
        i++;
        out.push("<pre>" + esc(code.join("\n")) + "</pre>");
        continue;
      }

      // A table: a pipe row followed by a divider row.
      if (line.indexOf("|") !== -1 && i + 1 < lines.length && isDivider(lines[i + 1])) {
        flushPara();
        var header = splitRow(line);
        i += 2;
        var rows = [];
        while (i < lines.length && lines[i].indexOf("|") !== -1 && lines[i].trim() !== "") {
          rows.push(splitRow(lines[i])); i++;
        }
        var html = "<table><thead><tr>";
        header.forEach(function (h) { html += "<th>" + inline(h) + "</th>"; });
        html += "</tr></thead><tbody>";
        rows.forEach(function (r) {
          html += "<tr>";
          r.forEach(function (c) { html += "<td>" + inline(c) + "</td>"; });
          html += "</tr>";
        });
        out.push(html + "</tbody></table>");
        continue;
      }

      var h = /^(#{1,4})\s+(.*)$/.exec(line);
      if (h) {
        flushPara();
        var lvl = Math.min(h[1].length, 4);
        out.push("<h" + lvl + ">" + inline(h[2]) + "</h" + lvl + ">");
        i++;
        continue;
      }

      if (/^\s*>\s?/.test(line)) {
        flushPara();
        var quote = [];
        while (i < lines.length && /^\s*>\s?/.test(lines[i])) {
          quote.push(lines[i].replace(/^\s*>\s?/, "")); i++;
        }
        out.push("<blockquote>" + inline(quote.join(" ")) + "</blockquote>");
        continue;
      }

      if (/^\s*[-*]\s+/.test(line)) {
        flushPara();
        var items = [];
        while (i < lines.length && /^\s*[-*]\s+/.test(lines[i])) {
          items.push(lines[i].replace(/^\s*[-*]\s+/, "")); i++;
        }
        out.push("<ul>" + items.map(function (t) { return "<li>" + inline(t) + "</li>"; }).join("") + "</ul>");
        continue;
      }

      if (line.trim() === "") { flushPara(); i++; continue; }

      para.push(line.trim());
      i++;
    }
    flushPara();
    return out.join("\n");
  }

  /* ---------- boot ---------- */

  var ready = fetch("data.json", { cache: "no-cache" })
    .then(function (r) {
      if (!r.ok) throw new Error("data.json: HTTP " + r.status);
      return r.json();
    })
    .then(function (data) {
      renderChart(data);
      renderStats(data);
      renderControls(data);
      renderProvenance(data);
      return data;
    })
    .catch(function (e) {
      var host = document.getElementById("leakage-chart");
      if (host) {
        host.textContent =
          "Could not load the measurements (" + e.message + "). The numbers are in " +
          "results/ in the repository.";
      }
      throw e;
    });

  window.seqcontrol = { markdown: markdown, fmt: fmt, ready: ready };
})();
