/* PlasmidPerm desktop interface.
 *
 * Plain ES2020 against the local API: no framework and no CDN, because the
 * application has to work with no network at all inside the macOS bundle.
 */
"use strict";

const $ = (id) => document.getElementById(id);
const state = {
  files: [],
  plasmids: new Set(["pKJK5"]),
  ranks: [],
  result: null,
};

/* ---------------------------------------------------------------- startup */

async function boot() {
  try {
    const status = await (await fetch("/api/status")).json();
    $("version").textContent = "version " + status.version;
    state.ranks = status.ranks || [];
    renderPlasmids(status.plasmids || []);
    renderRanks(state.ranks);
    if (!status.models_ready) {
      showError(
        "The models could not be found",
        (status.error || "PlasmidPerm could not find its Metadata directory.") +
          "\n\nSet PLASMIDPERM_DATA to the directory holding pKJK5_model.pkl."
      );
    }
  } catch (err) {
    showError("The interface could not reach its own service", String(err));
  }
}

function renderPlasmids(names) {
  const box = $("plasmids");
  box.textContent = "";
  for (const name of names) {
    const chip = document.createElement("button");
    chip.type = "button";
    chip.className = "chip";
    chip.textContent = name;
    chip.setAttribute("aria-pressed", String(state.plasmids.has(name)));
    chip.addEventListener("click", () => {
      if (state.plasmids.has(name)) state.plasmids.delete(name);
      else state.plasmids.add(name);
      if (state.plasmids.size === 0) state.plasmids.add(name);
      for (const c of box.children)
        c.setAttribute("aria-pressed", String(state.plasmids.has(c.textContent)));
    });
    box.appendChild(chip);
  }
}

function renderRanks(ranks) {
  const select = $("rank");
  select.textContent = "";
  for (const rank of ranks) {
    const option = document.createElement("option");
    option.value = option.textContent = rank;
    if (rank === "Order") option.selected = true;
    select.appendChild(option);
  }
}

/* ------------------------------------------------------------------ input */

function addFiles(list) {
  for (const file of list) state.files.push(file);
  renderFiles();
}

function renderFiles() {
  const ul = $("filelist");
  ul.textContent = "";
  state.files.forEach((file, index) => {
    const li = document.createElement("li");
    const name = document.createElement("b");
    name.textContent = file.name;
    name.style.fontWeight = "400";
    const size = document.createElement("span");
    size.textContent = (file.size / 1024).toFixed(0) + " kB ✕";
    size.style.cursor = "pointer";
    size.title = "Remove this file";
    size.addEventListener("click", () => {
      state.files.splice(index, 1);
      renderFiles();
    });
    li.append(name, size);
    ul.appendChild(li);
  });
}

function wireInput() {
  const zone = $("dropzone");
  const input = $("files");
  zone.addEventListener("click", () => input.click());
  zone.addEventListener("keydown", (e) => {
    if (e.key === "Enter" || e.key === " ") {
      e.preventDefault();
      input.click();
    }
  });
  input.addEventListener("change", () => {
    addFiles(input.files);
    input.value = "";
  });
  for (const event of ["dragenter", "dragover"])
    zone.addEventListener(event, (e) => {
      e.preventDefault();
      zone.classList.add("over");
    });
  for (const event of ["dragleave", "drop"])
    zone.addEventListener(event, (e) => {
      e.preventDefault();
      zone.classList.remove("over");
    });
  zone.addEventListener("drop", (e) => {
    if (e.dataTransfer && e.dataTransfer.files) addFiles(e.dataTransfer.files);
  });

  $("interval").addEventListener("input", (e) => {
    $("interval-value").textContent = e.target.value + "%";
  });

  $("load-example").addEventListener("click", async () => {
    try {
      const text = await (await fetch("/api/example")).text();
      $("paste").value = text;
      $("paste-wrap").open = true;
    } catch (err) {
      showError("The example could not be loaded", String(err));
    }
  });

  $("run").addEventListener("click", () => run(false));
  $("check").addEventListener("click", () => run(true));
  for (const button of document.querySelectorAll("[data-save]"))
    button.addEventListener("click", () => save(button.dataset.save));
}

function formData() {
  const body = new FormData();
  for (const file of state.files) body.append("files", file);
  const text = $("paste").value.trim();
  if (text) body.append("text", text);
  body.append("plasmid", [...state.plasmids].join(","));
  body.append("rank", $("rank").value);
  body.append("interval", String(Number($("interval").value) / 100));
  body.append("run_qc", String($("run-qc").checked));
  body.append("auto_orient", String($("auto-orient").checked));
  body.append("strict", String($("strict").checked));
  body.append("tree", String($("tree").checked));
  return body;
}

/* ------------------------------------------------------------------- runs */

async function run(qcOnly) {
  const body = formData();
  if (!state.files.length && !$("paste").value.trim()) {
    showError("No sequences yet", "Choose a FASTA file or paste a sequence first.");
    return;
  }
  setBusy(true, qcOnly ? "Checking the input…" : "Predicting…");
  try {
    const response = await fetch(qcOnly ? "/api/qc" : "/api/predict", {
      method: "POST",
      body,
    });
    const payload = await response.json();
    if (!response.ok) {
      showError(
        qcOnly ? "The input could not be checked" : "The prediction did not run",
        payload.detail || response.statusText
      );
      return;
    }
    if (qcOnly) {
      state.result = null;
      showResults({ qc: payload, rows: [] });
    } else {
      state.result = payload;
      showResults(payload);
    }
  } catch (err) {
    showError("The request failed", String(err));
  } finally {
    setBusy(false);
  }
}

function setBusy(on, message) {
  $("busy").hidden = !on;
  if (on) {
    $("busy-text").textContent = message || "Working…";
    $("welcome").hidden = true;
    $("results").hidden = true;
    $("error").hidden = true;
  }
  $("run").disabled = on;
  $("check").disabled = on;
}

function showError(title, text) {
  $("error-title").textContent = title;
  $("error-text").textContent = text;
  $("error").hidden = false;
  $("busy").hidden = true;
  $("welcome").hidden = true;
}

/* ---------------------------------------------------------------- results */

function showResults(payload) {
  $("welcome").hidden = true;
  $("error").hidden = true;
  $("results").hidden = false;
  renderQC(payload.qc);
  renderTable(payload.rows || []);
  renderCharts(payload);
  renderTree(payload);
  $("download-card").hidden = !(payload.rows && payload.rows.length);
  $("main").scrollTop = 0;
}

function metric(value, label, tone) {
  const box = document.createElement("div");
  box.className = "metric" + (tone ? " " + tone : "");
  const v = document.createElement("div");
  v.className = "value";
  v.textContent = value;
  const l = document.createElement("div");
  l.className = "label";
  l.textContent = label;
  box.append(v, l);
  return box;
}

function renderQC(qc) {
  const card = $("qc-card");
  if (!qc) {
    card.hidden = true;
    return;
  }
  card.hidden = false;
  const metrics = $("qc-metrics");
  metrics.textContent = "";
  const total = (qc.rows || []).length;
  metrics.append(
    metric(String(total), "sequences"),
    metric(String(qc.ok), "usable", "ok"),
    metric(String(qc.warning), "with warnings", qc.warning ? "warn" : null),
    metric(String(qc.error), "unusable", qc.error ? "bad" : null)
  );
  $("qc-note").textContent =
    "The model was trained on sequences of " +
    qc.expected_length[0] +
    "–" +
    qc.expected_length[1] +
    " bases. Anything far outside that range is extrapolation.";

  const issues = $("qc-issues");
  issues.textContent = "";
  for (const issue of qc.global || []) issues.appendChild(issueLine(issue.level, "", issue.message));
  for (const row of qc.rows || []) {
    if (row.status === "ok") continue;
    issues.appendChild(
      issueLine(
        row.status,
        row.tag,
        (row.issues || "") + (row.reverse_complemented ? " (reverse-complemented)" : "")
      )
    );
  }
}

function issueLine(level, tag, message) {
  const div = document.createElement("div");
  div.className = "issue";
  const badge = document.createElement("span");
  badge.className = "badge " + (level === "error" ? "error" : level === "warning" ? "warning" : "ok");
  badge.textContent = level;
  div.appendChild(badge);
  const body = document.createElement("div");
  if (tag) {
    const name = document.createElement("b");
    name.textContent = tag + ": ";
    body.appendChild(name);
  }
  body.append(message || "");
  div.appendChild(body);
  return div;
}

const COLUMNS = [
  ["tag", "Sequence", false],
  ["plasmid", "Plasmid", false],
  ["length", "Length", true],
  ["permissiveness", "Permissiveness", true],
  ["sd", "SD over trees", true],
  ["ci", "Interval", false],
  ["percentile", "Percentile", true],
  ["confidence", "Confidence", true],
  ["closest", "Closest taxon", false],
  ["novelty_percentile", "Novelty", true],
  ["qc_status", "Check", false],
];

function renderTable(rows) {
  const card = $("summary-card");
  if (!rows.length) {
    card.hidden = true;
    return;
  }
  card.hidden = false;

  const metrics = $("summary-metrics");
  metrics.textContent = "";
  const tags = new Set(rows.map((r) => r.tag));
  const confident = rows.filter((r) => r.confidence >= 0.5).length;
  const novel = rows.filter((r) => r.novelty_percentile >= 95).length;
  metrics.append(
    metric(String(tags.size), "sequences scored"),
    metric(String(rows.length), "predictions"),
    metric(confident + "/" + rows.length, "confidence ≥ 0.5", confident ? "ok" : "warn")
  );
  if (novel) metrics.append(metric(String(novel), "outside training range", "warn"));

  const rankKey = Object.keys(rows[0]).find((k) => k.startsWith("closest_"));
  const table = $("table");
  table.textContent = "";
  const thead = document.createElement("thead");
  const hrow = document.createElement("tr");
  for (const [, label] of COLUMNS) {
    const th = document.createElement("th");
    th.textContent = label;
    hrow.appendChild(th);
  }
  thead.appendChild(hrow);
  const tbody = document.createElement("tbody");
  for (const row of rows) {
    const tr = document.createElement("tr");
    for (const [key, , numeric] of COLUMNS) {
      const td = document.createElement("td");
      if (numeric) td.className = "num";
      if (key === "ci") {
        td.textContent = row.ci_low.toFixed(3) + " – " + row.ci_high.toFixed(3);
      } else if (key === "closest") {
        td.textContent = row[rankKey] || "—";
      } else if (key === "percentile") {
        td.textContent = row.percentile.toFixed(1) + "%";
      } else if (key === "qc_status") {
        const badge = document.createElement("span");
        badge.className =
          "badge " + (row.qc_status === "error" ? "error" : row.qc_status === "warning" ? "warning" : "ok");
        badge.textContent = row.qc_status;
        if (row.qc) badge.title = row.qc;
        td.appendChild(badge);
      } else {
        const value = row[key];
        td.textContent = typeof value === "number" ? value.toFixed(key === "length" ? 0 : 3) : value;
      }
      tr.appendChild(td);
    }
    tbody.appendChild(tr);
  }
  table.append(thead, tbody);
}

/* The uncertainty chart: one row per sequence, a rule for the interval across
 * trees and a dot for the forest's mean. One measure, one hue, no legend; the
 * table above is the accessible view of the same numbers. */
function renderCharts(payload) {
  const card = $("chart-card");
  const host = $("charts");
  host.textContent = "";
  const rows = payload.rows || [];
  if (!rows.length) {
    card.hidden = true;
    return;
  }
  card.hidden = false;
  $("chart-note").textContent =
    "The bar spans the " +
    Math.round((payload.interval || 0.95) * 100) +
    "% interval across the " +
    (rows[0].n_trees || 100) +
    " trees of the forest; the dot is their mean. A wide bar means the trees disagree.";

  for (const plasmid of payload.plasmids || []) {
    const subset = rows.filter((r) => r.plasmid === plasmid).slice(0, 60);
    if (!subset.length) continue;
    const block = document.createElement("div");
    block.className = "chartblock";
    const title = document.createElement("h3");
    title.textContent = plasmid;
    block.append(title, errorBarChart(subset));
    if (rows.filter((r) => r.plasmid === plasmid).length > subset.length) {
      const note = document.createElement("p");
      note.className = "muted";
      note.textContent = "Showing the first 60 sequences; the table and the saved files hold them all.";
      block.appendChild(note);
    }
    host.appendChild(block);
  }
}

function errorBarChart(rows) {
  const NS = "http://www.w3.org/2000/svg";
  const rowHeight = 22;
  const padTop = 30;
  const padBottom = 30;
  const longest = Math.max(...rows.map((r) => Math.min(r.tag.length, 28)));
  const labelWidth = Math.min(240, Math.max(80, longest * 6.6 + 24));
  const valueWidth = 96;
  const width = 860;
  const height = padTop + rows.length * rowHeight + padBottom;
  const plotLeft = labelWidth;
  const plotRight = width - valueWidth;

  const lo = Math.min(...rows.map((r) => r.ci_low));
  const hi = Math.max(...rows.map((r) => r.ci_high));
  const span = hi - lo || 1;
  const min = lo - span * 0.05;
  const max = hi + span * 0.05;
  const x = (v) => plotLeft + ((v - min) / (max - min)) * (plotRight - plotLeft);

  const svg = document.createElementNS(NS, "svg");
  svg.setAttribute("class", "chart");
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("role", "img");
  svg.setAttribute("aria-label", "Predicted permissiveness with its interval across trees");

  const axis = document.createElementNS(NS, "g");
  axis.setAttribute("class", "axis");
  const ticks = 5;
  for (let i = 0; i < ticks; i++) {
    const value = min + ((max - min) * i) / (ticks - 1);
    const xp = x(value);
    const grid = document.createElementNS(NS, "line");
    grid.setAttribute("class", "grid");
    grid.setAttribute("x1", xp);
    grid.setAttribute("x2", xp);
    grid.setAttribute("y1", padTop - 6);
    grid.setAttribute("y2", height - padBottom);
    axis.appendChild(grid);
    const label = document.createElementNS(NS, "text");
    label.setAttribute("x", xp);
    label.setAttribute("y", padTop - 12);
    label.setAttribute("text-anchor", "middle");
    label.textContent = value.toFixed(2);
    axis.appendChild(label);
  }
  const axisTitle = document.createElementNS(NS, "text");
  axisTitle.setAttribute("class", "rowlabel");
  axisTitle.setAttribute("x", (plotLeft + plotRight) / 2);
  axisTitle.setAttribute("y", height - 8);
  axisTitle.setAttribute("text-anchor", "middle");
  axisTitle.textContent = "predicted permissiveness";
  axis.appendChild(axisTitle);

  const pctHeader = document.createElementNS(NS, "text");
  pctHeader.setAttribute("class", "rowlabel");
  pctHeader.setAttribute("x", width - 8);
  pctHeader.setAttribute("y", padTop - 12);
  pctHeader.setAttribute("text-anchor", "end");
  pctHeader.textContent = "percentile";
  axis.appendChild(pctHeader);

  svg.appendChild(axis);

  rows.forEach((row, index) => {
    const y = padTop + index * rowHeight + rowHeight / 2;
    const g = document.createElementNS(NS, "g");
    g.setAttribute("class", "row");

    const name = document.createElementNS(NS, "text");
    name.setAttribute("class", "rowlabel name");
    name.setAttribute("x", labelWidth - 12);
    name.setAttribute("y", y + 4);
    name.setAttribute("text-anchor", "end");
    name.textContent = row.tag.length > 28 ? row.tag.slice(0, 27) + "…" : row.tag;
    g.appendChild(name);

    const rule = document.createElementNS(NS, "line");
    rule.setAttribute("class", "rule");
    rule.setAttribute("x1", x(row.ci_low));
    rule.setAttribute("x2", x(row.ci_high));
    rule.setAttribute("y1", y);
    rule.setAttribute("y2", y);
    g.appendChild(rule);

    const dot = document.createElementNS(NS, "circle");
    dot.setAttribute("class", "dot");
    dot.setAttribute("cx", x(row.permissiveness));
    dot.setAttribute("cy", y);
    dot.setAttribute("r", 4.5);
    g.appendChild(dot);

    const value = document.createElementNS(NS, "text");
    value.setAttribute("class", "rowlabel");
    value.setAttribute("x", width - 8);
    value.setAttribute("y", y + 4);
    value.setAttribute("text-anchor", "end");
    value.textContent = row.percentile.toFixed(0) + "%";
    g.appendChild(value);

    const tip = document.createElementNS(NS, "title");
    tip.textContent =
      row.tag +
      " · " +
      row.permissiveness.toFixed(3) +
      " (" +
      row.ci_low.toFixed(3) +
      "–" +
      row.ci_high.toFixed(3) +
      ")\npercentile " +
      row.percentile.toFixed(1) +
      "% · confidence " +
      row.confidence.toFixed(2);
    g.appendChild(tip);

    svg.appendChild(g);
  });

  return svg;
}

function renderTree(payload) {
  const card = $("tree-card");
  if (!payload.newick) {
    card.hidden = true;
    $("save-tree").hidden = true;
    return;
  }
  card.hidden = false;
  $("save-tree").hidden = false;
  $("newick").textContent = payload.newick;
}

/* ------------------------------------------------------------- downloading */

function download(name, text, type) {
  const blob = new Blob([text], { type });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

function delimited(rows, sep) {
  const keys = Object.keys(rows[0]);
  const quote = (value) => {
    const text = value === null || value === undefined ? "" : String(value);
    return sep === "," && /[",\n]/.test(text) ? '"' + text.replace(/"/g, '""') + '"' : text;
  };
  return [keys.join(sep), ...rows.map((r) => keys.map((k) => quote(r[k])).join(sep))].join("\n") + "\n";
}

async function save(kind) {
  const result = state.result;
  if (!result || !result.rows.length) return;
  if (kind === "csv") return download("plasmidperm.csv", delimited(result.rows, ","), "text/csv");
  if (kind === "tsv") return download("plasmidperm.tsv", delimited(result.rows, "\t"), "text/tab-separated-values");
  if (kind === "json")
    return download("plasmidperm.json", JSON.stringify(result.rows, null, 2), "application/json");
  if (kind === "tre") return download("plasmidperm.tre", result.newick + "\n", "text/plain");
  if (kind === "html") {
    try {
      const response = await fetch("/api/report", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ rows: result.rows, newick: result.newick }),
      });
      if (!response.ok) throw new Error((await response.json()).detail || response.statusText);
      download("plasmidperm_report.html", await response.text(), "text/html");
    } catch (err) {
      showError("The report could not be written", String(err));
    }
  }
}

wireInput();
boot();
