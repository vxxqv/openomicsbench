import {analyzeCase, parseTables, uploadLimits} from "./workbench-data.mjs";
import {addReceipt} from "./workbench-receipt.mjs";

const get = (id) => document.getElementById(id);
const form = get("workbench-form");
const methodList = get("method-list");
const pendingFiles = new Map();
let methodId = 0;
let revision = 0;
let current = null;

const sample = {
  features: [
    {feature_id: "f01", is_signal: 1, group: "North"},
    {feature_id: "f02", is_signal: 0, group: "North"},
    {feature_id: "f03", is_signal: 1, group: "North"},
    {feature_id: "f04", is_signal: 0, group: "North"},
    {feature_id: "f05", is_signal: 1, group: "South"},
    {feature_id: "f06", is_signal: 0, group: "South"},
    {feature_id: "f07", is_signal: 1, group: "South"},
    {feature_id: "f08", is_signal: 0, group: "South"},
  ],
  methods: [
    {name: "Baseline", scores: {f01: .95, f02: .73, f03: .73, f04: .35, f05: .66, f06: .29, f07: .50, f08: .18}},
    {name: "Candidate", scores: {f01: .89, f02: .45, f03: .64, f04: .21, f05: .75, f06: .49, f07: .54, f08: .04}},
  ],
};

function node(tag, text, className) {
  const element = document.createElement(tag);
  if (text !== undefined) element.textContent = text;
  if (className) element.className = className;
  return element;
}

function notice(message, error = false) {
  const status = get("workbench-status");
  status.textContent = message;
  status.toggleAttribute("data-error", error);
}

function hideReport() {
  current = null;
  get("report-content").replaceChildren();
  get("report-empty").hidden = false;
  get("report-results").hidden = true;
  get("download-json").disabled = true;
  get("download-csv").disabled = true;
}

function invalidate(message = "Inputs changed. Run the comparison to update the report.") {
  revision++;
  hideReport();
  notice(message);
}

function refreshMethods() {
  const fields = [...methodList.children];
  fields.forEach((field, index) => {
    const label = `Method ${index + 1}`;
    field.querySelector("legend").textContent = label;
    const remove = field.querySelector("[data-remove-method]");
    remove.disabled = fields.length === 1;
    remove.setAttribute("aria-label", `Remove ${label.toLowerCase()}`);
  });
  get("add-method").disabled = fields.length >= uploadLimits.methods;
}

function setFileReading() {
  get("run-comparison").disabled = pendingFiles.size > 0;
}

function watchFile(input, textarea) {
  input.addEventListener("change", async () => {
    const file = input.files[0];
    if (!file) return;
    invalidate("Reading local CSV…");
    const token = Symbol();
    pendingFiles.set(textarea, token);
    setFileReading();
    try {
      if (file.size > 4 * uploadLimits.characters) throw new Error("The CSV file is too large.");
      const content = new TextDecoder("utf-8", {fatal: true}).decode(await file.arrayBuffer());
      if (pendingFiles.get(textarea) !== token) return;
      if (content.length > uploadLimits.characters) throw new Error("The CSV exceeds the character limit.");
      textarea.value = content;
      notice("Local file loaded. Run the comparison to update the report.");
    } catch (error) {
      if (pendingFiles.get(textarea) !== token) return;
      textarea.value = "";
      notice(error instanceof TypeError ? "Open a valid UTF-8 CSV file." : error.message, true);
    } finally {
      if (pendingFiles.get(textarea) === token) {
        pendingFiles.delete(textarea);
        input.value = "";
        setFileReading();
      }
    }
  });
  textarea.addEventListener("input", () => {
    pendingFiles.delete(textarea);
    input.value = "";
    setFileReading();
  });
}

function addMethod(name, csv = "") {
  const field = get("method-template").content.firstElementChild.cloneNode(true);
  const nameInput = field.querySelector("[name=method-name]");
  const textarea = field.querySelector("[name=method-csv]");
  const file = field.querySelector("[name=method-file]");
  const tableLabels = field.querySelectorAll(".wb-table-input label");
  methodId++;
  nameInput.value = name;
  textarea.id = `method-csv-${methodId}`;
  textarea.value = csv;
  file.id = `method-file-${methodId}`;
  tableLabels[0].htmlFor = textarea.id;
  tableLabels[1].htmlFor = file.id;
  watchFile(file, textarea);
  field.querySelector("[data-remove-method]").addEventListener("click", () => {
    pendingFiles.delete(textarea);
    field.remove();
    setFileReading();
    refreshMethods();
    invalidate();
    get("add-method").focus();
  });
  methodList.append(field);
  refreshMethods();
  return nameInput;
}

function clearInputs() {
  pendingFiles.clear();
  form.reset();
  methodList.replaceChildren();
  setFileReading();
  get("groups-csv").closest("details").open = false;
}

function clearWorkbench() {
  clearInputs();
  addMethod("Baseline");
  addMethod("Candidate");
  invalidate("Add CSV inputs or load the synthetic example.");
}

function integer(value) {
  return value.toLocaleString("en");
}

function metric(value) {
  return value == null ? "—" : Number(value.toPrecision(4)).toString();
}

function table(title, headings, rows) {
  const scroll = node("div", undefined, "wb-table-scroll");
  scroll.tabIndex = 0;
  scroll.setAttribute("role", "region");
  scroll.setAttribute("aria-label", title);
  const element = node("table", undefined, "wb-results-table");
  const headingsRow = element.createTHead().insertRow();
  for (const heading of headings) {
    const column = node("th", heading);
    column.scope = "col";
    headingsRow.append(column);
  }
  const body = element.createTBody();
  for (const [label, ...values] of rows) {
    const row = body.insertRow();
    const heading = node("th", label);
    heading.scope = "row";
    row.append(heading, ...values.map((value) => node("td", value)));
  }
  scroll.append(element);
  return scroll;
}

function section(title, explanation) {
  const panel = node("section", undefined, "wb-result-section");
  panel.append(node("h3", title));
  if (explanation) panel.append(node("p", explanation));
  return panel;
}

function methodBars(methods) {
  const chart = node("div", undefined, "wb-ranking");
  for (const {name, average_precision: value} of methods) {
    const indicator = value === null ? node("span") : node("meter");
    if (value !== null) {
      indicator.min = 0;
      indicator.max = 1;
      indicator.value = value;
    }
    indicator.setAttribute("aria-hidden", "true");
    chart.append(node("span", name), indicator, node("strong", metric(value)));
  }
  return chart;
}

const callHeadings = ["AP", "AUROC", "Precision", "Recall", "F1", "TP", "FP", "TN", "FN"];

function callMetrics(item) {
  const point = item.at_threshold;
  return [item.average_precision, item.auroc, point.precision, point.recall, point.f1,
    point.tp, point.fp, point.tn, point.fn];
}

function detail(name, content) {
  const panel = node("details", undefined, "wb-result-detail");
  panel.append(node("summary", name), content);
  return panel;
}

function renderReport(report, hasGroups) {
  const {methods, threshold} = report;
  const calls = section("Ranking and threshold performance",
    "Bars show average precision (AP). A dash indicates an undefined metric.");
  calls.append(methodBars(methods), table("Overall metrics by method", ["Method", ...callHeadings],
    methods.map((method) => [method.name, ...callMetrics(method).map(metric)])));

  const shortcut = section(`Top ${methods[0].top_k.k} shortlist`,
    "If a tie crosses the cutoff, the mix of positives and negatives can change depending on which tied features are picked.");
  shortcut.append(table("Shortlist tie ranges", ["Method", "Tied features", "Slots in tie", "Min precision", "Expected", "Max"],
    methods.map(({name, top_k: top}) => [name, integer(top.boundary_tie_size), integer(top.boundary_slots),
      metric(top.min_precision), metric(top.expected_precision), metric(top.max_precision)])));

  const calibrations = section("Probability calibration",
    "Read these metrics only for methods whose scores represent probabilities. Scores outside [0, 1] have no calibration report.");
  calibrations.append(table("Calibration summary by method", ["Method", "Brier score", "Calibration error", "Log loss"],
    methods.map(({name, calibration: c}) => [name, metric(c?.brier_score), metric(c?.ece), metric(c?.log_loss)])));
  for (const {name, calibration} of methods) {
    if (!calibration) continue;
    const bins = calibration.bins.map((bin, index, all) => [
      `[${metric(bin.lower)}, ${metric(bin.upper)}${index === all.length - 1 ? "]" : ")"}`,
      integer(bin.count), metric(bin.mean_probability), metric(bin.observed_rate),
    ]);
    calibrations.append(detail(`${name} calibration bins`, table(`${name} calibration bins`,
      ["Probability interval", "Features", "Mean score", "Observed rate"], bins)));
  }

  const content = get("report-content");
  content.replaceChildren(calls, shortcut, calibrations);
  if (hasGroups) {
    const limit = 30;
    const truncated = methods[0].groups.length > limit;
    const groups = section("Group results",
      truncated ? `Showing the first ${limit} groups per method. Downloads contain every group.`
        : "Group metrics use the same threshold as the pooled comparison.");
    for (const method of methods) {
      const rows = method.groups.slice(0, limit).map((group) => [group.group,
        integer(group.feature_count), ...callMetrics(group).map(metric)]);
      groups.append(detail(method.name, table(`${method.name} metrics by group`,
        ["Group", "Features", ...callHeadings], rows)));
    }
    calls.after(groups);
  }
  const summary = `${integer(report.feature_count)} features · ${integer(report.positive_count)} positive · Threshold ${threshold}`;
  get("report-empty").hidden = true;
  get("report-results").hidden = false;
  get("download-json").disabled = false;
  get("download-csv").disabled = false;
  return summary;
}

function runComparison(prefix, {focusReport = false} = {}) {
  hideReport();
  try {
    if (pendingFiles.size) throw new Error("Wait for the local file to finish reading.");
    const topInput = get("top-k");
    if (topInput.validity.badInput) throw new Error("Shortlist size must be a whole number.");
    const threshold = get("threshold").valueAsNumber;
    const k = topInput.value === "" ? undefined : topInput.valueAsNumber;
    const bins = get("calibration-bins").valueAsNumber;
    const truth = get("truth-csv").value;
    const groups = get("groups-csv").value || null;
    const methods = [...methodList.children].map((field) => ({
      name: field.querySelector("[name=method-name]").value,
      csv: field.querySelector("[name=method-csv]").value,
    }));
    const data = parseTables({truth, groups, methods});
    const report = analyzeCase(data, {threshold, k, bins});
    const summary = renderReport(report, groups !== null);
    current = {report, features: data.features};
    notice(prefix ? `${prefix} · ${summary}` : summary);
    if (focusReport) get("report-heading").focus();
  } catch (error) {
    notice(error.message, true);
  }
}

function csvText(rows) {
  return `${rows.map((row) => row.map((value) => {
    if (value == null) return "";
    const text = String(value);
    return /[",\r\n]/u.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
  }).join(",")).join("\r\n")}\r\n`;
}

function exportLabel(text) {
  return /^\s*[=+\-@\t\r\n]/u.test(text) ? `'${text}` : text;
}

function csvReport(report) {
  const rows = [["scope", "method", "group", "feature_count", "positive_count", "negative_count", "threshold",
    "average_precision", "auroc", "precision", "recall", "f1", "tp", "fp", "tn", "fn"]];
  for (const method of report.methods) {
    const name = exportLabel(method.name);
    rows.push(["overall", name, "", report.feature_count, report.positive_count, report.negative_count,
      report.threshold, ...callMetrics(method)]);
    for (const group of method.groups) {
      rows.push(["group", name, exportLabel(group.group), group.feature_count, group.positive_count,
        group.negative_count, report.threshold, ...callMetrics(group)]);
    }
  }
  return csvText(rows);
}

function download(filename, type, data) {
  const url = URL.createObjectURL(new Blob([data], {type}));
  const link = node("a");
  link.href = url;
  link.download = filename;
  link.hidden = true;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function loadCase(data, {threshold = .5, k, prefix, focusReport = false} = {}) {
  clearInputs();
  const {features, methods} = data;
  get("truth-csv").value = csvText([["feature_id", "is_signal"], ...features.map((row) => [row.feature_id, row.is_signal])]);
  get("groups-csv").value = csvText([["feature_id", "group"], ...features.map((row) => [row.feature_id, row.group])]);
  get("groups-csv").closest("details").open = true;
  get("threshold").value = threshold;
  if (k !== undefined) get("top-k").value = k;
  for (const {name, scores} of methods) {
    addMethod(name, csvText([["feature_id", "score"], ...features.map(({feature_id}) => [feature_id, scores[feature_id]])]));
  }
  revision++;
  runComparison(prefix, {focusReport});
}

async function loadLinkedCase() {
  const query = new URLSearchParams(location.search);
  const id = query.get("case");
  if (!id) return;
  const waitingAt = revision;
  notice("Loading the linked benchmark case…");
  try {
    const response = await fetch(new URL("./benchmark-lab.json", import.meta.url));
    if (!response.ok) throw new Error("Benchmark cases are unavailable.");
    const payload = await response.json();
    if (waitingAt !== revision) return;
    const data = payload.cases?.find(({case: entry}) => entry.id === id)?.case;
    if (payload.schema_version !== 1 || !data) throw new Error("The linked benchmark case was not found.");
    const threshold = query.has("threshold") ? Number(query.get("threshold")) : .5;
    const k = query.has("k") ? Number(query.get("k")) : undefined;
    if (!Number.isFinite(threshold) || (query.has("threshold") && !query.get("threshold").trim())
        || (k !== undefined && (!Number.isInteger(k) || k < 1 || k > data.features.length))) {
      throw new Error("The linked threshold or shortlist size is invalid.");
    }
    loadCase(data, {threshold, k, prefix: data.title});
  } catch (error) {
    if (waitingAt === revision) notice(error.message, true);
  }
}

watchFile(get("truth-file"), get("truth-csv"));
watchFile(get("groups-file"), get("groups-csv"));
form.addEventListener("input", ({target}) => {
  if (target.type !== "file") invalidate();
});
form.addEventListener("submit", (event) => {
  event.preventDefault();
  revision++;
  runComparison(undefined, {focusReport: true});
});
get("add-method").addEventListener("click", () => {
  const field = addMethod("");
  invalidate();
  field.focus();
});
get("clear-workbench").addEventListener("click", () => {
  clearWorkbench();
  get("truth-csv").focus();
});
get("load-sample").addEventListener("click", () => loadCase(sample, {k: 2, prefix: "Synthetic example", focusReport: true}));
get("download-json").addEventListener("click", async () => {
  const snapshot = current;
  if (!snapshot) return;
  const button = get("download-json");
  button.disabled = true;
  try {
    const receipt = await addReceipt(snapshot.report, snapshot.features);
    if (snapshot === current) download("openomicsbench-comparison.json", "application/json", `${JSON.stringify(receipt, null, 2)}\n`);
  } catch {
    if (snapshot === current) notice("The JSON receipt could not be created. Open this page over HTTPS or localhost.", true);
  } finally {
    if (snapshot === current) button.disabled = false;
  }
});
get("download-csv").addEventListener("click", () => {
  if (current) download("openomicsbench-comparison.csv", "text/csv;charset=utf-8", csvReport(current.report));
});

clearWorkbench();
get("clear-workbench").disabled = false;
get("load-sample").disabled = false;
loadLinkedCase();
