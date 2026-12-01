const methodColors = ["#156348", "#955029"];
const formatCount = new Intl.NumberFormat("en");
const display = (value) => value === null ? "—" : value.toFixed(3);

export function operatingPoint(sweep, threshold) {
  let selected = sweep[0];
  for (const row of sweep.slice(1)) {
    if (row.threshold < threshold) break;
    selected = row;
  }
  return { ...selected, threshold };
}

export function groupAtThreshold(features, scores, threshold) {
  const groups = new Map();
  for (const {feature_id, group, is_signal} of features) {
    if (!groups.has(group)) groups.set(group, {group, signals: 0, total: 0, tp: 0, fp: 0});
    const counts = groups.get(group);
    counts.total += 1;
    counts.signals += is_signal;
    if (scores[feature_id] >= threshold) {
      if (is_signal) counts.tp += 1;
      else counts.fp += 1;
    }
  }
  return [...groups.values()].map(({group, signals, total, tp, fp}) => {
    const negatives = total - signals;
    const tn = negatives - fp;
    const fn = signals - tp;
    const ratio = (numerator, denominator) => denominator ? numerator / denominator : null;
    return {group, at_threshold: {
      threshold, tp, fp, tn, fn, precision: ratio(tp, tp + fp), recall: ratio(tp, signals),
      specificity: ratio(tn, negatives), f1: ratio(2 * tp, 2 * tp + fp + fn),
    }};
  });
}

export function shortlist(features, scores, k) {
  const ranked = features.map(({feature_id, is_signal}) => ({score: scores[feature_id], label: is_signal}));
  ranked.sort((a, b) => b.score - a.score);
  const boundary = ranked[k - 1].score;
  const above = ranked.filter(({score}) => score > boundary);
  const tied = ranked.filter(({score}) => score === boundary);
  const slots = k - above.length;
  const aboveSignals = above.reduce((sum, {label}) => sum + label, 0);
  const tiedSignals = tied.reduce((sum, {label}) => sum + label, 0);
  const minimum = aboveSignals + Math.max(0, slots - (tied.length - tiedSignals));
  const expected = aboveSignals + slots * tiedSignals / tied.length;
  const maximum = aboveSignals + Math.min(slots, tiedSignals);
  return {
    k, boundary_score: boundary, boundary_tie_size: tied.length, boundary_slots: slots,
    min_true_positives: minimum, expected_true_positives: expected, max_true_positives: maximum,
    min_precision: minimum / k, expected_precision: expected / k, max_precision: maximum / k,
  };
}

export function constrainedCutoff(sweep, minRecall, maxFalsePositives) {
  const feasible = sweep.filter((point) => (
    point.recall !== null && point.recall >= minRecall && point.fp <= maxFalsePositives
  ));
  feasible.sort((a, b) => (
    (b.f1 ?? -1) - (a.f1 ?? -1) || b.tp - a.tp || a.fp - b.fp
    || (b.threshold ?? 2) - (a.threshold ?? 2)
  ));
  return {selected: feasible[0] ?? null, count: feasible.length};
}

export function readSelection(entries, search) {
  const query = new URLSearchParams(search);
  const entry = entries.find(({case: data}) => data.id === query.get("case"))
    ?? entries.find(({case: data}) => data.id === "group-reversal") ?? entries[0];
  const names = entry.report.methods.map((method) => method.name);
  const a = names.includes(query.get("a")) ? query.get("a") : names[0];
  const b = names.includes(query.get("b")) && query.get("b") !== a
    ? query.get("b") : names.find((name) => name !== a);
  const provided = query.get("threshold");
  const value = provided?.trim() ? Number(provided) : NaN;
  const threshold = Number.isFinite(value) && value >= 0 && value <= 1 ? Math.round(value * 1000) / 1000 : 0.5;
  const requestedK = Number(query.get("k"));
  const k = Number.isInteger(requestedK) && requestedK >= 1 && requestedK <= entry.report.feature_count
    ? requestedK : Math.min(5, entry.report.feature_count);
  return {entry, a, b, threshold, k};
}

function node(tag, text, className) {
  const made = document.createElement(tag);
  if (text !== undefined) made.textContent = text;
  if (className) made.className = className;
  return made;
}

function selectionURL(state, href) {
  const url = new URL(href);
  url.searchParams.set("case", state.entry.case.id);
  url.searchParams.set("a", state.a);
  url.searchParams.set("b", state.b);
  url.searchParams.set("threshold", String(state.threshold));
  url.searchParams.set("k", String(state.k));
  url.hash = "";
  return url.href;
}

function downloadJson(value, filename) {
  const blob = new Blob([JSON.stringify(value, null, 2) + "\n"], {type: "application/json"});
  const url = URL.createObjectURL(blob);
  const link = node("a");
  link.href = url;
  link.download = filename;
  document.body.append(link);
  link.click();
  link.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function methodCard(method, point, index) {
  const card = node("section", undefined, "method-card");
  card.style.setProperty("--method-color", methodColors[index]);
  card.append(node("h3", method.name));
  const statistics = node("dl");
  const metrics = [
    ["Precision", point.precision], ["Recall", point.recall], ["F1", point.f1],
    ["Average precision", method.average_precision], ["AUROC", method.auroc],
  ];
  for (const [label, value] of metrics) {
    const stat = node("div");
    stat.append(node("dt", label), node("dd", display(value)));
    statistics.append(stat);
  }
  card.append(statistics);
  card.append(node("p", `${point.tp} true positives · ${point.fp} false positives`, "counts"));
  return card;
}

function drawChart(canvas, methods, points, prevalence) {
  const {width, height} = canvas.getBoundingClientRect();
  if (!width || !height) return;
  const ratio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  const ctx = canvas.getContext("2d");
  if (!ctx) return;
  const box = {left: 48, right: width - 22, top: 12, bottom: height - 40};
  const x = (value) => box.left + value * (box.right - box.left);
  const y = (value) => box.bottom - value * (box.bottom - box.top);
  ctx.scale(ratio, ratio);
  ctx.lineWidth = 1;
  ctx.font = "11px system-ui, sans-serif";
  ctx.fillStyle = "#48584e";
  ctx.strokeStyle = "#d8e0d6";
  for (let tick = 0; tick <= 4; tick += 1) {
    const value = tick / 4;
    ctx.beginPath();
    ctx.moveTo(box.left, y(value));
    ctx.lineTo(box.right, y(value));
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText(`${value * 100}%`, box.left - 5, y(value) + 4);
    ctx.textAlign = "center";
    ctx.fillText(`${value * 100}%`, x(value), box.bottom + 15);
  }
  ctx.font = "12px system-ui, sans-serif";
  ctx.textAlign = "center";
  ctx.fillText("Recall", (box.left + box.right) / 2, height - 5);
  ctx.save();
  ctx.translate(11, (box.top + box.bottom) / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText("Precision", 0, 0);
  ctx.restore();
  ctx.strokeStyle = "#64756a";
  ctx.setLineDash([2, 4]);
  ctx.beginPath();
  ctx.moveTo(box.left, y(prevalence));
  ctx.lineTo(box.right, y(prevalence));
  ctx.stroke();

  for (const [index, method] of methods.entries()) {
    const coordinates = method.sweep.filter((row) => row.precision !== null && row.recall !== null);
    if (coordinates.length === 0) continue;
    ctx.strokeStyle = methodColors[index];
    ctx.lineWidth = 2.5;
    ctx.setLineDash(index === 0 ? [] : [6, 4]);
    ctx.beginPath();
    ctx.moveTo(box.left, y(coordinates[0].precision));
    let previousRecall = 0;
    for (const row of coordinates) {
      ctx.lineTo(x(previousRecall), y(row.precision));
      ctx.lineTo(x(row.recall), y(row.precision));
      previousRecall = row.recall;
    }
    ctx.stroke();
  }
  ctx.setLineDash([]);
  for (const [index, point] of points.entries()) {
    if (point.precision === null || point.recall === null) continue;
    ctx.fillStyle = "#fffdf7";
    ctx.strokeStyle = methodColors[index];
    ctx.lineWidth = 2;
    ctx.beginPath();
    if (index === 0) ctx.arc(x(point.recall), y(point.precision), 5, 0, 2 * Math.PI);
    else ctx.rect(x(point.recall) - 3.5, y(point.precision) - 3.5, 7, 7);
    ctx.fill();
    ctx.stroke();
  }
}

async function startLab() {
  const find = (id) => document.getElementById(id);
  const status = find("lab-status");
  try {
    const response = await fetch(new URL("./benchmark-lab.json", import.meta.url));
    if (!response.ok) throw new Error("Benchmark cases are unavailable.");
    const payload = await response.json();
    if (payload.schema_version !== 1 || !payload.cases.length) throw new Error("No benchmark cases found.");
    const entries = payload.cases;
    const first = find("method-a");
    const second = find("method-b");
    const range = find("threshold-range");
    const number = find("threshold-number");
    const shortSize = find("shortlist-size");
    const search = find("case-search");
    const recallFloor = find("planner-recall");
    const falsePositiveLimit = find("planner-fp");
    const canvas = find("precision-recall");
    const fallback = find("share-fallback");
    const copyStatus = find("copy-status");
    let state = readSelection(entries, window.location.search);
    let plottedMethods = [];
    let selectedPoints = [];
    let activeResults = [];
    const list = find("case-list");

    function renderPlanner() {
      if (!recallFloor.checkValidity() || !falsePositiveLimit.checkValidity()
          || !Number.isFinite(recallFloor.valueAsNumber) || !Number.isFinite(falsePositiveLimit.valueAsNumber)) {
        find("planner-results").replaceChildren(node("li", "Enter a recall between 0 and 1 and a whole-number false-positive limit."));
        return;
      }
      const items = plottedMethods.map((method) => {
        const {selected, count} = constrainedCutoff(method.sweep, recallFloor.valueAsNumber, falsePositiveLimit.valueAsNumber);
        const item = node("li");
        item.append(node("strong", method.name + " · "));
        if (!selected) item.append(document.createTextNode("No cutoff meets both constraints."));
        else if (selected.threshold === null) item.append(document.createTextNode("Making no calls is the best feasible result."));
        else {
          item.append(document.createTextNode(`Cutoff ${selected.threshold} · F1 ${display(selected.f1)} · ${count} feasible points `));
          const action = node("button", "Use cutoff", "button");
          action.type = "button";
          action.setAttribute("aria-label", `Use cutoff for ${method.name}`);
          action.addEventListener("click", () => {
            state.threshold = selected.threshold;
            range.value = number.value = state.threshold;
            renderReadouts();
            number.focus();
          });
          item.append(action);
        }
        return item;
      });
      find("planner-results").replaceChildren(...items);
    }

    function renderReadouts() {
      const {case: data, report} = state.entry;
      const names = [state.a, state.b];
      plottedMethods = names.map((name) => report.methods.find((method) => method.name === name));
      selectedPoints = plottedMethods.map((method) => operatingPoint(method.sweep, state.threshold));
      find("method-summary").replaceChildren(...plottedMethods.map(
        (method, index) => methodCard(method, selectedPoints[index], index),
      ));
      find("chart-legend").replaceChildren(...plottedMethods.map((method, index) => {
        const span = node("span", method.name);
        span.style.setProperty("--method-color", methodColors[index]);
        return span;
      }));
      activeResults = plottedMethods.map((method, index) => {
        const {scores} = data.methods.find((item) => item.name === method.name);
        const groupPoints = new Map(groupAtThreshold(data.features, scores, state.threshold)
          .map(({group, at_threshold}) => [group, at_threshold]));
        const groups = method.groups.map((group) => ({...group, at_threshold: groupPoints.get(group.group)}));
        return {...method, at_threshold: selectedPoints[index], groups, top_k: shortlist(data.features, scores, state.k)};
      });
      const rows = activeResults[0].groups.flatMap((_, groupIndex) => activeResults.map((method) => {
        const result = method.groups[groupIndex];
        const row = node("tr");
        const heading = node("th", result.group);
        heading.scope = "row";
        row.append(heading);
        for (const value of [
          `${result.positive_count} / ${result.feature_count}`, method.name,
          result.at_threshold.tp, result.at_threshold.fp,
          display(result.at_threshold.precision), display(result.at_threshold.recall), display(result.average_precision),
        ]) row.append(node("td", value));
        return row;
      }));
      find("group-results").replaceChildren(...rows);
      find("shortlist-results").replaceChildren(...activeResults.map((method) => {
        const result = method.top_k;
        const row = node("tr");
        const heading = node("th", method.name);
        heading.scope = "row";
        row.append(heading);
        for (const value of [
          display(result.boundary_score), result.boundary_tie_size, display(result.expected_precision),
          `${display(result.min_precision)}–${display(result.max_precision)}`,
        ]) row.append(node("td", value));
        return row;
      }));
      find("calibration-results").replaceChildren(...names.map((name, index) => {
        const method = state.entry.calibration.methods.find((item) => item.name === name);
        const card = node("section", undefined, "method-card");
        card.style.setProperty("--method-color", methodColors[index]);
        card.append(node("h3", method.name));
        const summary = node("dl");
        for (const [label, value] of [
          ["Brier score", method.brier_score], ["Calibration error", method.ece], ["Mean score", method.mean_probability],
        ]) {
          const row = node("div");
          row.append(node("dt", label), node("dd", display(value)));
          summary.append(row);
        }
        card.append(summary);
        return card;
      }));
      const {holdout} = state.entry;
      const {tune, test} = holdout.split;
      find("holdout-summary").textContent = `Pick a cutoff on ${tune.feature_count} tuning rows. Apply that exact cutoff to ${test.feature_count} test rows. Targets are 0.65 precision and 0.25 recall.`;
      find("holdout-results").replaceChildren(...names.map((name) => {
        const method = holdout.methods.find((entry) => entry.name === name);
        const row = node("tr");
        const header = node("th", name);
        header.scope = "row";
        row.append(header);
        const cutoff = method.status === "unattainable" ? "No feasible cutoff"
          : method.status === "no_calls" ? "No calls" : String(method.threshold);
        const meets = method.test.meets_tune_constraints;
        for (const value of [
          cutoff, display(method.tune.at_threshold?.f1 ?? null), display(method.test.at_threshold?.f1 ?? null),
          meets === null ? "—" : meets ? "Yes" : "No",
        ]) row.append(node("td", value));
        return row;
      }));
      renderPlanner();
      const parameters = new URLSearchParams({case: data.id, threshold: state.threshold, k: state.k});
      find("open-workbench").href = `workbench.html?${parameters}`;
      drawChart(canvas, plottedMethods, selectedPoints, report.positive_count / report.feature_count);
      copyStatus.textContent = "";
      fallback.hidden = true;
    }

    function renderCase() {
      const {case: data, report} = state.entry;
      for (const button of list.children) button.setAttribute("aria-pressed", String(button.dataset.case === data.id));
      find("case-id").textContent = data.id;
      find("case-title").textContent = data.title;
      find("case-description").textContent = data.description;
      find("case-challenge").textContent = data.challenge;
      find("case-facts").textContent = `${formatCount.format(report.feature_count)} features · ${formatCount.format(report.positive_count)} signals · ${report.methods.length} methods`;
      find("case-design").textContent = data.provenance.design;
      find("case-scope").textContent = data.provenance.scope;
      const {audit} = state.entry;
      find("audit-summary").textContent = `${audit.group_count} groups · ${audit.method_count} methods · Input fingerprint ${audit.fingerprint_sha256.slice(0, 12)}`;
      find("audit-flags").replaceChildren(...(audit.flags.length
        ? audit.flags.map((flag) => {
          const subject = flag.method ?? flag.methods?.join(" and ") ?? flag.group;
          const label = subject ? `${subject}. ` : "";
          return node("li", label + flag.message);
        })
        : [node("li", "The audit found no flagged conditions in this case.")]));
      for (const select of [first, second]) {
        select.replaceChildren(...report.methods.map(({name}) => node("option", name)));
      }
      first.value = state.a;
      second.value = state.b;
      range.value = number.value = state.threshold;
      shortSize.max = report.feature_count;
      shortSize.value = state.k;
      recallFloor.value = "0.50";
      falsePositiveLimit.max = report.negative_count;
      falsePositiveLimit.value = Math.min(3, report.negative_count);
      find("case-panel").hidden = false;
      renderReadouts();
    }

    const orderedEntries = [state.entry, ...entries.filter((entry) => entry !== state.entry)];
    for (const entry of orderedEntries) {
      const button = node("button", undefined, "case-button");
      button.type = "button";
      button.dataset.case = entry.case.id;
      button.dataset.search = [entry.case.id, entry.case.title, entry.case.description, entry.case.challenge].join(" ").toLowerCase();
      button.append(node("strong", entry.case.title), node("span", `${entry.report.feature_count} scored features`));
      button.addEventListener("click", () => {
        state = readSelection(entries, new URLSearchParams({case: entry.case.id}));
        renderCase();
      });
      list.append(button);
    }
    search.disabled = false;
    search.addEventListener("input", () => {
      const tokens = search.value.trim().toLowerCase().split(/\s+/);
      let found = 0;
      for (const button of list.children) {
        button.hidden = !tokens.every((token) => button.dataset.search.includes(token));
        if (!button.hidden) found += 1;
      }
      find("search-status").textContent = `${found} of ${entries.length} cases match`;
      status.textContent = search.value.trim() ? `${found} of ${entries.length} cases match` : `${entries.length} synthetic datasets`;
    });
    function onMethodChange(slot, newName) {
      const other = slot === "a" ? "b" : "a";
      if (newName === state[other]) state[other] = state[slot];
      state[slot] = newName;
      first.value = state.a;
      second.value = state.b;
      renderReadouts();
    }
    first.addEventListener("change", () => onMethodChange("a", first.value));
    second.addEventListener("change", () => onMethodChange("b", second.value));
    range.addEventListener("input", () => {
      state.threshold = range.valueAsNumber;
      number.value = state.threshold;
      renderReadouts();
    });
    number.addEventListener("change", () => {
      if (number.checkValidity() && Number.isFinite(number.valueAsNumber)) state.threshold = number.valueAsNumber;
      range.value = number.value = state.threshold;
      renderReadouts();
    });
    shortSize.addEventListener("change", () => {
      if (shortSize.checkValidity() && Number.isInteger(shortSize.valueAsNumber)) state.k = shortSize.valueAsNumber;
      shortSize.value = state.k;
      renderReadouts();
    });
    recallFloor.addEventListener("input", renderPlanner);
    falsePositiveLimit.addEventListener("input", renderPlanner);
    find("download-calibration").addEventListener("click", () => {
      downloadJson(state.entry.calibration, `openomicsbench-${state.entry.case.id}-calibration.json`);
    });
    find("download-audit").addEventListener("click", () => {
      downloadJson(state.entry.audit, `openomicsbench-${state.entry.case.id}-audit.json`);
    });
    find("download-holdout").addEventListener("click", () => {
      downloadJson(state.entry.holdout, `openomicsbench-${state.entry.case.id}-holdout.json`);
    });
    find("download-case").addEventListener("click", () => {
      downloadJson(state.entry.case, `openomicsbench-${state.entry.case.id}.json`);
    });
    find("download-report").addEventListener("click", () => {
      const {case: data, report} = state.entry;
      downloadJson({...report, threshold: state.threshold, methods: activeResults}, `openomicsbench-${data.id}-comparison.json`);
    });
    find("copy-link").addEventListener("click", async () => {
      const link = selectionURL(state, window.location.href);
      try {
        await navigator.clipboard.writeText(link);
        copyStatus.textContent = "Case link copied.";
      } catch {
        fallback.hidden = false;
        const field = fallback.querySelector("input");
        field.value = link;
        field.focus();
        field.select();
      }
    });
    status.textContent = `${entries.length} synthetic datasets`;
    renderCase();
    const observer = new ResizeObserver(() => {
      const {positive_count, feature_count} = state.entry.report;
      drawChart(canvas, plottedMethods, selectedPoints, positive_count / feature_count);
    });
    observer.observe(canvas);
  } catch (error) {
    status.textContent = "Could not load the cases. Reload this page or use the offline commands below.";
    console.error(error);
  }
}

if (typeof document !== "undefined" && document.getElementById("lab-status")) startLab();
