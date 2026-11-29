const number = new Intl.NumberFormat("en", { maximumFractionDigits: 3 });
const percentage = new Intl.NumberFormat("en", { style: "percent", maximumFractionDigits: 1 });

export function selectExample(cases, search) {
  const params = new URLSearchParams(search);
  const example = cases.find((item) => item.id === params.get("example")) ?? cases[0];
  const ranks = Object.keys(example.ranks);
  const requestedRank = params.get("rank");
  const defaultRank = ranks.includes("species") ? "species" : ranks[0];
  const rank = ranks.includes(requestedRank) ? requestedRank : defaultRank;
  return { example, rank };
}

function format(value, formatter) {
  return value === null ? "Unavailable" : formatter.format(value);
}

function fractionCell(value, isPrediction) {
  const cell = document.createElement("td");
  cell.textContent = percentage.format(value);
  const bar = document.createElement("span");
  bar.className = isPrediction ? "abundance-bar prediction" : "abundance-bar";
  bar.setAttribute("aria-hidden", "true");
  const fill = document.createElement("span");
  fill.style.width = String(value * 100) + "%";
  bar.append(fill);
  cell.append(bar);
  return cell;
}

function differenceRow(difference) {
  const row = document.createElement("tr");
  const label = document.createElement("th");
  label.scope = "row";
  label.textContent = difference.taxon_id;
  const change = document.createElement("td");
  const sign = difference.difference > 0 ? "+" : "";
  change.textContent = sign + number.format(100 * difference.difference) + " pp";
  row.append(label, fractionCell(difference.reference_fraction, false),
    fractionCell(difference.prediction_fraction, true), change);
  return row;
}

function render(example, rank) {
  const item = example.ranks[rank];
  const { presence, composition, unclassified_fraction: unclassified } = item;
  document.getElementById("case-description").textContent = example.description;
  document.getElementById("presence-f1").textContent = format(presence.f1, number);
  document.getElementById("presence-breakdown").textContent =
    "Precision " + format(presence.precision, number) + " · Recall " + format(presence.recall, number);
  document.getElementById("bray-curtis").textContent = format(composition?.bray_curtis ?? null, number);
  document.getElementById("unclassified-prediction").textContent = format(unclassified.prediction, percentage);
  document.getElementById("unclassified-reference").textContent = "Reference " + format(unclassified.reference, percentage);
  const differences = composition?.largest_differences ?? [];
  const hasDifferences = differences.length > 0;
  const status = document.getElementById("composition-status");
  status.textContent = composition ? "" : "Composition needs positive classified weight in both tables.";
  if (composition && !hasDifferences) status.textContent = "All classified proportions agree.";
  document.getElementById("composition").hidden = !hasDifferences;
  document.getElementById("composition-note").hidden = !hasDifferences;
  document.getElementById("composition-rows").replaceChildren(...differences.map(differenceRow));
  document.getElementById("report-download").href = example.report;
  document.getElementById("reference-download").href = example.reference;
  document.getElementById("prediction-download").href = example.prediction;
}

async function attachDemo() {
  const loadStatus = document.getElementById("load-status");
  let cases;
  try {
    loadStatus.textContent = "Loading examples…";
    const response = await fetch("abundance-data.json");
    if (!response.ok) throw new Error("Example reports are unavailable.");
    cases = await response.json();
  } catch {
    loadStatus.textContent = "Could not load the examples. Refresh the page or use the local guide below.";
    return;
  }

  const examples = document.getElementById("example-select");
  const ranks = document.getElementById("rank-select");
  const copyStatus = document.getElementById("copy-status");
  const initial = selectExample(cases, location.search);
  examples.replaceChildren(...cases.map((item) => new Option(item.title, item.id)));
  examples.value = initial.example.id;

  function update() {
    const example = cases.find((item) => item.id === examples.value);
    render(example, ranks.value);
    const url = new URL(location.href);
    url.searchParams.set("example", example.id);
    url.searchParams.set("rank", ranks.value);
    history.replaceState(null, "", url);
    copyStatus.textContent = "";
  }

  function setRanks(preferred) {
    const example = cases.find((item) => item.id === examples.value);
    const available = Object.keys(example.ranks);
    ranks.replaceChildren(...available.map((rank) => new Option(rank, rank)));
    ranks.value = available.includes(preferred) ? preferred : available[0];
    update();
  }

  examples.addEventListener("change", () => setRanks(ranks.value));
  ranks.addEventListener("change", update);
  document.getElementById("copy-example").addEventListener("click", async () => {
    const share = new URL(location.pathname, location.origin);
    share.searchParams.set("example", examples.value);
    share.searchParams.set("rank", ranks.value);
    try {
      await navigator.clipboard.writeText(share.href);
      copyStatus.textContent = "Example link copied.";
    } catch {
      copyStatus.textContent = "Copy the example link from the address bar.";
    }
  });

  setRanks(initial.rank);
  document.getElementById("abundance-demo").hidden = false;
  loadStatus.textContent = "";
}

if (typeof document !== "undefined") attachDemo();
