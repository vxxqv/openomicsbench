// Keep uploads and the resulting report in the browser.
export const uploadLimits = Object.freeze({features: 25_000, methods: 12, characters: 2_000_000});

const decimal = /^[+-]?(?:[0-9](?:_?[0-9])*(?:\.(?:[0-9](?:_?[0-9])*)?)?|\.[0-9](?:_?[0-9])*)(?:[eE][+-]?[0-9](?:_?[0-9])*)?$/;

function shortText(value) {
  return JSON.stringify(value.length > 60 ? `${value.slice(0, 57)}…` : value);
}

function requireText(value, context) {
  if (typeof value !== "string" || !value.trim()) throw new Error(`${context} must be nonempty text`);
  return value;
}

function* csvRows(csv, source) {
  if (typeof csv !== "string") throw new Error(`${source} must be CSV text`);
  if (csv.length > uploadLimits.characters) {
    throw new Error(`${source} exceeds ${uploadLimits.characters.toLocaleString("en")} characters`);
  }
  let cursor = csv.charCodeAt(0) === 0xfeff ? 1 : 0;
  let line = 1;
  while (cursor < csv.length) {
    const startLine = line;
    const fields = [];
    let separator;
    do {
      let value = "";
      const start = cursor;
      if (csv[cursor] === '"') {
        cursor++;
        let fragmentStart = cursor;
        while (true) {
          const character = csv[cursor];
          if (character === undefined) throw new Error(`${source} line ${startLine}: unclosed quoted field`);
          if (character === '"') {
            value += csv.slice(fragmentStart, cursor++);
            if (csv[cursor] !== '"') break;
            value += '"';
            fragmentStart = ++cursor;
          } else {
            if (character === "\n" || (character === "\r" && csv[cursor + 1] !== "\n")) line++;
            cursor++;
          }
        }
      } else {
        while (cursor < csv.length && ![",", "\r", "\n"].includes(csv[cursor])) {
          if (csv[cursor] === '"') throw new Error(`${source} line ${startLine}: quote in an unquoted field`);
          cursor++;
        }
        value = csv.slice(start, cursor);
      }
      fields.push(value);
      separator = csv[cursor++];
      if (separator !== undefined && ![",", "\r", "\n"].includes(separator)) {
        throw new Error(`${source} line ${startLine}: unexpected text after a quoted field`);
      }
      if (separator === "," && fields.length === 2) {
        throw new Error(`${source} line ${startLine}: expected exactly two fields`);
      }
    } while (separator === ",");
    if (separator === "\r" && csv[cursor] === "\n") cursor++;
    if (separator) line++;
    yield {fields, line: startLine};
  }
}

function readColumn(csv, valueColumn, source) {
  const rows = csvRows(csv, source);
  const header = rows.next().value?.fields ?? [];
  const idIndex = header.indexOf("feature_id");
  const valueIndex = header.indexOf(valueColumn);
  if (header.length !== 2 || idIndex === -1 || valueIndex === -1) {
    throw new Error(`${source}: expected exactly the columns feature_id,${valueColumn}`);
  }
  const values = new Map();
  for (const {fields, line} of rows) {
    const context = `${source} line ${line}`;
    if (fields.length !== 2) throw new Error(`${context}: expected exactly two fields`);
    if (values.size === uploadLimits.features) {
      throw new Error(`${source} exceeds ${uploadLimits.features.toLocaleString("en")} feature rows`);
    }
    const id = requireText(fields[idIndex], `${context}: feature_id`);
    if (values.has(id)) throw new Error(`${context}: duplicate feature ID ${shortText(id)}`);
    let value = fields[valueIndex];
    if (valueColumn === "is_signal") {
      if (value !== "0" && value !== "1") throw new Error(`${context}: is_signal must be 0 or 1`);
      value = Number(value);
    } else if (valueColumn === "score") {
      const input = value.trim();
      value = decimal.test(input) ? Number(input.replaceAll("_", "")) : NaN;
      if (!Number.isFinite(value)) throw new Error(`${context}: score must be a finite number`);
    } else {
      requireText(value, `${context}: group`);
    }
    values.set(id, value);
  }
  if (!values.size) throw new Error(`${source}: no feature rows`);
  return values;
}

function requireExactIDs(values, truth, context) {
  const missing = [...truth.keys()].filter((id) => !values.has(id));
  const unexpected = [...values.keys()].filter((id) => !truth.has(id));
  if (!missing.length && !unexpected.length) return;
  const preview = (ids) => ids.slice(0, 3).map(shortText).join(", ");
  const problems = [];
  if (missing.length) problems.push(`missing feature IDs (${missing.length}): ${preview(missing)}`);
  if (unexpected.length) problems.push(`unexpected feature IDs (${unexpected.length}): ${preview(unexpected)}`);
  throw new Error(`${context}: ${problems.join("; ")}`);
}

function validateMethodNames(methods) {
  if (!Array.isArray(methods) || !methods.length || methods.length > uploadLimits.methods) {
    throw new Error(`Provide between 1 and ${uploadLimits.methods} named methods`);
  }
  const names = new Set();
  for (const method of methods) {
    const name = requireText(method?.name, "Method name");
    if (names.has(name)) throw new Error(`Duplicate method name ${shortText(name)}`);
    names.add(name);
  }
}

export function parseTables({truth, groups = null, methods} = {}) {
  validateMethodNames(methods);
  const labels = readColumn(truth, "is_signal", "Truth CSV");
  const grouped = groups === null ? null : readColumn(groups, "group", "Groups CSV");
  if (grouped) requireExactIDs(grouped, labels, "Groups CSV");
  return {
    schema_version: 1,
    id: "local",
    title: "Local ranking benchmark",
    description: "Compare method scores against binary truth labels aligned by feature ID.",
    challenge: "Find which rankings meet your operating requirements on the same features.",
    provenance: {kind: "user-provided-csv", has_groups: grouped !== null},
    features: Array.from(labels, ([feature_id, is_signal]) => ({
      feature_id, is_signal, group: grouped?.get(feature_id) ?? "All features",
    })),
    methods: methods.map(({name, csv}) => {
      const source = `Method ${shortText(name)} CSV`;
      const values = readColumn(csv, "score", source);
      requireExactIDs(values, labels, source);
      return {name, scores: Object.fromEntries(values)};
    }),
  };
}

function sum(values) {
  let total = 0;
  let correction = 0;
  for (const value of values) {
    const adjusted = value - correction;
    const next = total + adjusted;
    correction = (next - total) - adjusted;
    total = next;
  }
  return total;
}

const ratio = (numerator, denominator) => denominator ? numerator / denominator : null;

function confusion(threshold, tp, fp, positives, negatives) {
  const tn = negatives - fp;
  const fn = positives - tp;
  return {
    threshold, tp, fp, tn, fn,
    precision: ratio(tp, tp + fp), recall: ratio(tp, positives),
    specificity: ratio(tn, negatives), f1: ratio(2 * tp, 2 * tp + fp + fn),
  };
}

function shortlistBoundary(k, score, slots, fixedPositives, tiedPositives, tiedNegatives) {
  const size = tiedPositives + tiedNegatives;
  const minimum = fixedPositives + Math.max(0, slots - tiedNegatives);
  const expected = fixedPositives + slots * tiedPositives / size;
  const maximum = fixedPositives + Math.min(slots, tiedPositives);
  return {
    k, boundary_score: score, boundary_tie_size: size, boundary_slots: slots,
    min_true_positives: minimum, expected_true_positives: expected, max_true_positives: maximum,
    min_precision: minimum / k, expected_precision: expected / k, max_precision: maximum / k,
  };
}

function rank(rows, positives, threshold, k = null) {
  const negatives = rows.length - positives;
  // Only the pooled report needs the full sweep and shortlist details.
  const sweep = k === null ? null : [confusion(null, 0, 0, positives, negatives)];
  let topK;
  let tp = 0;
  let fp = 0;
  let fixedTP = 0;
  let fixedFP = 0;
  let twiceConcordant = 0;
  const precisionTerms = [];
  const ranked = [...rows].sort((a, b) => b.score - a.score);
  let index = 0;
  while (index < ranked.length) {
    const first = index;
    const score = ranked[index].score;
    let tiedPositives = 0;
    while (index < ranked.length && ranked[index].score === score) tiedPositives += ranked[index++].label;
    const tiedNegatives = index - first - tiedPositives;
    if (k !== null && first < k && k <= index) {
      topK = shortlistBoundary(k, score, k - first, tp, tiedPositives, tiedNegatives);
    }
    tp += tiedPositives;
    fp += tiedNegatives;
    if (tiedPositives) precisionTerms.push(tiedPositives * tp / index);
    twiceConcordant += tiedPositives * (2 * (negatives - fp) + tiedNegatives);
    if (score >= threshold) {
      fixedTP = tp;
      fixedFP = fp;
    }
    if (sweep) sweep.push(confusion(score, tp, fp, positives, negatives));
  }
  const metrics = {
    average_precision: ratio(sum(precisionTerms), positives),
    auroc: ratio(twiceConcordant, 2 * positives * negatives),
    at_threshold: confusion(threshold, fixedTP, fixedFP, positives, negatives),
  };
  return sweep ? {...metrics, sweep, top_k: topK} : metrics;
}

function compareGroups(first, second) {
  // Compare Unicode code points, matching the Python report's group order.
  let position = 0;
  while (position < first.length && position < second.length) {
    const left = first.codePointAt(position);
    const right = second.codePointAt(position);
    if (left !== right) return left - right;
    position += left > 0xffff ? 2 : 1;
  }
  return first.length - second.length;
}

function binIndex(score, edges) {
  let lower = 0;
  let upper = edges.length - 2;
  while (lower < upper) {
    const middle = Math.ceil((lower + upper) / 2);
    if (score < edges[middle]) upper = middle - 1;
    else lower = middle;
  }
  return lower;
}

function calibration(rows, positives, binCount) {
  if (rows.some(({score}) => score < 0 || score > 1)) return null;
  const edges = Array.from({length: binCount + 1}, (_, index) => index / binCount);
  const buckets = Array.from({length: binCount}, () => []);
  const losses = [];
  let impossible = 0;
  for (const row of rows) {
    const {label, score} = row;
    buckets[binIndex(score, edges)].push(row);
    if (label === 1 && score > 0) losses.push(-Math.log(score));
    else if (label === 0 && score < 1) losses.push(-Math.log1p(-score));
    else impossible++;
  }
  const bins = buckets.map((bucket, index) => {
    const count = bucket.length;
    const events = bucket.reduce((total, {label}) => total + label, 0);
    return {
      lower: edges[index], upper: edges[index + 1], count, event_count: events,
      observed_rate: ratio(events, count), mean_probability: ratio(sum(bucket.map(({score}) => score)), count),
    };
  });
  const count = rows.length;
  const prevalence = positives / count;
  const brier = sum(rows.map(({label, score}) => (label - score) ** 2)) / count;
  const brierReference = prevalence * (1 - prevalence);
  const ece = sum(bins.filter(({count}) => count > 0).map(({count, observed_rate, mean_probability}) => (
    count * Math.abs(observed_rate - mean_probability)
  ))) / count;
  return {
    feature_count: count, event_count: positives, observed_rate: prevalence,
    mean_probability: sum(rows.map(({score}) => score)) / count,
    brier_score: brier, brier_reference: brierReference,
    brier_skill: brierReference ? 1 - brier / brierReference : null,
    ece, log_loss: impossible ? null : sum(losses) / count, impossible_outcomes: impossible, bins,
  };
}

export function analyzeCase(data, {threshold = 0.5, k, bins = 10} = {}) {
  if (data?.schema_version !== 1) throw new Error("Case requires schema_version 1");
  const {features, methods} = data;
  if (!Array.isArray(features) || !features.length || features.length > uploadLimits.features) {
    throw new Error(`Provide between 1 and ${uploadLimits.features.toLocaleString("en")} features`);
  }
  if (!Number.isFinite(threshold)) throw new Error("Threshold must be a finite number");
  const featureCount = features.length;
  if (k === undefined) k = Math.min(5, featureCount);
  if (!Number.isInteger(k) || k < 1 || k > featureCount) {
    throw new Error(`Shortlist size must be an integer from 1 to ${featureCount}`);
  }
  if (!Number.isInteger(bins) || bins < 1 || bins > 100) throw new Error("Bins must be an integer from 1 to 100");
  validateMethodNames(methods);

  const labels = new Map();
  const groups = new Map();
  let positives = 0;
  for (const feature of features) {
    const id = requireText(feature?.feature_id, "Feature ID");
    const group = requireText(feature.group, `Group for ${shortText(id)}`);
    const label = feature.is_signal;
    if (label !== 0 && label !== 1) throw new Error(`Feature ${shortText(id)}: is_signal must be 0 or 1`);
    if (labels.has(id)) throw new Error(`Duplicate feature ID ${shortText(id)}`);
    labels.set(id, label);
    if (!groups.has(group)) groups.set(group, {ids: [], positives: 0});
    groups.get(group).ids.push(id);
    groups.get(group).positives += label;
    positives += label;
  }
  const groupNames = [...groups.keys()].sort(compareGroups);
  return {
    feature_count: featureCount, positive_count: positives, negative_count: featureCount - positives, threshold,
    methods: methods.map(({name, scores}) => {
      const context = `Method ${shortText(name)}`;
      if (!scores || typeof scores !== "object" || Array.isArray(scores)) {
        throw new Error(`${context}: scores must map feature IDs to numbers`);
      }
      const scoreMap = new Map(Object.entries(scores));
      requireExactIDs(scoreMap, labels, context);
      const rows = new Map();
      for (const [id, label] of labels) {
        const score = scoreMap.get(id);
        if (!Number.isFinite(score)) throw new Error(`${context}: score for ${shortText(id)} must be a finite number`);
        rows.set(id, {label, score});
      }
      const pooled = [...rows.values()];
      return {
        name,
        ...rank(pooled, positives, threshold, k),
        groups: groupNames.map((group) => {
          const {ids, positives: groupPositives} = groups.get(group);
          return {
            group, feature_count: ids.length, positive_count: groupPositives, negative_count: ids.length - groupPositives,
            ...rank(ids.map((id) => rows.get(id)), groupPositives, threshold),
          };
        }),
        calibration: calibration(pooled, positives, bins),
      };
    }),
  };
}
