import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import test from "node:test";
import {analyzeCase, parseTables, uploadLimits} from "../site/workbench-data.mjs";

const truth = "feature_id,is_signal\na,1\nb,1\nc,0\nd,0\ne,0";
const scores = "feature_id,score\na,1\nb,0.5\nc,0.5\nd,0.5\ne,0";
const method = {name: "Baseline", csv: scores};

function closeTo(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-12, `expected ${actual} to be within 1e-12 of ${expected}`);
}

test("quoted CSV preserves literal case-sensitive IDs and matches independent row orders", () => {
  const unusualTruth = '\ufeffis_signal,feature_id\r\n1,"a,""quote"""\r\n0,"line\r\nbreak"\r\n1,__proto__\r\n0,A\r\n1,a\r\n';
  const unusualScores = 'feature_id,score\ra,0.2\rA,0.4\r__proto__,0.9\r"line\r\nbreak",0.7\r"a,""quote""",0.8';
  const unusualGroups = 'group,feature_id\n"stratum, X",A\n"stratum, X",a\nY,__proto__\nY,"line\r\nbreak"\nY,"a,""quote"""';
  const data = parseTables({truth: unusualTruth, groups: unusualGroups, methods: [{name: "Scores", csv: unusualScores}]});
  assert.equal(data.id, "local");
  assert.deepEqual(data.provenance, {kind: "user-provided-csv", has_groups: true});
  assert.deepEqual(data.features.map((row) => row.feature_id), ['a,"quote"', "line\r\nbreak", "__proto__", "A", "a"]);
  assert.ok(Object.hasOwn(data.methods[0].scores, "__proto__"));
  assert.equal(data.methods[0].scores.__proto__, 0.9);
  assert.deepEqual(analyzeCase(data).methods[0].groups.map(({group}) => group), ["Y", "stratum, X"]);
});

test("missing, unexpected and duplicate features are reported before analysis", () => {
  assert.throws(() => parseTables({truth, methods: [{name: "Baseline", csv: scores.replace("e,0", "E,0") }]}),
    /Method "Baseline" CSV: missing feature IDs \(1\): "e"; unexpected feature IDs \(1\): "E"/);
  assert.throws(() => parseTables({truth, methods: [method], groups: "feature_id,group\na,one\nb,two\nf,three"}),
    /Groups CSV: missing feature IDs \(3\).*unexpected feature IDs \(1\)/);
  assert.throws(() => parseTables({truth, methods: [{name: "Duplicate", csv: `${scores}\na,0`}]}),
    /Method "Duplicate" CSV line 7: duplicate feature ID "a"/);
  assert.throws(() => parseTables({truth, methods: [method, method]}), /Duplicate method name "Baseline"/);
});

test("malformed CSV records and non-binary truth are rejected with useful locations", () => {
  for (const [invalid, message] of [
    ["feature_id,is_signal\na,2", /line 2: is_signal must be 0 or 1/],
    ["feature_id,feature_id\na,1", /expected exactly the columns feature_id,is_signal/],
    ['feature_id,is_signal\n"a,1', /line 2: unclosed quoted field/],
    ['feature_id,is_signal\n"a"z,1', /line 2: unexpected text after a quoted field/],
    ['feature_id,is_signal\na"z,1', /line 2: quote in an unquoted field/],
    ["feature_id,is_signal\na,1,", /line 2: expected exactly two fields/],
    ["feature_id,is_signal\na,1\n\n", /line 3: expected exactly two fields/],
    ["feature_id,is_signal\n,1", /line 2: feature_id must be nonempty text/],
    ["feature_id,is_signal\n", /no feature rows/],
  ]) {
    assert.throws(() => parseTables({truth: invalid, methods: [method]}), message);
  }
});

test("rank-only scores accept finite decimals but skip calibration", () => {
  const rankOnly = {...method, csv: scores.replace("a,1", "a,+2e1").replace("e,0", "e,-1_000.25")};
  const data = parseTables({truth, methods: [rankOnly, {...method, name: "Probability"}]});
  assert.equal(data.features[0].group, "All features");
  assert.deepEqual(data.provenance, {kind: "user-provided-csv", has_groups: false});
  const [arbitrary, probability] = analyzeCase(data, {threshold: -0.01}).methods;
  assert.equal(arbitrary.sweep.at(-1).threshold, -1000.25);
  assert.equal(arbitrary.calibration, null);
  assert.equal(arbitrary.at_threshold.tn, 1);
  assert.ok(probability.calibration);
  for (const value of ["", "NaN", "Infinity", "-Infinity", "1e309", "0xA", "1__0", "1/2"]) {
    assert.throws(() => parseTables({truth, methods: [{...method, csv: scores.replace("a,1", `a,${value}`)}]}),
      /line 2: score must be a finite number/);
  }
});

test("ranking includes whole ties, retains no calls and resolves shortlist bounds", () => {
  const data = parseTables({truth, methods: [method]});
  const run = analyzeCase(data, {k: 2});
  assert.deepEqual([run.feature_count, run.positive_count, run.negative_count], [5, 2, 3]);
  const [result] = run.methods;
  assert.deepEqual(result.sweep.map(({threshold, tp, fp}) => [threshold, tp, fp]),
    [[null, 0, 0], [1, 1, 0], [0.5, 2, 2], [0, 2, 3]]);
  assert.deepEqual(result.at_threshold, {threshold: 0.5, tp: 2, fp: 2, tn: 1, fn: 0,
    precision: 0.5, recall: 1, specificity: 1 / 3, f1: 2 / 3});
  assert.equal(result.average_precision, 0.75);
  assert.equal(result.auroc, 5 / 6);
  assert.deepEqual(result.top_k, {k: 2, boundary_score: 0.5, boundary_tie_size: 3, boundary_slots: 1,
    min_true_positives: 1, expected_true_positives: 1 + 1 / 3, max_true_positives: 2,
    min_precision: 0.5, expected_precision: (1 + 1 / 3) / 2, max_precision: 1});
  assert.equal(analyzeCase(data, {threshold: 1.01}).methods[0].at_threshold.precision, null);
});

test("calibration includes exact bin edges and distinguishes impossible forecasts", () => {
  const data = parseTables({truth, methods: [method]});
  const [{calibration}] = analyzeCase(data, {bins: 2}).methods;
  assert.deepEqual(calibration.bins, [
    {lower: 0, upper: 0.5, count: 1, event_count: 0, observed_rate: 0, mean_probability: 0},
    {lower: 0.5, upper: 1, count: 4, event_count: 2, observed_rate: 0.5, mean_probability: 0.625},
  ]);
  closeTo(calibration.brier_score, 0.15);
  closeTo(calibration.ece, 0.1);
  closeTo(calibration.log_loss, 3 * Math.LN2 / 5);
  const impossible = parseTables({truth, methods: [{...method, csv: scores.replace("b,0.5", "b,0")}]});
  const [{calibration: failed}] = analyzeCase(impossible, {bins: 4}).methods;
  assert.equal(failed.log_loss, null);
  assert.equal(failed.impossible_outcomes, 1);
  assert.equal(failed.bins[1].mean_probability, null);
});

test("classless group metrics remain undefined and groups use code-point order", () => {
  const data = parseTables({truth, methods: [method], groups: "feature_id,group\ne,first\nd,😀\nc,\ue000\nb,first\na,first"});
  const [{groups}] = analyzeCase(data).methods;
  assert.deepEqual(groups.map(({group}) => group), ["first", "\ue000", "😀"]);
  for (const group of groups.slice(1)) {
    assert.equal(group.average_precision, null);
    assert.equal(group.auroc, null);
    assert.equal(group.at_threshold.recall, null);
  }
});

test("data and option limits also apply when analyzing a supplied object", () => {
  const data = parseTables({truth, methods: [method]});
  assert.throws(() => parseTables({truth: "x".repeat(uploadLimits.characters + 1), methods: [method]}), /exceeds/);
  const large = Array.from({length: uploadLimits.features + 1}, (_, index) => `f${index},0`).join("\n");
  assert.throws(() => parseTables({truth: `feature_id,is_signal\n${large}`, methods: [method]}), /exceeds .* feature rows/);
  assert.throws(() => analyzeCase({...data, methods: [data.methods[0], data.methods[0]]}), /Duplicate method name/);
  assert.throws(() => analyzeCase({...data, methods: [{name: "bad", scores: {...data.methods[0].scores, a: NaN}}]}), /finite number/);
  assert.throws(() => analyzeCase(data, {k: 6}), /Shortlist size/);
  assert.throws(() => analyzeCase(data, {bins: 0}), /Bins must be an integer/);
  assert.throws(() => analyzeCase(data, {threshold: Infinity}), /Threshold must be a finite number/);
  const single = parseTables({truth: "feature_id,is_signal\nX,1", methods: [{name: "One", csv: "feature_id,score\nX,.8"}]});
  const [singleResult] = analyzeCase(single).methods;
  assert.equal(singleResult.top_k.k, 1);
  assert.equal(singleResult.auroc, null);
});

test("CSV round-trip preserves real bundled score-ties rankings and calibration", () => {
  const fixture = JSON.parse(readFileSync(new URL("../src/omicsbench/benchmark_cases/score-ties.json", import.meta.url), "utf8"));
  const data = parseTables({
    truth: `feature_id,is_signal\n${fixture.features.map(({feature_id, is_signal}) => `${feature_id},${is_signal}`).join("\n")}`,
    groups: `feature_id,group\n${fixture.features.map(({feature_id, group}) => `${feature_id},${group}`).join("\n")}`,
    methods: fixture.methods.map(({name, scores: values}) => ({
      name, csv: `feature_id,score\n${Object.entries(values).reverse().map(([id, value]) => `${id},${value}`).join("\n")}`,
    })),
  });
  const expected = analyzeCase(fixture);
  assert.deepEqual(analyzeCase(data), expected);
  // Reference values from Python's score_case and calibrate_case for this fixture.
  const references = [
    ["Binned scorer", 0.4513888888888889, 0.671875, [5, 5, 11, 3], [0.4, 0.5, 0.6], 0.25143333333333334, 0.18666666666666665],
    ["Fine-grained scorer", 0.6033988672146566, 0.7421875, [6, 5, 11, 2], [0.6, 0.6, 0.6], 0.24413333333333334, 0.2675],
  ];
  for (const [index, result] of expected.methods.entries()) {
    const [name, ap, auroc, counts, bounds, brier, ece] = references[index];
    const {at_threshold: point, top_k: shortlist, calibration} = result;
    assert.equal(result.name, name);
    closeTo(result.average_precision, ap);
    closeTo(result.auroc, auroc);
    assert.deepEqual([point.tp, point.fp, point.tn, point.fn], counts);
    assert.deepEqual([shortlist.min_precision, shortlist.expected_precision, shortlist.max_precision], bounds);
    closeTo(calibration.brier_score, brier);
    closeTo(calibration.ece, ece);
  }
});
