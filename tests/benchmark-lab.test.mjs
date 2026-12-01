import test from "node:test";
import assert from "node:assert/strict";
import {constrainedCutoff, groupAtThreshold, operatingPoint, readSelection, shortlist} from "../site/lab.mjs";

test("the selected cutoff takes the whole tied score band", () => {
  const sweep = [{threshold: null, tp: 0}, {threshold: 0.9, tp: 1}, {threshold: 0.5, tp: 4}];
  assert.equal(operatingPoint(sweep, 0.5).tp, 4);
  assert.equal(operatingPoint(sweep, 0.501).tp, 1);
  assert.equal(operatingPoint(sweep, 1).tp, 0);
});

test("top-k tie bounds account for positives already above the cutoff", () => {
  const features = [
    {feature_id: "a", is_signal: 1}, {feature_id: "b", is_signal: 1},
    {feature_id: "c", is_signal: 0}, {feature_id: "d", is_signal: 0},
  ];
  const scores = {a: 0.9, b: 0.8, c: 0.8, d: 0.8};
  assert.deepEqual(shortlist(features, scores, 2), {
    k: 2, boundary_score: 0.8, boundary_tie_size: 3, boundary_slots: 1,
    min_true_positives: 1, expected_true_positives: 1 + 1 / 3, max_true_positives: 2,
    min_precision: 0.5, expected_precision: (1 + 1 / 3) / 2, max_precision: 1,
  });
});

test("a group with no signal has undefined recall", () => {
  const features = [{feature_id: "a", group: "background", is_signal: 0}];
  const [{at_threshold}] = groupAtThreshold(features, {a: 0.5}, 0.5);
  assert.deepEqual(at_threshold, {
    threshold: 0.5, tp: 0, fp: 1, tn: 0, fn: 0,
    precision: 0, recall: null, specificity: 0, f1: 0,
  });
});

test("cutoff selection handles feasible tradeoffs and impossible constraints", () => {
  const sweep = [
    {threshold: null, tp: 0, fp: 0, recall: 0, f1: 0},
    {threshold: 0.9, tp: 1, fp: 0, recall: 0.5, f1: 2 / 3},
    {threshold: 0.6, tp: 2, fp: 1, recall: 1, f1: 0.8},
  ];
  assert.deepEqual(constrainedCutoff(sweep, 0.5, 1), {selected: sweep[2], count: 2});
  assert.deepEqual(constrainedCutoff(sweep, 0.5, 0), {selected: sweep[1], count: 1});
  assert.deepEqual(constrainedCutoff(sweep, 1, 0), {selected: null, count: 0});
});

test("an invalid deep link falls back to a valid pair and settings", () => {
  const entry = {
    case: {id: "group-reversal"},
    report: {methods: [{name: "A"}, {name: "B"}], feature_count: 12},
  };
  assert.deepEqual(readSelection([entry], "?a=B&b=B&threshold=bad&k=13"), {
    entry, a: "B", b: "A", threshold: 0.5, k: 5,
  });
  assert.deepEqual(readSelection([entry], "?threshold=0.65&k=1"), {
    entry, a: "A", b: "B", threshold: 0.65, k: 1,
  });
});
