import test from "node:test";
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {addReceipt} from "../site/workbench-receipt.mjs";

test("receipt hashes canonical Unicode reference rows and keeps per-score thresholds out", async () => {
  const features = [
    {feature_id: "𐀀", is_signal: 1, group: "G"},
    {feature_id: "a", is_signal: 0, group: "G"},
    {feature_id: "\ue000", is_signal: 1, group: "B"},
  ];
  const expectedRows = [["a", 0, "G"], ["\ue000", 1, "B"], ["𐀀", 1, "G"]];
  const expected = createHash("sha256").update(JSON.stringify(expectedRows), "utf8").digest("hex");
  const report = {feature_count: 3, methods: [{
    name: "run", average_precision: 0.75, sweep: [0.1, 0.8],
    top_k: {k: 1, boundary_score: 0.8, expected_precision: 1},
  }]};
  const receipt = await addReceipt(report, features);
  assert.equal(receipt.truth_fingerprint_sha256, expected);
  assert.equal(receipt.schema_version, 1);
  assert.deepEqual(receipt.methods, [{name: "run", average_precision: 0.75, top_k: {k: 1, expected_precision: 1}}]);
  assert.equal((await addReceipt(report, features.reverse())).truth_fingerprint_sha256, expected);
  assert.ok(!JSON.stringify(receipt).includes("𐀀"));
});
