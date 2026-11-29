import assert from "node:assert/strict";
import test from "node:test";

import { selectExample } from "../site/abundance.mjs";

const cases = [
  { id: "shifted", ranks: { genus: {}, species: {} } },
  { id: "missing", ranks: { species: {} } },
];

test("shared link opens the selected example and rank", () => {
  assert.deepEqual(selectExample(cases, "?example=shifted&rank=genus"), { example: cases[0], rank: "genus" });
  assert.deepEqual(selectExample(cases, "?example=missing&rank=species"), { example: cases[1], rank: "species" });
});

test("unknown examples and ranks fall back to available values", () => {
  assert.deepEqual(selectExample(cases, "?example=old&rank=fictional"), { example: cases[0], rank: "species" });
  assert.deepEqual(selectExample(cases, "?example=missing&rank=genus"), { example: cases[1], rank: "species" });
});
