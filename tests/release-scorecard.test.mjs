import assert from 'node:assert/strict';
import test from 'node:test';
import { seriesFor } from '../site/scorecard.mjs';

const history = [
  { date: '2026-11-27', stars: 8, downloads: {} },
  { date: '2026-11-28', stars: 9, downloads: { v1: 0 } },
  { date: '2026-11-29', stars: 8, downloads: { v1: 12 } },
  { date: '2026-11-30', stars: 8, downloads: { v1: null } },
];

test('computes the star change against the previous observed date', () => {
  assert.deepEqual(seriesFor(history, '').map(row => row.change), [null, 1, -1, 0]);
});

test('distinguishes unobserved downloads from an observed zero', () => {
  const rows = seriesFor(history, 'v1');
  assert.deepEqual(rows.map(row => row.value), [null, 0, 12, null]);
  assert.deepEqual(rows.map(row => row.change), [null, null, 12, null]);
  assert.equal(seriesFor(history, 'toString')[0].value, null);
});
