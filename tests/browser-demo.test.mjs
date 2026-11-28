import assert from 'node:assert/strict';
import test from 'node:test';
import { compare } from '../site/demo.mjs';

test('exact matching preserves different precision and recall tradeoffs', () => {
  const { methods } = compare('b\nc\na', 'a\nc\nd', 'a');
  assert.deepEqual(methods.first, {
    precision: 2 / 3, recall: 2 / 3, f1: 2 / 3,
    matched: ['a', 'c'], extra: ['d'], missed: ['b'],
  });
  assert.equal(methods.second.precision, 1);
  assert.equal(methods.second.recall, 1 / 3);
  assert.equal(methods.second.f1, 0.5);
});

test('normalizes surrounding whitespace and line endings', () => {
  const { reference, methods } = compare(' a \r\n\r\nB\rC', 'A\n C ', '');
  assert.deepEqual(reference, ['B', 'C', 'a']);
  assert.deepEqual(methods.first.matched, ['C']);
  assert.deepEqual(methods.first.extra, ['A']);
  assert.deepEqual(methods.second, { precision: 0, recall: 0, f1: 0, matched: [], extra: [], missed: ['B', 'C', 'a'] });
});

test('rejects duplicate IDs, malformed IDs, oversized text and an empty reference', () => {
  assert.throws(() => compare('a', 'a\n a ', ''), /Method A, line 2, repeats a/);
  assert.throws(() => compare('a', 'a', 'two ids'), /Method B, line 1/);
  assert.throws(() => compare(' \n ', '', ''), /at least one reference ID/);
  assert.throws(() => compare('a', 'x'.repeat(50001), ''), /50,000 characters/);
});
