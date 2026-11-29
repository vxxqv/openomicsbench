import assert from 'node:assert/strict';
import test from 'node:test';
import { compare, reopenReport, summaryCsv } from '../site/demo.mjs';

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

test('exports rates and counts without the original IDs', () => {
  const report = compare('item-a\nitem-b', 'item-a\nitem-c', '');
  assert.equal(summaryCsv(report), [
    'Metric,Method A,Method B',
    'Precision,0.5,0',
    'Recall,0.5,0',
    'F1,0.5,0',
    'Matched IDs,1,0',
    'Extra IDs,1,0',
    'Missed IDs,1,2',
    '',
  ].join('\r\n'));
});

test('reopens the downloaded ID sets and recalculates saved scores', () => {
  const expected = compare('A\nB\nC', 'A\nother', '');
  const saved = structuredClone(expected);
  saved.methods.first.f1 = 1;
  saved.methods.second.missed = [];
  const { inputs, report } = reopenReport(JSON.stringify(saved));
  assert.deepEqual(inputs, { reference: 'A\nB\nC', first: 'A\nother', second: '' });
  assert.deepEqual(report, expected);
});

test('rejects malformed or incompatible saved reports and invalid ID sets', () => {
  assert.throws(() => reopenReport('{'), /complete JSON report/);
  assert.throws(() => reopenReport('{}'), /browser demo/);
  const saved = compare('A', 'A', '');
  saved.methods.first.extra = ['B\n'];
  assert.throws(() => reopenReport(JSON.stringify(saved)), /invalid list of IDs/);
  saved.methods.first.extra = ['A'];
  assert.throws(() => reopenReport(JSON.stringify(saved)), /repeats A/);
});
