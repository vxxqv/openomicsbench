const reportFormat = 'openomicsbench-browser-demo-v1';
const maxReportBytes = 2 * 1024 * 1024;
const idPattern = /^[A-Za-z0-9_.:-]{1,128}$/;

const examples = {
  reference: Array.from({ length: 8 }, (_, i) => 'item-00' + (i + 1)),
  first: ['item-001', 'item-002', 'item-003', 'item-004', 'item-005', 'item-006', 'item-008', 'item-009'],
  second: ['item-001', 'item-002', 'item-003', 'item-005', 'item-006', 'item-008'],
};

const summaryMetrics = [
  ['Precision', method => method.precision, true],
  ['Recall', method => method.recall, true],
  ['F1', method => method.f1, true],
  ['Matched IDs', method => method.matched.length, false],
  ['Extra IDs', method => method.extra.length, false],
  ['Missed IDs', method => method.missed.length, false],
];

function readIds(text, name) {
  const ids = new Set();
  if (text.length > 50000) throw new Error(name + ' exceeds 50,000 characters.');
  text.split(/\r\n|\r|\n/).forEach((line, index) => {
    const id = line.trim();
    if (!id) return;
    if (!idPattern.test(id)) {
      throw new Error(name + ', line ' + (index + 1) + ', needs an ID of up to 128 letters, digits, periods, underscores, colons, or hyphens.');
    }
    if (ids.has(id)) throw new Error(name + ', line ' + (index + 1) + ', repeats ' + id + '.');
    ids.add(id);
  });
  return ids;
}

function score(reference, calls) {
  const matched = [];
  const extra = [];
  const missed = [];
  for (const id of calls) (reference.has(id) ? matched : extra).push(id);
  for (const id of reference) if (!calls.has(id)) missed.push(id);
  const precision = calls.size ? matched.length / calls.size : 0;
  const recall = reference.size ? matched.length / reference.size : 0;
  return {
    precision,
    recall,
    f1: precision + recall ? (2 * precision * recall) / (precision + recall) : 0,
    matched: matched.sort(),
    extra: extra.sort(),
    missed: missed.sort(),
  };
}

export function compare(referenceText, firstText, secondText) {
  const reference = readIds(referenceText, 'Reference');
  if (!reference.size) throw new Error('Enter at least one reference ID.');
  const first = readIds(firstText, 'Method A');
  const second = readIds(secondText, 'Method B');
  return {
    format: reportFormat,
    reference: [...reference].sort(),
    methods: { first: score(reference, first), second: score(reference, second) },
  };
}

export function reopenReport(text) {
  let saved;
  try {
    saved = JSON.parse(text);
  } catch {
    throw new Error('Choose a complete JSON report downloaded from this demo.');
  }
  if (saved?.format !== reportFormat) {
    throw new Error('Choose a JSON report downloaded from this browser demo.');
  }
  const { reference, methods } = saved;
  const groups = [reference, methods?.first?.matched, methods?.first?.extra,
    methods?.second?.matched, methods?.second?.extra];
  for (const group of groups) {
    if (!Array.isArray(group)
      || group.some(id => typeof id !== 'string' || id.trim() !== id || !idPattern.test(id))) {
      throw new Error('The saved report has an invalid list of IDs.');
    }
  }
  const inputs = {
    reference: reference.join('\n'),
    first: methods.first.matched.concat(methods.first.extra).join('\n'),
    second: methods.second.matched.concat(methods.second.extra).join('\n'),
  };
  return { inputs, report: compare(inputs.reference, inputs.first, inputs.second) };
}

export function summaryCsv(report) {
  const { first, second } = report.methods;
  return [
    'Metric,Method A,Method B',
    ...summaryMetrics.map(([label, value]) => [label, value(first), value(second)].join(',')),
  ].join('\r\n') + '\r\n';
}

function downloadFile(text, type, filename) {
  const data = new Blob([text], { type });
  const url = URL.createObjectURL(data);
  const link = document.createElement('a');
  link.href = url;
  link.download = filename;
  link.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function attachDemo() {
  const editor = document.getElementById('result-inputs');
  const form = document.getElementById('benchmark-form');
  const fields = Object.fromEntries(Object.keys(examples).map(id => [id, document.getElementById(id)]));
  const message = document.getElementById('message');
  const results = document.getElementById('results');
  const resultsTitle = document.getElementById('results-title');
  const context = document.getElementById('report-context');
  const metrics = document.getElementById('metrics');
  const openReport = document.getElementById('open-report');
  const reportFile = document.getElementById('report-file');
  const importStatus = document.getElementById('import-status');
  let report = null;
  let importRevision = 0;
  const percent = new Intl.NumberFormat('en', { style: 'percent', maximumFractionDigits: 1 });

  function render() {
    const { first, second } = report.methods;
    const rows = summaryMetrics.map(([label, value, isRate]) => {
      const row = document.createElement('tr');
      const heading = document.createElement('th');
      heading.scope = 'row';
      heading.textContent = label;
      row.append(heading);
      for (const method of [first, second]) {
        const cell = document.createElement('td');
        const metric = value(method);
        cell.textContent = isRate ? percent.format(metric) : metric;
        row.append(cell);
      }
      return row;
    });
    metrics.replaceChildren(...rows);
    for (const [key, method] of Object.entries(report.methods)) {
      const details = document.getElementById(key + '-details');
      const groups = [['Matched', method.matched], ['Extra', method.extra], ['Missed', method.missed]];
      details.replaceChildren(...groups.map(([label, ids]) => {
        const line = document.createElement('p');
        const remainder = ids.length > 30 ? ' (+' + (ids.length - 30) + ' more in JSON)' : '';
        line.textContent = label + ' (' + ids.length + ') · ' + (ids.slice(0, 30).join(', ') || 'None') + remainder;
        return line;
      }));
    }
    results.hidden = false;
  }

  function updateReport(nextReport, source) {
    report = nextReport;
    message.textContent = '';
    const count = report.reference.length;
    context.textContent = source + ' · ' + count + (count === 1 ? ' reference ID' : ' reference IDs');
    render();
  }

  function run(source) {
    let nextReport;
    try {
      nextReport = compare(fields.reference.value, fields.first.value, fields.second.value);
    } catch (error) {
      results.hidden = true;
      report = null;
      message.textContent = error.message;
      return false;
    }
    updateReport(nextReport, source);
    return true;
  }

  function showReport() {
    editor.open = false;
    resultsTitle.focus();
  }

  function reset() {
    for (const [id, values] of Object.entries(examples)) fields[id].value = values.join('\n');
    return run('Worked example');
  }

  function clearPendingImport() {
    ++importRevision;
    importStatus.textContent = '';
  }

  openReport.disabled = false;
  openReport.addEventListener('click', () => reportFile.click());
  reportFile.addEventListener('change', async () => {
    const file = reportFile.files[0];
    reportFile.value = '';
    if (!file) return;
    clearPendingImport();
    const revision = importRevision;
    if (file.size > maxReportBytes) {
      importStatus.textContent = 'The saved report exceeds the 2 MiB viewing limit.';
      return;
    }
    let opened;
    try {
      opened = reopenReport(await file.text());
    } catch (error) {
      if (revision === importRevision) importStatus.textContent = error.message;
      return;
    }
    if (revision !== importRevision) return;
    for (const [id, value] of Object.entries(opened.inputs)) fields[id].value = value;
    updateReport(opened.report, 'Saved demo report · Scores recalculated');
    showReport();
  });
  form.addEventListener('submit', event => {
    event.preventDefault();
    clearPendingImport();
    if (run('Current inputs')) showReport();
  });
  form.addEventListener('input', () => {
    clearPendingImport();
    report = null;
    results.hidden = true;
    message.textContent = 'Compare results to score your changes.';
  });
  document.getElementById('reset').addEventListener('click', () => {
    clearPendingImport();
    if (reset()) showReport();
  });
  document.getElementById('download').addEventListener('click', () => {
    if (report) downloadFile(JSON.stringify(report, null, 2) + '\n', 'application/json', 'openomicsbench-demo-report.json');
  });
  document.getElementById('download-summary').addEventListener('click', () => {
    if (report) downloadFile(summaryCsv(report), 'text/csv;charset=utf-8', 'openomicsbench-demo-summary.csv');
  });
  reset();
}

if (typeof document !== 'undefined') attachDemo();
