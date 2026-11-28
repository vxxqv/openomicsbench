const count = new Intl.NumberFormat('en');
const dates = new Intl.DateTimeFormat('en', { dateStyle: 'medium', timeZone: 'UTC' });
const timestamp = new Intl.DateTimeFormat('en', { dateStyle: 'medium', timeStyle: 'short', timeZone: 'UTC' });

export function seriesFor(history, tag) {
  const read = record => tag ? (Object.hasOwn(record.downloads, tag) ? record.downloads[tag] : null) : record.stars;
  return history.map((record, index) => {
    const value = read(record);
    const prior = index ? read(history[index - 1]) : null;
    return {
      date: record.date,
      value,
      change: value === null || prior === null ? null : value - prior,
    };
  });
}

function rowFor(title, ...values) {
  const row = document.createElement('tr');
  const label = document.createElement('th');
  label.scope = 'row';
  label.append(title);
  row.append(label);
  for (const value of values) {
    const cell = document.createElement('td');
    cell.textContent = value;
    row.append(cell);
  }
  return row;
}

function displayNumber(value) {
  return value === null ? '—' : count.format(value);
}

async function renderScorecard() {
  const element = id => document.getElementById(id);
  const status = element('scorecard-status');
  try {
    const response = await fetch('scorecard-data.json', { cache: 'no-cache' });
    if (!response.ok) throw new Error('Metrics could not be retrieved');
    const { format, repository, latest, history } = await response.json();
    if (format !== 'openomicsbench-release-scorecard-v1' || repository !== 'vxxqv/openomicsbench' || !history.length) {
      throw new Error('Unexpected metrics format');
    }
    const uploaded = latest.releases.filter(release => release.downloads !== null);
    element('stars').textContent = count.format(latest.stars);
    element('downloads').textContent = displayNumber(
      uploaded.length ? uploaded.reduce((total, release) => total + release.downloads, 0) : null,
    );
    element('tracked-releases').textContent = count.format(uploaded.length);
    const selection = element('history-series');
    for (const release of latest.releases) {
      const link = document.createElement('a');
      link.textContent = release.tag;
      link.href = 'https://github.com/vxxqv/openomicsbench/releases/tag/' + encodeURIComponent(release.tag);
      const heading = document.createElement('span');
      heading.append(link);
      if (release.prerelease) heading.append(' (pre-release)');
      const assetCount = release.assets.length;
      element('releases').append(rowFor(
        heading, dates.format(new Date(release.published_at)), count.format(assetCount), displayNumber(release.downloads),
      ));
      if (assetCount || history.some(record => Number.isInteger(record.downloads[release.tag]))) {
        const option = document.createElement('option');
        option.value = release.tag;
        option.textContent = release.tag + ' downloads';
        selection.append(option);
      }
    }
    element('history-description').textContent =
      'History starts ' + dates.format(new Date(history[0].date)) +
      '. The table shows up to 30 recent published observations.';
    function renderHistory() {
      element('history-value').textContent = selection.value ? 'Downloads' : 'Stars';
      const rows = seriesFor(history, selection.value).slice(-30).reverse().map(({ date, value, change }) =>
        rowFor(dates.format(new Date(date)), displayNumber(value),
          change !== null && change > 0 ? '+' + count.format(change) : displayNumber(change)));
      element('history').replaceChildren(...rows);
    }
    selection.addEventListener('change', renderHistory);
    renderHistory();
    status.textContent = 'Snapshot from ' + timestamp.format(new Date(latest.captured_at)) + ' UTC.';
    element('scorecard').hidden = false;
  } catch {
    status.textContent = 'GitHub metrics are temporarily unavailable. Refresh this page to try again.';
  }
}

if (typeof document !== 'undefined') renderScorecard();
