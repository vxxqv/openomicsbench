# Release scorecard

The [public scorecard](https://vxxqv.github.io/openomicsbench/scorecard.html) records
GitHub's repository star count and GitHub downloads of uploaded release assets.
The Pages workflow captures these values daily and on a site deploy. The
latest successful capture replaces any earlier capture on the same UTC date.
The first capture starts the series. A gap means a snapshot was unavailable
for that day.

Each release's total sums the counters for its currently uploaded assets.
The downloadable JSON includes the asset names and individual counters.
GitHub's automatically generated source archives, repository clones and
downloads from PyPI, Bioconda or Zenodo have separate counting systems.
A release without uploaded assets has an unavailable total. A release with an
uploaded asset that has never been downloaded has a total of zero.

Replaced or deleted assets, unstars and GitHub counter corrections may cause
a decline. Compare pre- and post-release samples to see how adoption
changes over time. Other events can influence these counts.

Public page views are tracked separately with
[Cloudflare Web Analytics](site-analytics.md).
The [GitHub asset API](https://docs.github.com/en/rest/releases/assets)
describes the source counters.
