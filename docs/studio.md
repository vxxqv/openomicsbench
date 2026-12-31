# Benchmark Studio

Studio compares **processed result tables**. The 16 small, deterministic synthetic examples test software behaviour. They contain no biological reads, patient records or inferred biological findings. They are separate from the 33 collection records and 15 ranking examples.

## Try the offline report

[Open the shifted boundaries example](https://vxxqv.github.io/openomicsbench/studio.html?overlap=50#peak-shift) in a browser or [download the standalone v17 report](https://github.com/vxxqv/openomicsbench/releases/download/v17.0.0/studio.html) to use offline. Both work without Python.

To generate the report and example tables yourself, start in a fresh Python 3.11+ environment and an empty writable directory. The commands below use the released package. If you are working from a source checkout, install with `python -m pip install .` at the repository root instead of the first command.

```sh
python -m pip install openomicsbench==17.0.0
python -m omicsbench studio report studio.html
python -m omicsbench studio list
python -m omicsbench studio run --json results.json
python -m omicsbench studio export peak-shift peaks
```

Open `studio.html` directly. Choose **Shifted boundaries** and move reciprocal overlap from 50% to 75%. Method A matches all three intervals at 50% and only one at 75%. Method B always matches two of three with no extra calls. A leads 1.00 to 0.80 at the first cutoff. B leads 0.80 to 0.33 at the second.

Choose **Use your own tables** to paste or upload three local TSVs. Edit the reference and both predictions together. Choose **Run comparison** to apply them. Download the inputs, numeric CSV or JSON comparison before switching cases. JSON includes error rows and may contain your identifiers. The offline page makes no network requests while scoring. The browser file picker accepts up to 8 MB per file.

## Use your own outputs in CI

Run these commands from the directory where you exported the example. In `validate peaks peaks/reference.tsv`, the first `peaks` selects the scoring method and the second is the folder containing the reference.

```sh
python -m omicsbench studio validate peaks peaks/reference.tsv peaks/A.tsv
python -m omicsbench studio score peaks peaks/reference.tsv peaks/A.tsv --json scored.json
python -m omicsbench studio compare peaks peaks/reference.tsv peaks/A.tsv peaks/B.tsv
python -m omicsbench studio sweep peaks/reference.tsv peaks/A.tsv --at 0.5 --at 0.75
python -m omicsbench studio guard peaks peaks/reference.tsv peaks/A.tsv peaks/B.tsv --cutoff 0.75 --max-drop 0.01
```

The final command passes on the exported example. To check that CI also catches a regression, rerun that command with `--cutoff 0.50`. Keep the tolerance fixed at 0.01.

| Reciprocal overlap | Baseline A F1 | Candidate B F1 | Guard result |
| --- | ---: | ---: | --- |
| 0.75 | 0.33 | 0.80 | Pass (exit 0) |
| 0.50 | 1.00 | 0.80 | Regression (exit 2) |

Replace `A.tsv` with baseline output and `B.tsv` with candidate output. The guard compares unrounded primary metrics. Positive improvement favours B for every family. Exit codes are 0 for success, 1 for data or file errors and 2 for a regression outside tolerance or a command syntax error. Existing output files and export folders are protected from replacement. The CLI hashes parsed, sorted tables with their family so row order and line endings do not affect the fingerprint. Store the files alongside the JSON to reproduce a comparison.

## Table contracts

Use UTF-8, a header and tab separators. Column order is fixed. Fields are unquoted and cannot be empty or padded. For all families except peaks, supply identical unique keys in every table. Each table can contain up to 100,000 data rows, or 500 intervals for peaks. Charts may show a subset, but metrics cover the entire table.

| Family | Columns in order | Primary metric | Cases |
| --- | --- | --- | --- |
| taxonomy | read, label | Macro F1 ↑ | Balanced, rare class, unassigned, label swap, extra class |
| peaks | chrom, start, end | F1 ↑ | Shifted, split, merged, touching edges, contig mismatch |
| expression | feature, value | Mean absolute error ↓ | Scale, low signal dropout, saturation |
| mixture | sample, component, fraction | Mean total variation ↓ | Minor component, pure controls, gradient |

**Taxonomy.** Use a unique read ID. The label `?` means unassigned and participates as a class. Each label in the reference or predictions contributes one F1 score, computed as twice the correct count divided by expected plus called. Abundance total variation is half the sum of absolute differences in class proportions. In `tax-swap` method A has perfect proportions but gets eight of twelve reads wrong.

**Peaks.** Use a shared coordinate system, exact contig names and zero-based half-open intervals. Supply unique intervals with unsigned integer coordinates up to 12 digits. Start must precede end. A match requires positive overlap covering at least the specified fraction of **both** spans. A maximum-cardinality matching gives each interval at most one partner. It does not maximise overlap length. An empty prediction file with a header scores zero precision, recall and F1.

**Expression.** Use one nonnegative value per unique feature in comparable units. Values must be finite and at most 1e100. MAE, RMSE and signed bias use the original scale. Log error compares log₂(1 + value). There is no implicit rescaling or differential-expression test.

**Mixtures.** Use unique sample and component pairs, including explicit zeroes. Each sample must sum to one within 1e-8. Total variation per sample is half the sum of absolute component errors. The primary score gives each sample equal weight. The CLI also reports mean absolute error by component.

## Python

```python
from pathlib import Path
from omicsbench.studio import compare

inputs = [Path("peaks", name + ".tsv").read_text(encoding="utf8")
          for name in ("reference", "A", "B")]
result = compare("peaks", *inputs, cutoff=0.75)
print(result["improvement"], result["A"]["errors"])
```

These fixtures are deliberately small. A method that wins here may behave differently on real samples. Choose thresholds before evaluating a held-out dataset.
