# Benchmark lab

The lab compares scoring methods against known binary labels. The 15 bundled datasets are small, deterministic simulations with abstract feature IDs. Each isolates a ranking or decision problem that also occurs in omics result tables. Use the existing [benchmark suite](benchmark-suites.md) for assay-specific inputs and reference comparisons.

## Open a browser case

[Open the group-reversal case](https://vxxqv.github.io/openomicsbench/lab.html?case=group-reversal&threshold=0.65&k=5). Both scorers have the same average precision (0.814 to three decimal places) across all 28 features. At a cutoff of 0.65, each finds 7 of the 14 signals and makes two false calls. Which scorer would you choose for `group-a`?

Read the group table before deciding. The number of signals each scorer finds depends on the group.

| Group | Scorer A | Scorer B |
| --- | ---: | ---: |
| `group-a` | 6 of 7 | 1 of 7 |
| `group-b` | 1 of 7 | 6 of 7 |

Change the cutoff and watch the group counts. The precision–recall curves still describe the full rankings. Change the shortlist size to try a fixed selection budget. Use **Copy case link** to share the settings or **Download comparison** to save the results.

To preview the site from this checkout:

```sh
python -m pip install -e .
python scripts/build_benchmark_lab.py site
python -m http.server --directory site 8000
```

Open `http://localhost:8000/lab.html`. The Pages workflow generates the same JSON asset when it builds the site.

## Compare your own results in the Workbench

Open the [Workbench](https://vxxqv.github.io/openomicsbench/workbench.html) or use **Open in Workbench** from a bundled case. Upload or paste the truth table and two or more named score tables. Add a group table to see where the same operating point behaves differently across groups. You can change the cutoff and shortlist size after running the comparison.

The Workbench processes tables in the current browser tab. Downloading the JSON exports aggregate results and a SHA-256 fingerprint of the feature IDs, binary labels and group assignments. It omits input rows and the full list of unique scores. The CSV export is convenient for review in a spreadsheet. Review the exported method and group names before sharing. Use **Clear** to remove the inputs and results from the page.

## Use the Python package

In a fresh Python 3.11+ environment, run these commands from an empty, writable directory.

```sh
python -m pip install openomicsbench==17.0.0
python -m omicsbench lab list
python -m omicsbench lab run group-reversal --threshold 0.65 --top-k 5 --json comparison.json
```

Open `comparison.json`. For each entry in `methods`, compare `at_threshold.tp` with the two `groups[].at_threshold.tp` counts above. Use fresh output paths when repeating a run.

To try a different case, export the inputs and evaluate a shortlist with tied scores.

```sh
python -m omicsbench lab export score-ties > score-ties.json
python -m omicsbench lab export score-ties --tables score-ties.zip
python -m omicsbench lab run score-ties --top-k 5 --bootstrap 500 --seed 12
```

`lab run` reports ranked metrics, the distinct thresholds, and group metrics for that case. With `--json`, it writes UTF-8 to a new file. Omit the option to send the report to standard output. `lab export` writes the source dataset as JSON. Its optional ZIP contains aligned truth, group, and method CSVs with a manifest describing the score files and provenance.

## Evaluate your own score tables

For a practice run, extract `score-ties.zip` into a new directory. Keep `truth.csv` there and copy `scores/method-01.csv` and `scores/method-02.csv` beside it as `baseline.csv` and `candidate.csv`, respectively. Run the scoring and guard examples from that directory.

For your own data, create `truth.csv` with `feature_id,is_signal` and one or more score CSVs with `feature_id,score`. Use 0 for background and 1 for signal. Every table must contain the same unique feature IDs. Row order can differ. Higher finite scores must mean stronger evidence. Thresholds use the submitted score scale.

```sh
python -m omicsbench lab score --truth truth.csv --method "baseline=baseline.csv" --method "candidate=candidate.csv" --threshold 0.5 --top-k 5 --bootstrap 500 --seed 12 --json my-scores.json
```

The CSV command runs locally. Add `--groups groups.csv` to produce group reports. The optional CSV must have exactly `feature_id,group` and the same unique IDs. A table with missing, extra or duplicate IDs returns an error, preventing a method from gaining an advantage by withholding hard examples.

## Audit inputs, choose a cutoff, and check calibration

```sh
python -m omicsbench lab audit small-group-blind-spot
python -m omicsbench lab choose f1-switch --min-recall 0.5 --max-fp 2 --prefer f1
python -m omicsbench lab calibrate calibration-drift --bins 5
```

- **Input audit.** Review group sizes and prevalence, tied or constant scores, and pairwise ranking agreement. Use the SHA-256 fingerprint to identify the scoring inputs independently of row order.
- **Cutoff planner.** Apply explicit precision or recall floors and a false-positive budget. The report distinguishes an achievable numeric cutoff, making zero calls, and having no feasible point. The Pareto frontier reports true-positive and false-positive trade-offs. Verify the chosen cutoff on held-out data.
- **Calibration.** If the scores represent probabilities, report squared error (Brier), log loss, reliability bins and expected calibration error overall and by group. Brier skill compares against predicting the observed prevalence for every row. Infinite log loss is represented by a null score and the count of impossible predictions. ECE depends on the number of bins and the sample size.

Each tool also accepts `--truth`, repeated `--method` options, and optional `--groups` instead of a bundled case ID. Calibration scores must be finite probabilities between 0 and 1. Ranking metrics accept arbitrary finite scores.

## Validate a locked cutoff on held-out data

```sh
python -m omicsbench lab holdout group-reversal --test-fraction 0.3 --seed 11 --min-precision 0.65 --min-recall 0.25
```

The example uses 20 tuning rows and eight held-out rows. Both methods select a cutoff of 0.59 on tuning rows. On held-out rows, Scorer A has F1 of 0.500 and misses the requested targets. Scorer B has F1 of 0.857 and meets them.

Use `--split split.csv` with your own `feature_id,split` table and mark every feature as `tune` or `test`. The command validates exact ID coverage and requires both classes in both sets. For measurements tied to a donor, study, or other independent unit, define that separation yourself before tuning and pass the resulting split. The default splitter is at the row level. Keep test rows out of upstream fitting and calibration. A holdout receipt contains split feature IDs, so review it before sharing.

## Guard saved results in CI

```sh
python -m omicsbench lab score --truth truth.csv --method model=baseline.csv --threshold 0.5 --json baseline.json
python -m omicsbench lab score --truth truth.csv --method model=candidate.csv --threshold 0.5 --json candidate.json
python -m omicsbench lab guard baseline.json candidate.json --max-drop average_precision=0.02 --max-drop recall=0.05
```

The guard compares methods with matching names, or a pair named with `--baseline-method` and `--candidate-method`. It requires the same truth fingerprint and class counts. Cutoff metrics require a matching threshold. Top-k precision requires a matching shortlist size. A drop beyond the allowed limit or an undefined required metric exits with status 2. Incompatible or malformed input exits with status 1.

Browser Workbench JSON and Python rank reports can be compared directly. Supported budgets are `average_precision`, `auroc`, `f1`, `precision`, `recall`, `specificity`, `top_k_precision` and `worst_group_recall`. The group metric uses the lowest recall among groups with positive labels.

## What the metrics mean

| Metric | How to read it |
| --- | --- |
| Average precision | Weighted precision across recall increases. Equal scores enter as one block. The random-ranking reference level depends on signal prevalence. |
| AUROC | The fraction of positive–negative pairs ordered correctly, with half credit for ties. |
| At the threshold | Scores equal to or above the cutoff are called. Precision and recall use the resulting confusion counts. |
| Top-k tie range | If a tied score crosses the last slot, the minimum and maximum account for all admissible selections. The expected precision averages uniform draws within that tie. |
| Paired bootstrap AP difference | Score methods on the same draws within each truth class and subtract AP for the first method. The percentile interval describes sensitivity to resampling the supplied feature rows. |

A zero denominator yields JSON `null` and a dash in the browser. The bootstrap interval describes the supplied data under the stated resampling model. Feature dependence, new datasets or population-level effects require a separate study design.

## Case library

| Case ID | What to investigate |
| --- | --- |
| `class-imbalance` | High accuracy alongside missed signals. |
| `score-ties` | Precision when a shortlist splits a tied band. |
| `calibration-drift` | Ranking held constant within groups while a fixed score cutoff changes. |
| `group-reversal` | Equal pooled metrics and opposite group leaders. |
| `pooled-batch-confounding` | An apparent pooled signal built entirely from batch membership. |
| `top-k-tradeoff` | A strong first five that misses later signals. |
| `no-signal-group` | Undefined recall in a group with no positives. |
| `inverted-ranking` | A score direction error that reverses the ranking. |
| `confident-outlier` | The consequences of a high-scoring false positive. |
| `f1-switch` | Methods whose F1 ranking depends on the cutoff. |
| `small-group-blind-spot` | Pooled performance dominated by a larger group. |
| `score-scale-compression` | Identical ranks with very different operating points. |
| `threshold-equality` | Scores exactly equal to the threshold. |
| `matched-ap-sensitivity` | Equal AP alongside different sensitivity at a shared cutoff. |
| `background-hotspot` | False positives concentrated in a small background group. |

The source files live in the package. Regenerate them with `python workflows/build_benchmark_lab_cases.py` or run the generator with `--check` to verify byte-for-byte reproducibility.
