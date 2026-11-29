# Add an OpenOmicsBench result check to GitHub Actions

This starter checks processed cluster labels against the 90 synthetic cells in the installed OpenOmicsBench `singlecell-001` benchmark. One example reproduces the reference partition. The other assigns the same cells to one cluster and fails the gate. The workflow checks both outcomes and saves the reports from both runs.

## Copy the workflow

1. Copy this directory into your repository as `integrations/github-actions/`.
2. Copy [the tested workflow](../../.github/workflows/openomicsbench-check.yml) to `.github/workflows/openomicsbench-check.yml` in your repository.
3. Commit the files and open a pull request in your repository. On your default branch you can also choose **Run workflow** in the Actions tab.

The workflow installs OpenOmicsBench v15.0.0 with a SHA-256-pinned wheel. NumPy and Pydantic match the release's tested versions. Their transitive dependencies are pinned for Python 3.14. [v15.0.0 release assets](https://github.com/vxxqv/openomicsbench/releases/tag/v15.0.0)

Download the run artifact to find `evaluation.json`, `evaluation.junit.xml`, `gate.json`, `gate.junit.xml`, `evidence.zip` and `evidence-verification.json` for each example.

## Run the same checks locally

Use a fresh Python 3.14 environment. On PowerShell, use `.venv/Scripts/python.exe` in place of the activated `python` after creating the environment.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install --no-deps -r integrations/github-actions/requirements.txt
python -m pip check

python integrations/github-actions/evaluate.py --example reference --output check-reference
status=0
python integrations/github-actions/evaluate.py --example collapsed --output check-collapsed || status=$?
test "$status" -eq 2

python -m omicsbench evidence verify check-reference/evidence.zip
python -m omicsbench evidence verify check-collapsed/evidence.zip
```

Use a new output directory for each run. Exit 0 is an accepted evaluation and gate. Exit 2 is a completed evaluation or gate failure with reports and verified evidence. Exit 1 indicates the check could not complete. Evidence verification checks the archive and its digests, so a completed failed comparison can still have a verified archive.

## Check your pipeline's results

Replace the two synthetic steps with a call like this after your pipeline runs against the same packaged benchmark:

```sh
python integrations/github-actions/evaluate.py --results pipeline-output --output result-check
```

Provide `pipeline-output/singlecell-001.cells.tsv` with one row per cell and the columns `cell_id` and `label`. Include `pipeline-output/method.json` with `schema_version` set to `1.0` and the `name` and `version` of the producer. Use a result manifest to map different filenames or native column headers. [Result manifest reference](https://github.com/vxxqv/openomicsbench/blob/v15.0.0/docs/benchmark-suites.md#index-pipeline-outputs)

Let exit 2 fail the check when evaluating your own result. Update the artifact path to match your output directory and select what to share. Evidence ZIPs include the submitted result table and method receipt.
