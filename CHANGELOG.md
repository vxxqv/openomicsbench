# Changes

## 17.0.0 (candidate)

- Compare reference and prediction tables in the offline [Benchmark Studio](docs/studio.md).
- Inspect five mock taxonomy cases, five genomic peak cases, three expression quantification cases and three cell-mixture cases.
- Audit one-to-one peak matches, class confusion, feature residuals and sample-level composition errors.
- Run threshold sweeps and compare a candidate with a baseline in CI.
- Try a live peak comparison on the homepage and open the same cutoff in Studio.
- Existing collection IDs, reference data and ranking cases are unchanged.

## 16.0.1

- Save Lab run and score outputs to a new UTF-8 JSON file with `--json`.
- Link the group-reversal example from the README.
- Preserve the Pages deploy artifact when a workflow is rerun.

## 16.0.0

- Redesigned the homepage with task-based starting points, live catalog counts, and links to interactive examples.
- Added 15 original synthetic ranking datasets covering imbalance, tied scores, cutoff changes, group reversals, and other decision problems.
- Added a browser lab with case search, live threshold and shortlist controls, precision–recall curves, group comparisons, downloadable datasets and reports, and shareable configurations.
- Added `omicsbench lab` for offline scoring, with tie-aware AP and AUROC, threshold sweeps, group results for bundled cases, top-k bounds, and optional paired bootstrap intervals.
- Added cutoff planning under explicit error budgets, probability calibration, and data audits with stable input fingerprints. CLI tools accept local truth, score and group tables. Bundled cases export as reusable CSV archives.
- Added a private browser Workbench for uploading or pasting multiple score tables. It exports aggregate JSON and CSV and accepts a handoff from any of the 15 synthetic cases.
- Added a held-out evaluation workflow with reproducible or explicit splits and locked thresholds, and a CI guard for comparing evaluation receipts on the same labels and groups.
- Added deterministic dataset generation, Python and JavaScript checks, and a Chromium test of the new lab workflow.

## 15.0.0

Six sourced single-cell RNA-seq cases from the CellBench study expand the catalog to 31 objects. Three platforms and three technical plates are represented; all six cases come from one study and are not independent cohorts. Counts, cell labels, source hashes, reference-identifier checks, transformations and reuse notices are recorded for each case. A separate five-line source was audited but withheld because its feature naming did not meet this release's reference rule.

Processed-result assessment commands now report partition and annotation agreement for single cells, region-limited exact small-variant matches, chromatin peak overlap and supplied QC values, and peptide-identification agreement. An optional AnnData export adapter supports explicitly selected fields. These reports compare results against declared references; they do not infer biological truth from raw reads. The website includes a multi-assay guide and updated searchable catalog.

## 14.0.0

The RNA-seq CLI now offers `rnaseq qc` for descriptive sample-level count summaries plus optional linked design checking, and `rnaseq assess-de` for adjusted-p-value call counts and effect-direction agreement with the archived reference. Both are available through the Python API. A paired-study Python notebook and an R Markdown walkthrough show the input and its limitations. The project site has a dedicated RNA-seq guide and a bundled catalog for local viewing. Cloudflare Web Analytics is deployed on the public site.

Four new bulk RNA-seq objects (`rnaseq-014` through `rnaseq-017`) bring the biological collection to 16 objects from 11 Expression Atlas studies. Each has an archived study design, predeclared feature selection, compact and full count tiers, DESeq2 comparison, reference verification, rights record and manifest. The site catalog has 25 objects in total. These additions test software against declared reference analyses; they do not establish biological ground truth.

## 13.0.1

This patch release brings the post-v13 documentation and site updates into an installable release. The README and website now show the Bioconda package and badges, a worked RNA-seq example, and clearer links to the package and repository. The CLI help screen includes a brief request to star the repository. Community guidance now includes a code of conduct, security policy, and pull request template. The benchmark collection, reference results, and scoring behavior are unchanged from 13.0.0.

## 13.0.0

The 12 biological bulk RNA-seq objects can now be exported as one checked input pack or as selected studies. Each case contains an integer count matrix, a sample sheet retaining the recorded design fields, the declared target-versus-reference contrast, source and rights details, limitations and file hashes. Compact and full tiers are available. `rnaseq verify-pack` checks the export against the installed collection; expected results are not copied into the pack.

`rnaseq check-design` checks a matrix, sample sheet and contrast file together, including unique IDs, count values, replicate counts, blocking variables, design rank and residual degrees of freedom. An optional benchmark ID also checks the archived sample annotations and contrast. It reports structure and identifiability, not whether a biological analysis is valid.

`rnaseq normalize-effects` accepts common DESeq2, edgeR and limma CSV or TSV result tables, including an unnamed first gene-ID column and missing effects. Ambiguous headers, duplicate IDs and infinite effects fail. `rnaseq score-effects` compares a native result file directly with a named benchmark, without requiring a benchmark ID in its filename. Contrast direction is never guessed; users can explicitly request `--reverse-sign`. These comparisons retain the existing full-source DESeq2 reference and thresholds.

## 12.0.0

`omicsbench rnaseq check-counts ID FILE` checks a feature-by-sample integer matrix against a declared compact or full RNA-seq tier. It aligns rows and columns by gene and sample ID, so harmless ordering changes pass. The report shows missing and extra IDs, changed cells, affected genes and samples, bounded examples and sample totals computed over shared genes. Exact agreement is required for a pass; this is a data-transfer check, not a biological performance score.

`omicsbench rnaseq verify-export ID DIRECTORY` checks the three-file export created in version 11. It verifies the declared file sizes and SHA-256 hashes, source details, dimensions, sample metadata and order, and exact count agreement. Both checks are also available from a `Benchmark` object in Python. They work from an installed wheel without a checkout or network connection. Existing benchmark data and thresholds are unchanged.

## 11.0.0

The 12 validated biological bulk RNA-seq objects can now be loaded directly from Python with `Collection().get(ID).rnaseq()`. The returned object contains a read-only feature-by-sample integer matrix, ordered gene and sample IDs, matching sample metadata, source attribution and limitations. Choose `"full"` to load the complete matrix for the selected samples instead of the default compact tier. The loader checks the declared file size and SHA-256 digest, then refuses a count matrix whose columns differ from the manifest sample order.

`omicsbench rnaseq export ID DIRECTORY` writes `counts.tsv`, `samples.tsv` and `export.json` for use in R, Python or other analysis tools. The export includes source details and SHA-256 hashes for the two tables, preserves existing directories and leaves no partial output when a check fails. `--tier full` exports the full matrix. This is an access and interoperability feature; it does not add new biological validation or change the benchmark thresholds.

## 10.0.0

`omicsbench suite discover WORKSPACE` checks a prepared workspace for pipeline result files before scoring. It finds supported result formats by benchmark ID in a filename or parent directory, checks required table headers, and reports missing or ambiguous files. Exact `--result` and `--column` mappings handle different pipeline layouts. With `--write`, it creates a hash-locked `results.json` only when every selected case is ready; an existing index is protected unless `--force` is given.

Discovery works across the six comparable assay families, including gzip-compressed tables. It checks routing and table shape, then leaves scientific scoring to `suite grade`. The workspace and result index remain local and can be used from an installed wheel without a repository checkout.

A public `Collection` Python API now covers catalog queries, benchmark metadata, checksum-verified file access, validation, workspace preparation, result discovery, grading and evaluation. This allows notebooks and Python pipelines to use the installed collection without invoking the CLI.

## 9.0.0

Version 9 adds a workspace for testing a pipeline's own outputs. `omicsbench suite prepare` copies only declared distributable inputs for selected benchmarks, checks every source file, and records the expected result filename, columns, sample design, citation, rights and limitations in `workspace.json`. The workspace does not copy expected answers. Those answers remain available in the installed collection, so this is a convenient test setup rather than a blinded challenge.

`omicsbench suite verify-workspace` detects changed, missing or extra input files and checks each case against the installed benchmark manifest. After results are placed in the workspace, `omicsbench suite grade` scores exactly the selected cases and writes JSON, HTML, CSV and JUnit reports plus a verifiable evidence ZIP. It keeps failed cases visible and preserves earlier reports unless `--force` is supplied. Native result paths and headers can still be indexed with `suite index` before grading.

## 8.0.0

Version 8 adds `sequence-007`, a deterministic paired-read assignment benchmark with three project-local mock reference codes, 36 uniquely assignable pairs, six shared-reference pairs and six absent-reference pairs. All 48 pairs have declared read-level truth. Rebuilding the fixture reproduces its FASTQ, FASTA, truth and manifest bytes.

`omicsbench taxon compare` accepts canonical TSV and Kraken 2's five-column per-read format, including gzip-compressed files. It checks duplicate and missing IDs, scores per-code precision, recall and F1, and reports overall accuracy, coverage, macro F1, classified precision and recall, and unclassified recall. `omicsbench taxon classify` provides a deliberately narrow exact-match example for mock references. It does not claim biological taxonomic profiling performance.

Read-level taxonomy now participates in result manifests, unified evaluation, policy gates, regression tracking, method matrices, CSV and HTML reports, and evidence crates. The first-run demo includes a sixth assay and marks its self-comparison scope in the JSON and HTML reports.

## 7.0.0

Version 7 makes the collection easier to evaluate before adopting it. `omicsbench demo OUTPUT_DIRECTORY` copies five bundled reference result sets, indexes their hashes, scores bulk RNA-seq effects, single-cell labels, genomic peaks, DNA variants and peptides, then writes JSON and HTML reports plus a verifiable evidence ZIP. The command works from the installed wheel without a checkout or network connection. Because it compares reference answers with their own truth sets, it is a workflow example rather than a claim about method accuracy.

A public project site provides a searchable catalog of all 20 benchmark objects, direct links to the dataset manifests, a short installation path and links to the package, repository and archived releases. The catalog is built from the same checked collection data used by the repository and deployed from `main`.

## 6.0.0

Version 6 adds a deterministic genomic peak-calling benchmark for ATAC-seq, ChIP-seq, CUT&RUN and CUT&Tag software. `interval-001` contains a compact bedGraph signal track, two declared synthetic chromosome sizes and 12 narrowPeak truth intervals spanning narrow, broad, close-doublet and chromosome-edge cases. The closed-form builder reproduces every byte.

The `interval qc` command validates BED3, BED6 and narrowPeak files, including gzip-compressed input. It enforces a consistent field count, zero-based half-open positive intervals, chromosome bounds, BED scores and strands, and narrowPeak summit and signal fields. Its report includes peak count, contigs, raw and union span, overlap count, width distribution and input order.

The `interval compare` command applies a declared 50% reciprocal-overlap rule and reports interval precision, recall and F1. It separately measures unioned base-pair precision, recall and F1 so broad calls cannot hide behind a single interval match. Summit distance is reported when both truth and submitted narrowPeak records provide summits.

Genomic interval results now participate in unified evaluation, method matrices, hash-locked result manifests, policy gates, regression checks, offline reports and RO-Crate evidence packages. Continuous integration rebuilds the fixture and exercises the complete five-assay evaluation path from the installed wheel.

## 5.0.0

Version 5 adds a deterministic single-cell RNA-seq benchmark. `singlecell-001` uses the standard feature-barcode layout: an integer coordinate Matrix Market file, ordered barcodes, three-column features and cell-level truth. Its 90 cells cross three synthetic states with two batches. The generator uses a closed-form count model, and a rebuild reproduces every byte.

The `cell qc` command validates sparse coordinates and companion dimensions before reporting library totals, detected features per cell, zero-count cells and mitochondrial count fraction. It reads plain or gzip-compressed files without converting the matrix to a dense array.

The `cell compare` command scores cluster assignments using adjusted Rand index, normalized mutual information, purity and cell coverage. Cluster names are label-invariant. Missing cells, unexpected cells and missed thresholds fail explicitly. The benchmark is scoped to recovery of a known synthetic partition and makes no claim about biological annotation, integration or trajectory inference.

Single-cell results now participate in unified evaluation, multi-method matrices, hash-locked result manifests, native column mappings, policy gates, regression checks, run fingerprints, offline reports and RO-Crate evidence packages.

## 4.1.0

Result manifests let an evaluation use the files produced by an existing pipeline without renaming or flattening them. `omicsbench suite index` maps benchmark IDs to relative paths, records each SHA-256 digest and writes a strict `results.json` contract. Evaluation rejects an altered, missing, duplicated, unsafe or incompatible input before scientific scoring begins.

Manifest entries can map native differential-expression headers to `gene_id` and `log2_fold_change`, or native peptide headers to `protein_id`, `peptide` and the optional `q_value`. VCF fields remain governed by the VCF specification and cannot be remapped. Existing benchmark-named files continue to work without a manifest.

The effective column contract is preserved in each case and in the version 2 run fingerprint. File locations and manifest formatting do not affect identity, so the same bytes and interpretation retain the same fingerprint across directories. Evidence crates now include `results.json` and store inputs under stable benchmark-based names.

## 4.0.0

Version 4 extends unified evaluation to protein-peptide identifications. The new `sequence-006` benchmark contains three project-authored proteins, a deterministic tryptic digest and exact peptide truth. The comparator accepts TSV or compressed TSV, optionally filters an explicit q-value column, and reports peptide precision, recall and F1 alongside protein recall and covered truth residues. Its scope is deliberately limited to unmodified protein-peptide pairs; spectra, modifications, charge states, protein inference and FDR calibration remain outside the fixture.

Every unified evaluation now receives a portable SHA-256 fingerprint derived from the package version, validated method receipt, benchmark manifests and submitted result bytes. The fingerprint excludes local directory names, so identical content produces the same identity on another machine. Individual cases expose the submitted-file and benchmark-manifest hashes used to build it.

Versioned JSON gate policies can require exact benchmarks, overall and per-assay pass rates, method receipts, runtime and peak-memory ceilings, and assay- or comparator-scoped metric floors. Missing evidence fails closed. Gate results use the same JSON, Markdown, JUnit, CSV and offline HTML outputs as the other suite commands.

Trend reports combine two or more fingerprinted evaluations in chronological order. They retain each run's method receipt, resource measurements, pass rate and content identity, then show benchmark status and metric changes from the first run to the latest. The HTML report includes a script-free run and benchmark history.

## 3.0.0

Version 3 introduces a unified evaluator for bulk RNA-seq effects and small-variant calls. One run can apply the correct comparator to each selected benchmark, require every expected result, preserve assay-specific metrics and return one CI-ready status. Multi-assay matrices compare several methods without combining RNA and DNA measurements into an artificial score.

The synthetic DNA-seq object now has a user-facing VCF comparator. It accepts VCF 4.x and gzip-compressed VCF, expands multi-allelic records, accounts for filtered alleles, verifies submitted reference alleles and reports exact-allele precision, recall, F1, true positives, false positives and false negatives. Its stated scope is single-nucleotide substitutions; it does not claim haplotype-aware or genotype-aware comparison.

An optional `method.json` receipt records a tool name and version together with its command, container, source revision, parameters, runtime, memory and thread count. These details stay attached to evaluation and leaderboard reports.

HTML reports have been rebuilt as responsive, self-contained dashboards with summary cards, status charts, method rankings, assay breakdowns, a method-by-benchmark coverage matrix and compact case metrics. CSV, Markdown, JUnit and regression reports now carry the DNA metrics as well as the existing RNA measures.

Evaluation evidence can be written as a deterministic ZIP. Each crate contains normalized JSON, CSV and HTML reports, the exact submitted result files, optional method receipts, SHA-256 checksums and RO-Crate 1.3 metadata. Verification checks safe paths, the complete checksum inventory, every member digest, the report contract and the RO-Crate root entities without extracting the archive.

## 2.2.0

Benchmark matrices compare two or more analysis methods or parameter sets against the same RNA-seq selection. Results include every method and benchmark case, per-method pass rates and mean preservation metrics, and a deterministic leaderboard without hiding failed or missing inputs.

Regression gates compare an accepted JSON suite report with a candidate report. They fail on new benchmark failures, missing baseline cases or decreases in effect-rank correlation, top-gene overlap, sign agreement and gene coverage beyond a declared tolerance.

Suite commands can now write flat CSV and self-contained HTML alongside JSON, Markdown and JUnit XML. HTML reports contain no external scripts or network dependencies.

Portable bundles package selected benchmarks, their complete declared file inventories and licence material into deterministic ZIP archives. Verification checks safe paths, exact inventory membership, byte counts, SHA-256 digests and embedded dataset manifests without extracting the archive.

## 2.1.0

Benchmark suites can now validate several objects in one run or compare a directory of differential-expression outputs across the biological collection. Exact IDs and assay filters make the selection explicit, missing comparison files fail closed, and a problem in one object does not prevent the remaining cases from running.

Suite results are printed as JSON and can also be written as full JSON, a compact Markdown table or JUnit XML for continuous integration. Reports are written atomically, existing files are protected by default, and exit status 2 distinguishes completed benchmark failures from invalid command input.

## 2.0.0

OpenOmicsBench now handles DNA, RNA and protein sequences in FASTA and FASTQ files, including gzip-compressed input and output. The new command suite provides strict validation, combined QC, length and composition statistics, positional quality, adapter scans, trimming, filtering, deterministic sampling, deduplication, paired-read checks, interleaving, extraction, reverse complements, transcription, translation, ORF discovery, IUPAC motif searches, k-mer counts and deterministic sequence sketches.

Five synthetic sequence benchmarks cover DNA FASTA, RNA FASTA, protein FASTA, paired FASTQ and a miniature DNA-seq truth set. The DNA-seq object includes a reference, 20 read pairs and three known SNVs; validation checks the truth alleles against the reference and confirms alternate-allele support in the reads. Each object has a version 2 manifest, exact hashes, an expected summary profile and a deterministic rebuild. The 12 biological bulk RNA-seq objects and their version 1 evidence remain unchanged.

Protein FASTA inputs can now be summarized by amino-acid composition, average molecular weight, hydropathy, charge, estimated isoelectric point, aromatic fraction and extinction coefficient. Deterministic digestion supports trypsin, Lys-C, Arg-C and chymotrypsin with missed-cleavage and peptide-length controls.

Fourteen assay profiles cover short-read, long-read, reference and protein inputs. Each profile states the expected inputs, the checks available locally and the point where a reference-aware or database-backed workflow becomes necessary. The plan command returns executable local validation and preprocessing steps.

All file-writing sequence commands protect existing outputs unless replacement is explicitly requested. Reports use stable JSON, sampling is seed-controlled and similarity sketches record their algorithm and parameters.

## 1.1.0

OpenOmicsBench can now compare a CSV or TSV table of gene-level log2 fold changes with the full-source DESeq2 reference for any biological object. The report records effect-rank correlation, top-gene overlap, sign agreement, gene coverage, missing and unexpected identifiers, the declared thresholds and a pass or fail decision suitable for automated tests.

Finite DESeq2 reference effects are bundled as deterministic compressed tables. Their source outputs are checked against the existing evidence hashes before packaging. The synthetic fixture remains available for infrastructure tests but is not presented as a DESeq2 comparison reference.

## 1.0.4

Cache verification now rejects completion receipts that name a dataset tier which is not declared by the current manifest. This keeps verification fail-closed when local cache metadata is altered or stale.

## 1.0.3

Version 1.0.3 is the first PyPI release. The publishing workflow now fetches the complete tag history needed to certify the frozen version 1 release before upload.

## 1.0.2

Version 1.0.2 retains the complete bundled collection from 1.0.1 and makes the synthetic fixture rebuild test portable across supported operating systems and Python environments. Its release tag was not uploaded to PyPI because the publishing checkout lacked the historical v1.0.0 tag required by certification.

## 1.0.1

OpenOmicsBench gained standard Python source and wheel distributions. The wheel contains the complete version 1 collection, so discovery, inspection, retrieval and validation work from any directory without a repository checkout. The command still accepts `--root` and `OMICSBENCH_ROOT` for local or extended collections.

## 1.0.0

Version 1 introduces 12 compact bulk RNA-seq benchmark objects from seven Expression Atlas studies. The collection covers human, mouse and Arabidopsis data across balanced knockouts, RNA interference, paired tumour samples, blocked factorial comparisons, an imbalanced disease design and genotype-specific strata.

Each object includes an integer pocket matrix, the matching full selected-sample matrix, ordered sample metadata, reference and rights records, a transformation record and exact expected results. Pocket sizes were selected from fixed candidate grids as the smallest size meeting four predeclared preservation thresholds. A second DESeq2 comparison under R 4.5.3 and DESeq2 1.50.2 confirms every selected pocket against its full source matrix.

Reference checks use official Ensembl annotation files and require every selected gene identifier to resolve. E-MTAB-7126 is excluded because its current matrix does not match the annotation stated by the source, and E-MTAB-5477 is excluded because no tested pocket met all thresholds. Their rejection evidence remains in the repository.

The command line can list, inspect, retrieve, validate and report provenance without requiring users to read source code. Validation checks declared files and hashes, exact counts, sample order, design structure, reference status and the four quantitative metrics. Forty-five tests cover normal use and failures such as corrupt transfers, duplicate identifiers, mismatched sample order, confounding and paired-read errors.

A generated JSON and TSV catalog provides the complete machine-readable collection summary. The black-and-white fidelity figure reads the same evidence and shows all objects against their thresholds. Continuous integration rebuilds the fixture, catalog and figure, checks generated drift, validates every registered object, audits sample and prose overlap, and runs the v1 preflight.

Source licences, provider credit and project ownership are separate. Redistributed Expression Atlas material remains under CC BY 4.0 with provider attribution. OpenOmicsBench code is Apache-2.0. Vivaan Patni is the release author on Zenodo, and GitHub development is attributed to `vxxqv`.

Further releases can add read-level objects, more assay types and broader external platform testing without changing the v1 evidence or tag.

The archived version 1.0.0 release is available at https://doi.org/10.5281/zenodo.22679414.
