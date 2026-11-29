# Assess abundance tables

Use `omicsbench taxon assess` to compare two abundance tables for the same sample by rank.
Supply a reference with the expected composition and a prediction with the observed composition.
The result quantifies agreement with the reference you supply.

The [browser demo](https://vxxqv.github.io/openomicsbench/abundance.html) uses the
same scorer and lets you switch between four examples. The examples use one
reference with fictional identifiers to show exact agreement, shifted proportions,
a missing label, and a fully unclassified prediction. Download both tables and
their JSON report to reproduce each comparison.

## Run the example

From a checkout that includes this command, install OpenOmicsBench and run the
included example with fictional identifiers and weights.

```sh
python -m pip install -e .
omicsbench taxon assess examples/taxonomy-abundance/reference.tsv examples/taxonomy-abundance/prediction.tsv
```

At species rank, both tables contain the same two classified identifiers, so F1
is 1. Their classified compositions are 80% and 20% in the reference and 20%
and 80% in the prediction, giving a Bray-Curtis dissimilarity of 0.6. The
reported unclassified fractions are 0.2 and 0.5, respectively. At genus rank,
one identifier matches, one is missing, and one is present only in the prediction,
giving an F1 of 0.5.

## Input format

Use a UTF-8 tab-separated table with `rank`, `taxon_id`, and `abundance`
columns. Each file can use counts, fractions, or percentages. Use consistent
units within each rank. Each identifier must appear at most once per rank.
Weights must be finite and nonnegative. Plain and gzip-compressed tables are
supported.

Use the same identifier system in both tables. Use `0` or `unclassified` for
an explicitly supplied unclassified weight at a rank. An explicit zero records
a known zero only if the overall weight at that rank is positive.

Supported ranks are domain, kingdom, phylum, class, order, family, genus, and
species. Their one-letter codes are accepted, and `superkingdom` is treated as
an alias for domain. By default, every reference rank must appear in the
prediction. To select a subset, pass `--rank` once per desired rank. Supply
explicit rows at each assessed rank. The command compares identifiers as given
and has no hierarchy for deriving rows at other ranks.

For an existing Bracken abundance table, add `--prediction-format bracken`.
The prediction is read from `taxonomy_lvl`, `taxonomy_id`, and `new_est_reads`.
Keep the reference in the standard three-column format. [Bracken table definition](https://github.com/jenniferlu717/Bracken/blob/master/src/est_abundance.py)

## Read the JSON report

- **Presence** counts the overlap of identifiers with positive classified weight.
  Precision is undefined when the prediction has no positive classified weight,
  and recall is undefined when the reference has none. F1 is undefined when
  neither table has positive classified weight.
- **Composition** normalizes the classified weights in each file to sum to 1
  within each rank and compares the union of their identifiers. The L1 distance
  sums absolute differences, and the Bray-Curtis dissimilarity is half that sum.
  The report lists up to 20 differences, largest absolute difference first,
  using prediction minus reference. Change this limit with `--detail-limit`.
  Composition is undefined when either table has no positive classified weight.
- **Unclassified fraction** divides the explicit unclassified weight by the sum
  of all weights at that rank in the same file. It is undefined if the row was
  omitted or the rank has zero total weight. A standard Bracken table typically
  omits the unclassified row.

Undefined values are represented as JSON `null`. Presence and composition
follow the distinction between taxon recovery and abundance agreement in profile
evaluation. [OPAL reference paper](https://link.springer.com/article/10.1186/s13059-019-1646-y)
