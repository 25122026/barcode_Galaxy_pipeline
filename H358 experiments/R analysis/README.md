# H358 correlation analysis

R workflow for generating replicate correlation matrices, Fisher-transformed
group mean correlations, and scatterplot matrices for the H358 datasets.
This is a refactored version of `All figure H358.R` with shared functions,
one configuration section, and a loop over the treatment datasets.

## Repository layout

```text
H358/
  README.md
  h358_figures.R
  data/                    # Input CSV files; not included in this package.
  results/                 # Created by the script.
```

Run the script with the repository root as the R working directory. Paths are
relative to that directory, not to the script's location. Edit `input_dir` and
`output_dir` at the top of the script if your folder structure differs.

## Requirements

An R installation with the following direct dependencies:

```r
install.packages(c("ggplot2", "GGally", "readr"))
```

The script checks for these packages but does not install them automatically.
R and package versions are recorded in `results/sessionInfo.txt` at the end of
a successful run. No tested version requirements or dependency lockfile are
provided because the workflow has not yet been run in the review environment.

## Input data

Place these seven files in `data/`. Filenames are case-sensitive on some systems.
Use semicolon-separated CSV files with decimal commas. The script does not
normalize measurements or reorder rows, columns, or groups.

| Filename | Purpose |
| --- | --- |
| `H358 cells_run180626_mc_all wo ctr new order.csv` | Overall replicate correlation matrix. |
| `H358 cells_run180626_mc_all wo ctr new order group.csv` | Correlation averaging by group after Fisher transformation. |
| `H358 cells_run180626_mc_all wo ctr new order one rep.csv` | Combined scatterplot matrix. |
| `H358 cells_run180626_mc_ctr.csv` | Ctr scatterplot matrix. |
| `H358 cells_run180626_mc_darax.csv` | Darax scatterplot matrix. |
| `H358 cells_run180626_mc_tram.csv` | Tram scatterplot matrix. |
| `H358 cells_run180626_mc_soto.csv` | Soto scatterplot matrix. |

### Standard barcode files

All files except the grouped file must have a header row. Their first column
contains barcode identifiers and is excluded from the calculations. The remaining
columns contain numeric measurements, with one column per sample or replicate.
At least two data rows and two numeric columns are required.

### Grouped file

`H358 cells_run180626_mc_all wo ctr new order group.csv` has **no header row**. The first column contains
unique row identifiers. Two rows must be named exactly `Condition` and `Groupe`;
each remaining row contains biological measurements. Each column after the
identifier column represents one replicate.

The `Groupe` row supplies the group assignment for each replicate. The two
metadata rows are excluded by name before numeric conversion. The `Condition`
row is required for compatibility with the original file format but is not used
in the group averages. Keep these metadata names unchanged even though the
documentation is in English.

Measurements are parsed with `readr::parse_double()` using a decimal-comma locale,
as in the supplied script. Empty cells and `NA` entries are treated as missing.
Invalid numeric cells now stop execution instead of allowing parsing failures
to propagate as missing values. Infinite values and empty group assignments
also cause explicit errors.

## Run the analysis

From a terminal opened in the repository root:

```sh
Rscript h358_figures.R
```

Or from R/RStudio with the repository root as the working directory:

```r
source("h358_figures.R")
```

The script checks that all required input files exist, creates `results/`,
and writes the outputs listed below. Re-running it overwrites files with the
same names. PNG files are square and exported at 600 dpi.

## Outputs and configuration

| Output filename | Width and height | Scatterplot axis range |
| --- | --- | --- |
| `All rep correlation matrix.png` | 20 cm | Not applicable |
| `Circle correlation matrix wo ctr.png` | 10 cm | Not applicable |
| `Matrix + Distribution circle wo ctr.png` | 13 cm | 0–21,000 |
| `Matrix + Distribution Ctr.png` | 15 cm | 0–20,000 |
| `Matrix + Distribution Darax.png` | 15 cm | 0–15,000 |
| `Matrix + Distribution Tram.png` | 15 cm | 0–25,000 |
| `Matrix + Distribution Soto.png` | 15 cm | 0–25,000 |

The script also exports `Correlation_moyenne_par_condition wo ctr.csv`, using
semicolons and decimal commas, and `sessionInfo.txt`.

The five scatterplot jobs are defined in `pair_jobs`. Each row specifies the
input filename, output filename, figure width, circle size, upper axis bound, and upper-panel
missing-value policy. To add another dataset, extend the corresponding vectors
in that configuration table by one entry each; no new plotting function or loop
is needed. Axis limits apply to both x and y.

Key settings at the top of the script:

| Setting | Default | Meaning |
| --- | --- | --- |
| `input_dir` | `"data"` | Input directory relative to the working directory. |
| `output_dir` | `"results"` | Output directory relative to the working directory. |
| `colour_limits` | `c(0.8, 1)` | Fixed shared correlation colour scale. |
| `axis_divisor` | `1000` | Divisor applied to displayed axis labels only. |
| `dpi` | `600` | PNG export resolution. |

## Analysis and plotting conventions

### Pearson correlations and Fisher averaging

All correlations are Pearson correlations between columns. Group averages use
`tanh(mean(atanh(r)))`: correlations are transformed, averaged without weighting,
then transformed back to the correlation scale. This is a descriptive summary,
not a significance test or a confidence interval.

As in the original script, correlations at or beyond ±1 are set to `NA` before
the Fisher transformation. This excludes the diagonal and any exact perfect
correlations between distinct replicates. Within-group blocks include both
triangles; duplicating symmetric values does not change their mean. Missing
transformed values are omitted when averaging a block. A block with no usable
values remains `NA`. Group order follows first appearance in `Groupe`.

### Missing values

The original policies are preserved explicitly:

| Component | `cor()` argument `use` |
| --- | --- |
| Overall replicate matrix | `everything` |
| Replicate correlations before Fisher averaging | `everything` |
| Upper panels for `one rep` | `pairwise.complete.obs` |
| Upper panels for Ctr, Darax, Tram, and Soto | `everything` |
| All lower scatterplot panels | `pairwise.complete.obs` |

With `everything`, missing values in either column make that pair's correlation
missing. With `pairwise.complete.obs`, only rows complete for that pair are used.
Upper and lower panels can therefore disagree in the presence of missing values
in the four individual treatment files. Any harmonization of these policies
should follow the study's analysis protocol.

### Figure interpretation

- The overall and grouped correlation matrices use constant circle sizes of
  6.5 and 8, respectively. Upper scatterplot panels use circle sizes of 18
  for `one rep` and 15 for the individual treatment files.
  Circle outlines are disabled (`stroke = 0`), as in the supplied script.
- Overall-matrix separators are solid lines placed every four columns/rows.
  Their interpretation depends on the existing order of the input columns.
- The colour scale remains fixed at `[0.8, 1]`. Correlations below 0.8 use the scale's
  missing/out-of-range colour rather than a colour indicating their actual value.
  Check that this range is appropriate for all datasets before publication.
- Scatterplot axis labels are divided by 1,000 for display. The measurements
  used for the correlations are unchanged.
- Axis limits retain the original `scale_*_continuous(limits = ...)` behaviour:
  points outside the configured range are omitted from the plotted panels.
  Correlations are calculated before this display filtering and still include
  those observations, subject to the selected missing-value policy.
- “Matrix + Distribution” filenames are retained for compatibility. These
  figures contain correlations and raw-data scatterplots, with blank diagonal
  panels. They do not show density distributions or Fisher group means.

## Refactoring notes

Unused packages, duplicate imports, exploratory inspection calls, and repeated
panel definitions have been removed. `reshape2::melt()` is replaced with the
base R equivalent `as.data.frame(as.table())`. Plot exports use explicit plot
objects rather than `last_plot()`.

The initial import of `H358 cells_run180626_mc.csv` was removed: it only
printed the minimum correlation, after which the original script assigned
`cor_min_e <- 0.8`. That file is therefore no longer required. The fixed
lower bound of 0.8 is retained.

Re-importing the exported Fisher matrix and calculating its correlation were
also removed: those values were not used by any output figure. The combined
scatterplot matrix uses `H358 cells_run180626_mc_all wo ctr new order one rep.csv`, as in the original.
The Fisher mean matrix is calculated once and used directly for its circle plot.

The personal Windows working-directory path has been replaced with configurable
relative paths. Input filenames, output filenames, colour palette, dimensions,
axis ranges, and analysis conventions have been retained. Additional validation
makes malformed inputs fail explicitly.

## Validation status and publication

Static checks cover file references, the output list, delimiter balance, and
the preserved per-dataset plotting settings. **The refactored script has not
been executed in R**, because R and the input CSV files were unavailable in the
review environment. Numerical and visual equivalence has not been established.

Before using the outputs in an article, run the original and refactored scripts
with the same data and package versions in separate output directories. Compare
the Fisher mean matrix and all seven PNG files, including column order, colour
scales, missing values, and observations outside the plotting limits.

For a reproducible publication, include the input data or a stable access
location, document units and upstream barcode normalization/filtering, and
archive the R/package versions actually used. Add the project's license and
article citation when these have been chosen. No data accession, license,
article reference, or tested software version is assumed in this package.
