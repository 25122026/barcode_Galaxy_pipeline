# First two experiments — correlation figures

Refactored R workflow for generating replicate correlation matrices,
Fisher-transformed group mean correlations, and scatterplot matrices.
The source was `All figure First 2 exp bis.R`. Code comments and diagnostic
messages are in English. Input data are not included.

## Project layout

```text
First_2_exp/
  README.md
  first_two_experiments_figures.R
  data/                                 # Place input CSV files here.
  results/                              # Created when the script runs.
```

Run the script with this project folder as the R working directory. The paths
in `input_dir` and `output_dir` are relative to that directory, not to the
location of the script. Change these settings at the top of the script if needed.

## Requirements and execution

Install the two direct dependencies in R if needed:

```r
install.packages(c("ggplot2", "GGally"))
```

The script checks for these packages but does not install them automatically.
From a terminal opened in the project folder, run:

```sh
Rscript first_two_experiments_figures.R
```

Alternatively, in R/RStudio with the project folder as the working directory:

```r
source("first_two_experiments_figures.R")
```

Outputs are saved to `results/`. Existing files with the same names are
overwritten. The script records R and loaded package versions in
`results/sessionInfo.txt` after a successful run. No tested version requirements
or dependency lockfile are provided because the workflow has not been run in
the review environment.

## Input files and decimal conventions

All input files are separated by semicolons. **Decimal conventions differ
between files**, as in the original script:

| Filename in `data/` | Purpose | Decimal separator |
| --- | --- | --- |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_new order_wo ctr.csv` | Overall replicate correlation matrix | Point (`.`) |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_wo ctr.csv` | Grouped data for Fisher averaging | Point (`.`) in biological measurements |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_one rep_wo ctr.csv` | Combined scatterplot matrix | Comma (`,`) |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_ctr.csv` | Ctr scatterplot matrix | Comma (`,`) |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_osi.csv` | Osi scatterplot matrix | Comma (`,`) |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_tram.csv` | Tram scatterplot matrix | Comma (`,`) |
| `first 2 exp_selected barcodes for figure_normalized_barcodes_pem.csv` | Pem scatterplot matrix | Comma (`,`) |

The grouped file is identified by its contents, even though its filename does
not contain `group`. Filenames and metadata labels are retained for compatibility.
The script does not normalize measurements or reorder rows, columns, or groups.

### Standard barcode files

All files except the grouped file have a header row. The first column contains
barcode identifiers and is excluded from correlations. Remaining columns must
contain numeric measurements, with one column per sample or replicate.
At least two rows and two numeric columns are required. The overall matrix
uses an explicit decimal point in `read_barcode_data()`; scatterplot files use
the function's decimal-comma default.

### Grouped file

The grouped file has no header. Its first column contains unique row identifiers.
Two rows must be named exactly `Condition` and `Groupe`; all other rows contain
biological measurements. Each column after the identifier column represents
one replicate. The `Groupe` row supplies the group assignment.

Metadata rows are removed by name. `Condition` is required for compatibility
with the original format but is not used in group averaging. Biological values
are converted with base R `as.numeric()`, preserving the original decimal-point
convention. A comma in a biological measurement is not automatically converted
to a point. Invalid numeric text now causes an explicit error instead of silently
propagating parsing failures as missing values. Empty cells, `NA`, and `NaN`
remain missing. Infinite values and empty group assignments also cause errors.

## Outputs and configuration

All figures are square PNG files exported at 600 dpi. Original output filenames
are retained.

| Output filename | Width and height | Scatterplot x/y range | Axis ticks |
| --- | --- | --- | --- |
| `All rep correlation matrix.png` | 20 cm | Not applicable | Not applicable |
| `Circle correlation matrix wo ctr.png` | 10 cm | Not applicable | Not applicable |
| `Matrix + Distribution circle wo ctr.png` | 13 cm | −1–14,000 | Automatic |
| `Matrix + Distribution Ctr.png` | 15 cm | 0–3,000 | Automatic |
| `Matrix + Distribution Osi.png` | 15 cm | 0–17,000 | Automatic |
| `Matrix + Distribution Tram.png` | 15 cm | 0–10,000 | Every 2,000 |
| `Matrix + Distribution Pem.png` | 15 cm | 0–10,000 | Every 2,000 |

Additional outputs are `Correlation_moyenne_par_condition wo ctr.csv`, exported
with semicolons and decimal commas, and `sessionInfo.txt`.

The `pair_jobs` configuration table supplies one row for each scatterplot figure:
input and output filenames, figure width, circle size, lower/upper axis bounds,
whether to use fixed ticks, and upper-panel missing-value handling. To add a
dataset, extend each vector in that table by one entry. The plotting functions
and loop do not need to be duplicated.

The fixed Tram/Pem tick positions remain `seq(0, 13000, by = 2000)`; positions
outside the axis limits are not displayed. Other panels use automatic ticks.
`axis_divisor <- 1000` rescales displayed tick labels only. Measurements used
for correlations are unchanged.

## Preserved analysis conventions

### Pearson correlations and Fisher means

All correlations are Pearson correlations between columns. Group means are
calculated as `tanh(mean(atanh(r)))`, with equal weight for each replicate pair.
Correlations at or beyond ±1 are set to `NA` before transformation, excluding
the diagonal and any exact perfect correlations between distinct replicates.
Missing transformed values are omitted when averaging each block. A block
without usable values remains `NA`.

Within-group blocks include both triangles. Symmetric values are identical,
so their duplication does not change the mean. Group order follows first
appearance in `Groupe`. This is a descriptive average, not a statistical
significance test or a confidence interval.

### Missing-value handling

| Component | Preserved `cor()` argument `use` |
| --- | --- |
| Overall replicate matrix | `everything` |
| Replicate correlations before Fisher averaging | `everything` |
| Upper panels for `one rep_wo ctr` | `pairwise.complete.obs` |
| Upper panels for Ctr, Osi, Tram, and Pem | `everything` |
| All lower scatterplot panels | `pairwise.complete.obs` |

With `everything`, missing values in either column make the pair's correlation
missing. With `pairwise.complete.obs`, only rows complete for that pair are used.
Upper and lower panels may therefore disagree in the presence of missing values
in the four individual treatment files. Any harmonization should follow the
study's analysis protocol.

### Figure interpretation

- The shared colour scale remains fixed at `[0, 1]`. Negative correlations use
  the scale's missing/out-of-range colour rather than a colour representing
  their actual value. Check this range before publication.
- Overall and grouped matrix circles have constant sizes of 7 and 8.5,
  respectively. Upper scatterplot circles use sizes of 18 for the combined
  file and 15 for individual treatment files. Outlines remain disabled.
- Solid separators in the overall matrix occur every four columns/rows.
  Their interpretation depends on the existing input column order.
- Scatterplot limits retain the original `scale_*_continuous(limits = ...)`
  behaviour: points outside the configured range are omitted from the displayed
  panels. Correlations are computed before this filtering and still include
  those observations, subject to the selected missing-value policy.
- “Matrix + Distribution” figures contain raw-data scatterplots and correlation
  circles, with blank diagonal panels. They do not show density distributions
  or Fisher group means.

## Refactoring notes

Repeated panel definitions are replaced by shared functions and one `for` loop
for the five scatterplot files. Unused packages, duplicate imports, exploratory
inspection calls, unused variables, and intermediate correlation matrices have
been removed. `reshape2::melt()` is replaced by
`as.data.frame(as.table())` from base R. Exports use explicit plot objects
instead of `last_plot()`.

The initial import of
`first 2 exp_selected barcodes for figure_normalized_barcodes.csv` was removed:
its correlation matrix was unused and the colour minimum was independently
fixed at zero. That input is therefore no longer required.

Re-importing the exported Fisher matrix and recalculating its correlation was
also removed because those values did not feed any output figure. The combined
scatterplot still reads the `one rep_wo ctr` file. The Fisher mean matrix is
calculated once and passed directly to its circle plot.

The personal Windows path is replaced with relative paths. Input/output names,
colour palette, figure dimensions, decimal conventions, axis ranges, and manual
ticks are retained. Additional validation makes malformed inputs fail explicitly.

## Validation and publication

Static checks cover input/output references, delimiter balance, and per-dataset
plot settings. **The refactored script has not been executed in R**: R and the
input CSV files were unavailable in the review environment. Numerical and
visual equivalence has not been established.

Before publication, run the original and refactored scripts with the same data
and package versions in separate output folders. Compare the Fisher mean matrix
and all seven PNG files, particularly column order, decimal parsing, colour
scales, missing values, and points outside plotting limits.

For a reproducible repository, include the inputs or their stable access
location, document measurement units and upstream barcode normalization/filtering,
and archive the R/package versions actually used. Add the chosen project license
and article citation when available. No accession, license, article reference,
or tested software version is assumed in this package.
