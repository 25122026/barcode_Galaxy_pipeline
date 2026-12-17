# A375 Run1 −top1 correlation analysis

R workflow for replicate correlation matrices, Fisher-transformed group mean
correlations, and seven scatterplot matrices. This refactors `All figure A375(1).R`
with shared functions and one configuration section. Comments and diagnostic
messages are in English, and colour legends are titled **Correlation**.

## Project structure and execution

```text
A375_Run1_top1/
  README.md
  a375_run1_top1_figures.R
  data/                       # Input CSV files; not included.
  results/                    # Created by the script.
```

Run the script from this project folder. Paths are relative to the R working
directory, not to the location of the script. Change `input_dir` and `output_dir`
at the top if necessary. Install the three direct dependencies in R if needed:

```r
install.packages(c("ggplot2", "GGally", "readr"))
```

From a terminal opened in the project folder:

```sh
Rscript a375_run1_top1_figures.R
```

Alternatively, in R/RStudio with that folder as the working directory:

```r
source("a375_run1_top1_figures.R")
```

Packages are checked but are not installed automatically. Re-running the script
overwrites outputs with the same names. R and loaded package versions are saved
in `results/sessionInfo.txt` after a successful run.

## Input files

Place the following nine files in `data/`. Filenames are case-sensitive on some
systems. All CSV files use semicolons and decimal commas.

| Filename | Purpose |
| --- | --- |
| `A375 Run1 -top1 norm.csv` | Overall replicate correlation matrix. |
| `A375 Run1 -top1 norm_group.csv` | Grouped data for Fisher averaging. |
| `A375 Run1 -top1 norm_one rep.csv` | Combined scatterplot matrix. |
| `A375 Run1 -top1 norm_ctr.csv` | Ctr scatterplot matrix. |
| `A375 Run1 -top1 norm_cla.csv` | Cla scatterplot matrix. |
| `A375 Run1 -top1 norm_dab.csv` | Dab scatterplot matrix. |
| `A375 Run1 -top1 norm_tram.csv` | Tram scatterplot matrix. |
| `A375 Run1 -top1 norm_dt.csv` | DT scatterplot matrix. |
| `A375 Run1 -top1 norm_cis.csv` | Cis scatterplot matrix. |

All files except the grouped file have a header. Their first column contains
barcode identifiers and is excluded from correlations. Remaining columns contain
numeric measurements, with one column per sample/replicate and one row per
barcode. At least two data rows and two numeric sample columns are required.
Column order and the original `read.csv()` name sanitization are retained.

The grouped file has no header. Its first column contains unique row identifiers,
including rows named exactly `Condition` and `Groupe`. Remaining rows contain
biological measurements; each remaining column represents one replicate.
`Groupe` supplies group assignments. `Condition` is retained as a required
metadata label but is not used in averaging. Both metadata rows are excluded by
name before decimal-comma parsing with `readr::parse_double()`.

Empty cells and `NA` entries in the grouped file remain missing. Invalid numeric
text, infinite measurements, and missing/empty group assignments cause explicit
errors. The script does not sort or normalize measurements, merge replicates,
or remove additional barcodes. The “−top1” filtering and normalization are
**upstream preprocessing**, not operations performed here. Their exact rules
must be documented separately; filenames alone do not establish the procedure.

## Outputs and configurable plotting jobs

PNG files retain their original names and are square at 600 dpi:

| Output filename | Width and height | Scatterplot x/y range |
| --- | --- | --- |
| `All rep correlation matrix.png` | 20 cm | Not applicable |
| `Circle correlation matrix.png` | 10 cm | Not applicable |
| `Matrix + Distribution circle.png` | 13 cm | 0–20,000 |
| `Matrix + Distribution Ctr.png` | 15 cm | 0–10,000 |
| `Matrix + Distribution Cla.png` | 15 cm | 0–15,000 |
| `Matrix + Distribution dab.png` | 15 cm | 0–16,000 |
| `Matrix + Distribution tram.png` | 15 cm | 0–40,000 |
| `Matrix + Distribution dt.png` | 15 cm | 0–40,000 |
| `Matrix + Distribution cis.png` | 15 cm | 0–40,000 |

Additional outputs are `Correlation_moyenne_par_condition.csv` (semicolons,
decimal commas, group names in rows/columns) and `sessionInfo.txt`.

Each row in `pair_jobs` specifies an input/output filename, figure width,
upper-panel circle size, axis maximum, and missing-value policy. Add one entry
to each vector in that table to process another file. The shared functions and
loop do not need to be duplicated. Heights equal widths. `axis_divisor <- 1000`
divides displayed tick labels only; the original measurements are used in
correlations. No manual tick positions are imposed.

## Preserved analysis conventions

All correlations are Pearson correlations between columns. Group means use
`tanh(mean(atanh(r)))`: transform correlations, average without weighting, and
transform back to the correlation scale. This is a descriptive average, not
a statistical significance test or confidence interval.

As in the supplied script, correlations at or beyond ±1 are set to `NA` before
Fisher transformation. This excludes the diagonal and any exact perfect
correlations between distinct replicates. Missing transformed values are omitted
within each block; blocks with no usable values remain `NA`. Within-group blocks
include both triangles. Duplicating symmetric values does not change their
mean. Group order follows first appearance in the `Groupe` row.

Missing-value policies are preserved explicitly:

| Component | `cor()` argument `use` |
| --- | --- |
| Overall replicate matrix | `everything` |
| Replicate correlations before Fisher averaging | `everything` |
| Upper panels for `one rep` | `pairwise.complete.obs` |
| Upper panels for Ctr, Cla, Dab, Tram, DT, and Cis | `everything` |
| All lower scatterplot panels | `pairwise.complete.obs` |

With `everything`, a missing value in either column makes the pair's correlation
undefined. With `pairwise.complete.obs`, only complete rows for that pair are
used. Upper and lower panels can therefore disagree when treatment files
contain missing values. Any harmonization should follow the analysis protocol.

The shared colour scale is fixed at `[0.81, 1]`, as originally specified; it is
not calculated from the observed minimum. Correlations below 0.81 use the
missing/out-of-range colour rather than a colour encoding their actual value.
Check that this range is appropriate before publication.

Overall/grouped matrix circle sizes are 7 and 8.5, respectively. Upper scatterplot
circles use size 18 for `one rep` and 15 for the treatment files. Outlines remain
disabled (`stroke = 0`). Solid separators occur every four columns/rows in the
overall matrix and assume the input is already in the intended order. For four
or fewer sample columns, no separators are drawn.

Scatterplot limits retain `scale_*_continuous(limits = ...)` behaviour: points
outside the configured range are omitted from the display. Correlations are
computed before this display filtering and still include those observations,
subject to the chosen missing-value policy. “Matrix + Distribution” figures
contain raw-data scatterplots and correlation circles, with blank diagonal
panels. They do not show distributions or Fisher group means. Panel legends
remain hidden in these figures; adding the title “Correlation” does not enable
new legends.

## Simplifications and validation

- The main CSV is imported once and its replicate correlations computed once,
  replacing the repeated initial import/calculation. The unused minimum printout
  is removed; the fixed colour bound remains 0.81.
- The Fisher matrix is computed once, exported, and passed directly to its plot.
  Re-importing that output and correlating it again is removed because those
  values did not contribute to any figure.
- One plotting function handles circle matrices; another handles scatterplot
  matrices, with a single loop for the seven input files.
- Unused libraries, inspection calls, variables, and commented alternatives are
  removed. Base R `as.data.frame(as.table())` replaces `reshape2::melt()`.
- Figures are exported through explicit objects instead of `last_plot()`.
  Personal paths are replaced with configurable relative directories.

Static checks cover file references, figure settings, and delimiter balance.
**The script has not been executed in R**: R and the input CSV files were
unavailable in the review environment. Numerical and visual equivalence have
not been established, and no tested package-version requirements are claimed.

Before publication, run the original and refactored scripts with identical CSVs
and package versions in separate output directories. Compare the Fisher matrix
and all nine PNG files, especially sample order, colour ranges, missing values,
and plotted limits. Archive input data or their stable access location, the
upstream outlier-selection/normalization rules, and the software versions used.
Add the chosen license and article citation when available; none is assumed here.
