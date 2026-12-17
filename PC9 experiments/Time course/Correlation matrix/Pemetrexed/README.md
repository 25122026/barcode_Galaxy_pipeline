# Pemetrexed time-course correlation matrix

Standalone refactoring of `time_course_mc pem.R` for publication alongside a scientific
article. This folder is independent: it does not import code, data, or results
from the other treatment's workflow. Comments and diagnostic messages are in English.

## Folder layout

```text
Pemetrexed/
  README.md
  time_course_pemetrexed_correlation.R
  data/                       # Input CSV; not included.
  results/                    # Created by the script.
```

Run from this folder as the R working directory. Paths are relative to that
working directory, not to the location of the script. Edit `input_file` and
`output_dir` at the top of the script if needed.

## Requirements and execution

Direct dependencies: ggplot2. Install them in R if needed:

```r
install.packages("ggplot2")
```

The script checks dependencies but does not install them automatically.
From a terminal opened in this project folder:

```sh
Rscript time_course_pemetrexed_correlation.R
```

Alternatively, in R/RStudio with this folder as the working directory:

```r
source("time_course_pemetrexed_correlation.R")
```

## Input format

Place `time course_BC selected_normalized_pem.csv` in `data/`.
The input must have a header, semicolon-separated fields, and decimal points,
matching the original `read.csv(..., sep = ";")` defaults.

The first column contains barcode identifiers and is excluded from calculations.
Each remaining column contains numeric measurements for one sample, and each
row represents a barcode. At least two data rows and two numeric sample columns
are required. Input column order and the original column-name sanitization
from `read.csv()` are retained. The script does not normalize, transform, sort,
or aggregate the measurements.

Missing measurements are not imputed. Infinite values, missing input files,
and nonnumeric sample columns cause explicit errors.

## Analysis and display

Correlations are Pearson correlations **between sample columns**, explicitly
using `cor(values, method = "pearson", use = "everything")`, matching the
original default. A missing value in either column makes that pair's correlation
undefined. Constant columns also give undefined correlations. Such entries
remain missing in the exported matrix and blank in the circle plot.

Circles have a constant size of 6.5, with outlines disabled (`stroke = 0`).
Their colour represents correlation; circle size does not encode its magnitude.
The eight original palette colours, reversed y-axis order, top x axis, right
y axis, sample labels, solid separation lines, and fixed plot aspect are retained.

The colour scale retains its **automatic range** based on the plotted
correlations; no fixed `[0, 1]` limits are imposed. The default legend position
is retained. Its title is now “Correlation” instead of the previous mapped
variable name, “value”.

Both vertical and horizontal separators use `seq(4.5, n, by = 4)` with no
horizontal offset. Because the y axis is reversed, verify the positions against
the intended sample blocks before publication. Separators are not inferred
from sample metadata.

The `block_size <- 4` setting assumes that samples are already ordered in the
intended blocks. With four or fewer sample columns, the refactored script draws
no block separators instead of failing while constructing the sequence.

The two treatment workflows deliberately retain different colour-scale ranges.
The same colour need not represent the same correlation in their figures;
account for this if presenting them together.

## Outputs

| File in `results/` | Contents |
| --- | --- |
| `pem mc.png` | Original figure filename; 20 × 20 cm PNG at 600 dpi. |
| `pemetrexed_correlations.csv` | Numeric correlation matrix, with row/column sample names; semicolon-separated, decimal commas. |
| `sessionInfo.txt` | R and loaded package versions after a successful run. |

Re-running the script overwrites files of the same name. Keep the two project
folders and output directories separate when running both treatments.

## Refactoring and validation

Unused libraries, commented installation commands, inactive experiment-separator
code, and unused variables are removed. The reshaping step uses base R
`as.data.frame(as.table())` instead of `reshape2::melt()`. Circle size is set once,
and the figure is saved through an explicit object instead of `last_plot()`.
No shared helper script or cross-treatment loop is required. Numeric matrix
and software-version exports are additions for reproducibility.

**The script has not been run in R**: R and the input CSV were unavailable in
the review environment. Static checks cover filenames, analysis settings,
palette, separators, figure dimensions, and delimiter balance. Numerical and
visual equivalence have not been established.

Before publication, run the original and refactored scripts with the same data
and package versions in separate output directories. Compare numeric correlation
matrices and inspect sample order, line placement, legend orientation, colour
range, and missing values. Archive the actual data or their stable access
location, the upstream barcode normalization method, and the software versions
used. Add the chosen license and article citation when available. No tested
software version, license, or article reference is assumed here.
