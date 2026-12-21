# difconsensus

Calibrating multi-method consensus rules for differential item functioning (DIF).

Applied DIF studies often call an item biased when several methods agree
(e.g., Mantel–Haenszel, Lord's chi-square and Raju's unsigned area all flag it).
These methods are computed from the same responses, so their decisions are
dependent, and their nominal error rates may not hold in small samples. The
Type I error and power of a "k of m methods agree" rule are therefore unknown.

`difconsensus` screens items with the three methods and then calibrates every
single-method and consensus rule *for the observed design* by parametric
bootstrap from the fitted no-DIF two-group 2PL model.

## Installation

```r
# install.packages("remotes")
remotes::install_github("USERNAME/difconsensus")
```

## Usage

```r
library(difconsensus)
X <- dif_example[, 1:15]; group <- dif_example$group   # synthetic example data
scr <- dif_screen(X, group)                      # MH, Lord, Raju; Holm within method
cal <- consensus_calibrate(X, group, B = 1000, cores = 2, seed = 1)
cal                                              # false-flag rates, dependence, p-values
summary(cal)                                     # item table
consensus_power(cal, "I10", delta = c(.25, .5, .75, 1, 1.25, 1.5))
```

`group` is coded 0 = reference, 1 = focal. Linking for Lord and Raju is
`"mean-sigma"` (as in difR) or `"stocking-lord"`.

Requires R (>= 4.1); no compiled code and no dependencies beyond base R.
Scripts that reproduce the analyses in the accompanying article are in
`inst/scripts/`.

## Citation

Nurrahman, A., Sukirno, Muhson, A., & Retnawati, H. (2026). difconsensus: An R package for calibrating multi-method consensus rules in DIF screening. Manuscript submitted to *Applied Psychological Measurement*.

## License

GPL (>= 3). See `LICENSE.md`.

## Data

`dif_example` is **synthetic** (simulated, not real): 451 examinees, 15 items,
one item (I10) with 0.8 logits of uniform DIF. Its design mimics the financial
literacy test analysed in the article. The real responses are not distributed
with the package; they are available from the corresponding author on
reasonable request. The scripts in `inst/scripts/` reproduce the article's
results once the real data file is placed at `data/data_UAS_DIF.csv`.
