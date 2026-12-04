---
title: Troubleshooting
---

# Troubleshooting

* **`data.R` stops with input check failures**: read the messages, or
  `data/input_checks.csv`. Each names the slot or setting and what to do.
* **"These packages are already loaded in this R session in a version other
  than the one the template needs"** (R's own message: "Package ... cannot
  be unloaded ... is imported by ..."): two copies of a package are
  installed (e.g. ggplotFL 2.7.2 from r-universe and 2.7.3 from GitHub or
  `boot/library`) and the other one was loaded first. Restart R with no
  restored workspace and run again. For a lasting fix, remove the older
  copy: `remove.packages("ggplotFL", lib = "<its library>")`; the error lists
  where each copy is.
* **Packages missing or older than validated**: see
  [Installation](https://github.com/ices-tools-dev/Fsquared_taf_template#installation).
* **P(SSB < Blim) > 0 with F = 0**: see the
  [projection checks](diagnostics.md#projection-checks-proposed-beta). Check first that
  Blim, `srmodels` and `sr_years` are what you intended; if they are, the
  risk may be a real property of the OM (e.g. a low-productivity regime) and
  should be reported rather than "fixed".
* **`model.R` stops with "With F = 0, P(SB<Blim) over pys is already ..."**:
  no F gives 5% risk, so Fp05 is not defined for this OM. See the previous
  point; the risk by year is saved in `model/om_f0.rda`.
* **`model.R` stops with "... lies outside the tuning range"**: the F giving
  5% risk is outside the search range. Widen it in `model_fsquared.R`
  (`tune_range`, or the range of `tune0`; with `fp05_search = "interp"`,
  extend `fg_mp`); check `output/fgrid.csv` from a
  quick run. ⚠️ Not yet tested: this message has not been triggered since the
  fix.
* **Tuning reached 5% only roughly**: with few iterations P(SSB < Blim)
  changes in steps too coarse to land within the tolerance; increase `it`.
* **Fmsy at the edge of the grid**, or `settings.grid.max` warns: raise
  `fg_max` (or set `fg_mp`) in `config.R`.
* **Different results on another computer**: compare
  `data/software.csv`, or use `taf.boot(software = TRUE)` (⚠️ not yet
  tested).

Report anything else in the [issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues); known open points are in [OPEN_ISSUES.md](https://github.com/ices-tools-dev/Fsquared_taf_template/blob/main/OPEN_ISSUES.md).
