---
title: Outputs and diagnostics
---

# Outputs and diagnostics

The input checks (`data/input_checks.csv`) are described in the [README](https://github.com/ices-tools-dev/Fsquared_taf_template#input-checks). This page covers the outputs and the projection checks.

## Outputs (`output/`, `report/`)

| File | Contents |
|---|---|
| `output/refpts.csv` | Blim, Btrigger, Fp05, P(SSB < Blim) at Fp05 with its 95% Monte Carlo interval (`PBlim_at_Fp05_lower95`, `PBlim_at_Fp05_upper95`), risk 1 and risk 3 at F = 0 (`Risk1_at_F0`, `Risk3_at_F0`), Fmsy (capped and uncapped), **Fmsy range** (`Fmsy_lower`, `Fmsy_upper`: F giving >= 95% of the maximum median catch, capped at Fp05), F05 without AR, B0 and Blim/B0 (medians over iterations), number of input iterations, whether Blim varies by iteration (`Blim` is then the median) |
| `output/refpts_ices.csv` | Blim, Btrigger, Fp05, Fmsy, Fmsy range and B0, unrounded and with ICES rounding (`icesAdvice::icesRound()`) |
| `output/backcast.csv` | Backcast of the input `FLStock` over its last 20 years, with its own recruitment and either its catch or its Fbar: SSB and Fbar as ratios to the assessment (1 = identical) |
| `output/settings.csv` | Every setting in `config.R` used in the run; long vectors as `min-max (n=..)` |
| `output/fgrid.csv` | By F target: 5%, 50% and 95% quantiles of catch, SSB and realised F (pooled over iterations and `pys`), and mean P(SSB < Blim) |
| `output/projection_checks.csv` | PASS/WARN of the projection checks below |
| `output/performance_tune.csv` | All ICES statistics at Fp05 |
| `report/fgrid_summary.png` | EqSim-style catch, SSB and realised F vs F target (median, 5-95% band, Fmsy blue, Fp05 red dashed); also as `fgrid_catch.png` (with the Fmsy range), `fgrid_ssb.png`, `fgrid_freal.png` |
| `report/fgrid_pblim.png` | P(SSB < Blim) vs F target |
| `report/sr_bootstrap.png` | Observed SR pairs with the bootstrapped fits, coloured by model, with the share of iterations choosing each model |
| `report/tune_*.png` | Trajectories and trade-offs at Fp05 |
| `report/om_*.png`, `ssb_fp05.png` | Figures of the projection checks |
| `report/om_biology_*.png` | OM weights (stock, catch), maturity, M and selectivity by age: last 20 years and the future set by `conditioning_ny`/`conditioning_fun`, median, 50% and 90% intervals over iterations and 5 example iterations |
| `report/om_backcast.png` | The backcast above. The Fbar backcast tests that numbers, F and M in `run` are consistent (e.g. catches the `ss3om` M problem in [Getting run](inputs.md#getting-run-from-your-assessment)); the catch backcast also needs the assessment to fit the catch closely, which state-space models such as SAM do not, so drift there is expected. Report only, no check |
| `report/report_fsquared.md` | The tables above and the main figures in one file |

> ⚠️ **Not yet tested:** these figures and the Fmsy range have only been
> checked with the quick run of the example stock (10 iterations), not with
> a full run or another stock.

## Projection checks (proposed, beta)

> 🧪 **Proposed, not standard.** These checks are a first proposal. They are
> not established ICES diagnostics, their thresholds are provisional, and
> they only warn. Use them as prompts for a closer look, not as pass/fail
> criteria. Comments are welcome in the
> [issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues).

Written to `output/projection_checks.csv`, with figures in `report/`
(`om_f0_pblim.png`, `om_recruitment.png`, `ssb_fp05.png`). Fp05 and Fmsy
rest on two assumptions: the operating model is plausible for the stock, and
the risk and catch averaged over `pys` are long-term values estimated
precisely enough. Each check targets one of them:

| Check | Why it matters | Current rule (else `WARN`; `INFO`: value reported only) |
|---|---|---|
| **Risk without fishing**: at F = 0, risk 1 (mean annual P(SSB < Blim) over `pys`, the definition used to tune Fp05, as in EqSim) and risk 3 (largest annual P(SSB < Blim) in `pys`) | Risk reached with no fishing at all; the larger it is, the lower Fp05. Not necessarily an error (see "How to read them" below). If risk 1 at F = 0 is 5% or more, no F meets the precautionary criterion and `model.R` stops. | `INFO`: reported in % |
| **Recruitment at historical SSB** | Projected at the historical mean SSB, the SR model should give recruitment like that observed. | projected / historical median within ±20% |
| **SSB stable in `pys`**, at Fp05 | Results averaged over `pys` are meant to be long-term. If SSB is still trending, they depend on the starting stock and on `fy`. | trend in median SSB (log-linear fit) < 1% per year |
| **Tuning converged** | Numerical: the bisection found an F whose P(SSB < Blim) is 5% *in these iterations*. | \|P − 0.05\| <= `tune_tol` (0.005) |
| **Monte Carlo error** of P(SSB < Blim) at Fp05 | Sampling: the iterations are a sample of the OM, and P has an error that tuning cannot remove. The message gives the range in which the true risk likely lies (95% interval) for the iterations run. | half-width of the interval <= `mc_halfwidth` (0.01) |
| **Grid edges** | Fmsy at either end of `fg_mp` may be an artefact of the grid. | Fmsy not at an end of `fg_mp`; Fp05 <= max(`fg_mp`) |
| **Blim / B0** | **ICES guidance** (WKNEWREF 2024, revised guidelines): if Blim is below 15% of B0, the derivation of Blim should be critically reviewed. B0 is the mean SSB over `pys` at F = 0. | median Blim/B0 >= 0.15 |

`output/refpts.csv` reports risk 1 and risk 3 at F = 0 (`Risk1_at_F0`,
`Risk3_at_F0`) and the 95%
interval of P(SSB < Blim) at Fp05 (`PBlim_at_Fp05_lower95`,
`PBlim_at_Fp05_upper95`) with the reference points.

**How to read them:**

* **Risk at F = 0 is not necessarily an error.** An OM conditioned on a
  low-productivity regime (e.g. a low recruitment plateau above the
  breakpoint), or with high or strongly autocorrelated recruitment
  variability, can legitimately give risk > 0 without fishing. Report it
  with Fp05. Check Blim, `srmodels` and `sr_years` only if this is not intended.
* **Tuning and Monte Carlo error answer different questions.** With a fixed
  seed, P(SSB < Blim) is a deterministic function of F over the same
  iterations, so tuning can reach 5% ± `tune_tol` with any number of
  iterations. The SE, from the per-iteration proportion of `pys` years below
  Blim, measures how well those iterations represent the OM: the true risk
  at Fp05 lies within P ± 1.96 SE with about 95% probability. With the
  default `mc_halfwidth` (0.01) that is about 4–6%. The interval narrows
  only with the square root of the iterations: in a 100-iteration run of
  the example stock it was ± 2.4%, so ± 1% needs about 580 iterations,
  ± 0.5% about 2,300, and ± 0.1% about 58,000. The tuning tolerance
  (0.005) is kept below the sampling error.
* **All thresholds are provisional** (±20%, 1% per year, `mc_halfwidth`), except
  Blim/B0 >= 0.15, which is ICES guidance. The checks give no measure of the uncertainty of
  Fp05 itself, only of P(SSB < Blim) at Fp05.

All of these checks ran in the quick test, but only the Monte Carlo error
check has been seen to warn. The stop at F = 0 was tested with an
artificially high Blim. ⚠️ **Not yet tested:** the warnings of the other
checks in a real run.
