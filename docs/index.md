---
title: Fsquared (F²) TAF template manual
---

# Fsquared (F²) TAF template: manual

`Fsquared` (F²) estimates the ICES fishing mortality reference points **Fp05** and **Fmsy** for an age-structured stock, from an `FLStock` holding the output of your assessment, with a shortcut management strategy evaluation of the ICES advice rule in FLR. This manual holds the depth; the **[README](https://github.com/ices-tools-dev/Fsquared_taf_template)** is the runbook (install, edit, run, verify, update). Each topic lives in one place: the README does not repeat it.

| Page | Contents |
|---|---|
| **[README](https://github.com/ices-tools-dev/Fsquared_taf_template)** | Install, project map, first run, what to edit, lags, annual update, input checks, tests |
| [Inputs](inputs.md) | Requirements for the `run` `FLStock`; getting it from SAM, a4a, SS3 |
| [Configuration](configuration.md) | Every setting in `config.R`; faster Fp05 search; parallel computing |
| [Method](method.md) | Operating model and management procedure; technical notes (assessment error, assessment iterations, stock-recruitment from the assessment, stochastic biology) |
| [Outputs and diagnostics](diagnostics.md) | Output files and figures; projection checks and how to read them |
| [Troubleshooting](troubleshooting.md) | Common messages and what to do |

**Status.** Tested end to end only on Windows 11 with R 4.5.3, the example stock (North Sea sole), default settings and the quick mode; untested parts are marked ⚠️ **Not yet tested**. There are no tagged releases yet: the version is the git commit, and the FLR package versions are pinned in `boot/SOFTWARE.bib`. Open points: [OPEN_ISSUES.md](https://github.com/ices-tools-dev/Fsquared_taf_template/blob/main/OPEN_ISSUES.md).

**Maintainer.** TBD, see the [issues](https://github.com/ices-tools-dev/Fsquared_taf_template/issues). Authors: Iago Mosqueira (WMR), John Trochta (IMR), Ernesto Jardim (IPMA), Arni Magnusson (SPC), Max Cardinale (SLU), Dorleta Garcia (ICES), Colin Millar (ICES).

**License.** Code under the EUPL 1.2; this documentation under CC BY-SA 4.0.
