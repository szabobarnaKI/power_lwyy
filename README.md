# power_lwyy: power analysis for recurrent events with the LWYY model

`power_lwyy` plans two-arm trials with recurrent events that are analysed with the Lin-Wei-Yang-Ying (LWYY) model,
that is, Cox-type regression of all events with standard errors clustered on the subject
(`stcox arm, vce(cluster id)`). Given any two of the rate ratio, the power and the size of the trial, it computes the
third. Size is a number of subjects or a number of events.

- Computes the inflation factor: how many more events are needed because subjects differ in their event rates.
- The frailty variance (theta) and the mean cumulative baseline rate are given directly, or estimated from `stset`
  data: the pooled trial (`pooled`) or control subjects only (`control`).
- Superiority and noninferiority trials (`margin()`).
- Two formulas: the sandwich variance (`method(robust)`, the default) and that of Ingel and Jahn-Eimermacher
  (`method(ingel)`).
- Unequal allocation, accrual, dropout, and a baseline rate that rises or falls over time.
- Planned covariates (`adjust()`) and strata (`strata()`).
- Confidence intervals for the inflation factor, the events and the subjects when values are estimated from data.
- `power lwyy` does the same inside Stata's `power`, for lists of values, tables and graphs.

Requires Stata 15 or later. So far, power_lwyy has been tested on Stata 19 on Windows.

## Install

```stata
net install power_lwyy, from("https://raw.githubusercontent.com/szabobarnaKI/power_lwyy/main/") replace
```

From a local folder that holds the files listed below:

```stata
net install power_lwyy, from("C:/path/to/folder") replace
```

By default, theta is estimated from data with [`stcoxem`](https://github.com/szabobarnaKI/stcoxem) (Stata 16 or later),
which is installed separately:

```stata
net install stcoxem, from("https://raw.githubusercontent.com/szabobarnaKI/stcoxem/main/") replace
```

It is not needed when theta is given, or with `frailty(moments)` or `frailty(stcox)`.

## Usage

Values given directly: events and subjects for 80% power, then the power with 1,000 events

```stata
power_lwyy, theta(0.5) cumhaz(2.5) rratio(0.8)
power_lwyy, theta(0.5) cumhaz(2.5) rratio(0.8) events(1000)
```

Noninferiority trial with margin 1.25, if the two treatments are equally good

```stata
power_lwyy, theta(0.5) cumhaz(2.5) rratio(1) margin(1.25)
```

Values estimated from the control arm of an earlier trial, or from the pooled trial

```stata
stset time, id(id) failure(event) exit(time .)
power_lwyy if arm == 0, control rratio(0.8) power(0.9)
power_lwyy, pooled rratio(0.8)
```

Table and graph

```stata
power lwyy, theta(0(0.25)1) cumhaz(2.5) rratio(0.7 0.8)
power lwyy, theta(0.5) cumhaz(2.5) rratio(0.8) n(200(100)1000) graph
```

| Option | Meaning |
|---|---|
| `theta()`, `thetase()` | variance of the frailty, and its standard error |
| `cumhaz()`, `cumsq()` | mean of the cumulative baseline rate at the end of follow-up, and of its square |
| `rate()`, `shape()`, `followup()`, `accrual()` | event process, instead of `cumhaz()` |
| `pdropout()`, `losshazard()` | loss to follow-up |
| `pooled`, `control` | the data hold both arms together, or control subjects only |
| `adjust()`, `strata()` | covariates and strata of the planned analysis |
| `frailty()` | estimate theta by `stcoxem` (default), `stcox` or `moments` |
| `rratio()`, `lnrr()` | assumed true rate ratio, experimental to control, or its logarithm |
| `margin()` | noninferiority margin for the rate ratio |
| `power()`, `beta()`, `alpha()`, `onesided` | power and significance level |
| `n()`, `n1()`, `n2()`, `nratio()`, `events()` | size of the trial and allocation |
| `method()` | `robust` (default) or `ingel` |
| `direction()` | side of the detectable rate ratio: `lower` (default) or `upper` |
| `level()`, `noci` | confidence level; point estimates only |

Not every option works with `power lwyy`; see `help power_lwyy`, which also lists the stored results and the formulas.
Its section Assumptions says what the planned trial must fulfil for the results to be valid.

## Files

- `power_lwyy.ado`: the command
- `power_cmd_lwyy.ado`, `power_cmd_lwyy_init.ado`: the calculations and the `power lwyy` method
- `power_lwyy.sthlp`: the help file
- `power_lwyy.pkg`, `stata.toc`: package files for `net install`

## References

- Ingel K, Jahn-Eimermacher A. 2014. Sample-size calculation and reestimation for a semiparametric analysis of
  recurrent event data taking robust standard errors into account. *Biometrical Journal* 56: 631-648.
- Tang Y, Fitzpatrick R. 2019. Sample size calculation for the Andersen-Gill model comparing rates of recurrent
  events. *Statistics in Medicine* 38. arXiv:2011.11026.
- Zhang J, Hattori S. 2026. Event-driven type design for clinical trials with recurrent events. *Statistics in
  Medicine* 45: e70742.

## AI disclosure

This command was developed using substantial work from Claude AI (Anthropic), with human supervision.

## Author

Barna Szabó-Söderberg, Karolinska Institutet
