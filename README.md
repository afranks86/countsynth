# countsynth

Estimate causal treatment effects on panel count data (births, low birth
weight, preterm outcomes, …) with a Bayesian hierarchical model built on a
low-rank nonnegative factorization of the log-rate surface. MCMC runs in
**Stan** via [cmdstanr](https://mc-stan.org/cmdstanr/); figures are
**ggplot2**. This package is aimed at demographers, social scientists, and political
scientists who work in R.

## What it does

Given a panel of counts indexed by *group × unit × time* (e.g. births by
subgroup, state, and bimonth) with a 0/1 treatment indicator:

- models the untreated log-rate surface as a rank-R nonnegative factorization
  plus unit and time fixed effects (Poisson or Negative Binomial likelihood),
- adds a hierarchical treatment-effect block on exposed cells (staggered
  adoption supported; non-centered parameterization for the weakly-identified
  scales), optionally driven by **covariates** through an lme4-style formula
  so the effect can vary with time since treatment or a mediator,
- optionally integrates the likelihood over **censored small counts** (values
  1–9 suppressed in the source data by default; set `suppression_range` to
  match yours),
- supports **joint** inference and two-stage **cut** (modular) inference,
  where the baseline is fit on control data only and treatment effects are
  estimated conditional on frozen baseline draws,
- reports counterfactual expected counts, excess and percent-change effects
  with credible intervals, four posterior-predictive checks, and an R-hat /
  ESS / divergence convergence gate.

## Installation

```r
install.packages("cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()   # one-time, ~10 min

# install countsynth from source
# install.packages("remotes")
remotes::install_github("afranks86/countsynth")
```

Check the toolchain before a long run — `cmdstanr::cmdstan_path()` should
print a path rather than error:

```r
cmdstanr::cmdstan_path()
```

### Optional: faster sampling with stanli

[stanli](https://github.com/seantalts/stanli) runs the same Stan programs
without compiling them, using Stan's own NUTS, and samples countsynth's models
about twice as fast as CmdStan with matching results (benchmarks in
[`scripts/bench-stanli/`](scripts/bench-stanli/README.md)). It is opt-in:

```r
install.packages("stanli",
  repos = c("https://seantalts.r-universe.dev", getOption("repos")))
stanli::stanli_install()      # one-time runtime download, ~12 MB
```

then set `backend: stanli` under `mcmc:` in the config (or
`countsynth_mcmc_opts(backend = "stanli")`). Both cut stages use it; an ADVI
stage 1 still runs on CmdStan.

Preparing a group of people for a workshop? See
[`WORKSHOP_SETUP.md`](WORKSHOP_SETUP.md) and
[`scripts/check_setup.R`](scripts/check_setup.R), which runs standalone over
`source()` from a URL and so needs nothing installed first.

## Quick start (bundled example)

```r
library(countsynth)

cfg  <- countsynth_example_config()          # bundled US fertility data
dat  <- countsynth_data(cfg)                 # CSV -> standardized panel + arrays
fit  <- countsynth_fit(dat, config = cfg)    # NUTS via cmdstanr

summary(fit)                            # convergence gate
parameter_diagnostics(fit)              # per-parameter R-hat / ESS table

draws <- countsynth_draws(fit)               # tidy long draws frame
countsynth_summary_table(draws)              # headline observed vs expected
plot(fit, which = "unit_fit", unit = "Texas")
countsynth_interval_plot(draws, estimand = "ratio")

# or run everything (fits + artifacts + figures) from the config:
countsynth_run(cfg)
```

`countsynth_example_config()` is a smoke-test configuration (200 warmup + 200
sampling iterations): fast enough to verify the pipeline end-to-end, not
suitable for inference. It is also the best starting template — every field
you would set for your own data is set there. Print it (`cfg`) or read its
source (`R/example.R`) to see a complete, working configuration.

---

# Using countsynth on your own panel data

## 1. Shape your data

One CSV, **one row per (unit, time)**, with a separate column for each
outcome count (and, optionally, each denominator). Outcome columns are the
*groups* the model runs over — the K dimension:

| state   | time       | exposed_births | births_total | births_nhblack | pop_total | pop_nhblack |
|---------|------------|----------------|--------------|----------------|-----------|-------------|
| Alabama | 2016-01-01 | 0              | 9509         | 2837           | 952636    | 292788      |
| Alabama | 2016-03-01 | 0              | 9334         | 2727           | 952636    | 292788      |
| Texas   | 2022-09-01 | 1              | …            | …              | …         | …           |

Requirements and gotchas:

- **Time must be a date**, not a number. A bare `2016` in the time column is
  an error; use `2016-01-01`. With `date_format: auto` the parser tries
  `%Y-%m-%d`, `%m/%d/%y`, `%m/%d/%Y`, `%d-%m-%Y`; otherwise give an explicit
  `strptime` format.
- **Treatment is 0/1 per row**, so *staggered adoption is just the indicator
  turning on at different times for different units* — nothing else to
  declare. The indicator is one column shared by all groups.
- **The panel must be balanced** across (group, unit, time). If some cells
  genuinely do not exist, set `allow_unbalanced_panel: true` and they are
  left out of the likelihood (with a warning). That is also how to say a
  count was *not collected* rather than suppressed: drop its row instead of
  leaving it `NA`, since an `NA` reads as a suppressed count. Duplicate
  (group, unit, time) rows are an error.
- **Denominators are optional but recommended.** They enter as an exposure
  offset (must be non-negative; `NA` is an error, and a `0` denominator is
  only valid alongside an observed outcome of `0`, treated as a
  deterministic zero and excluded from the likelihood). Without a
  denominator the model works on raw counts, equivalent to every row having
  denominator 1. Internally the model divides denominators by 10,000 purely
  as a numerical reparametrization; that factor never reaches the report
  (see below).
  - **What "Pct Change" estimates depends on whether you give it a
    denominator, even though the formula computing it doesn't.**
    `Expected`/`Pct Change` are built from `exp(mu_ctrl)`/`exp(mu_ctrl+te)`
    (raw expected counts); the reporting-layer `rate_normalizer` (default
    1000, set with `output.rate_normalizer` — a display choice independent
    of the internal 10,000 Stan scaling) cancels out of every percent-change
    figure, so the *number* is identical whether or not a denominator is
    configured. But with a denominator, `log(denominator)` is baked into
    `mu_ctrl` as the same fixed, observed offset on the treated and
    untreated side alike, so it cancels *causally*, not just
    algebraically: the model holds the measured exposure fixed, and
    `Pct Change` is an estimate of the percent change in the underlying
    **rate** (events per unit of that exposure). Without a denominator
    there is no measured exposure to hold fixed, so `Pct Change` is only an
    estimate of the percent change in the raw **count** — a number
    consistent with many different rate/exposure stories (a higher
    per-unit rate, a change in some real but unmeasured denominator, or
    both), which the model has no way to distinguish. The summary tables
    place `Pct Change` accordingly: under the rate spanner with a
    denominator, under Counts without one.
  - **Rate columns only exist with a denominator.** The exposure column,
    `Obs Rate`, `Exp Rate` and `Rate Diff CI` are dropped from the summary
    table (and its CSV) for a run with no denominator — there is no exposure
    to divide by, so they would be counts divided by the summed period
    lengths, not rates. `Pct Change` survives either way, since the shared
    denominator cancels out of a ratio.
  - **`Expected` (the count) assumes the observed denominator would have
    held anyway.** The model parameterizes the rate directly, so the
    counterfactual rate behind `Exp Rate` needs no assumption about what the
    denominator would have been — it cancels out. Turning that rate into a
    counterfactual *count* is what requires multiplying by a denominator,
    and `Expected` uses the one actually observed. So `Expected` answers
    "how many events, given the exposure that was actually observed" — not
    "how many events under a world with no treatment at all," which would
    need a counterfactual denominator too. That's the right estimand when
    the denominator is exogenous to treatment (e.g. total population for a
    mortality rate). It understates the full causal picture when treatment
    could plausibly change the denominator itself — e.g. births as the
    denominator for an infant mortality rate, when the exposure could also
    change the number of births. `output.denominator_may_be_affected`
    (default `true`) attaches this caveat as a footnote on the `Expected`
    column of the `gt` tables, and as a note under the printed table; set it
    `false` once you've confirmed the denominator is exogenous to treatment
    for your outcome. With no denominator nothing is being held fixed, so
    there is no such assumption and no caveat is shown — which is also the
    fix when the count effect is what you want: **fit with no denominator**
    and the counterfactual count is extrapolated in its own right rather
    than conditioned on an observed denominator treatment may have moved.
    The trade is that nothing adjusts for exposure any more, so whatever the
    denominator would have done has to be carried by the factor structure.
- **Suppressed small counts should be blank/`NA`** in the outcome column, not
  zero. See `adjust_for_missingness` below.

## 2. Configuration files

There is no configuration directory inside the package — **the config is
yours, and lives in your own project**. It comes in two interchangeable
forms:

| Form | How you make it | When to use it |
|------|-----------------|----------------|
| An R object | `countsynth_config()` plus the `countsynth_*_opts()` constructors | interactive work, scripts, programmatic sweeps |
| A YAML file | any path you like, conventionally `configs/myproject.yaml`, loaded with `read_countsynth_config("configs/myproject.yaml")` | reproducible runs, sharing, configs already written for the Python package |

Both produce the same validated `countsynth_config` object; every function
(`countsynth_data()`, `countsynth_fit()`, `countsynth_run()`) takes that object, and
`countsynth_run()` also accepts a path to the YAML directly. Validation happens
the moment you build the config, before any sampling: unknown keys, missing
cross-field requirements, and contradictory options are all errors with the
offending YAML path named.

Relative `input_file` / `output_dir` paths in a YAML config resolve against
your **current working directory**, not the config file's directory — run
from the project root, or use absolute paths.

## 3. A complete annotated config

Copy this to `configs/myproject.yaml` and edit. Every key is shown; all
except `data.input_file`, `data.output_dir`, and `data.schema` are optional
and appear here with their defaults.

```yaml
data:
  input_file: data/my_panel.csv
  output_dir: results/my_panel
  schema:
    unit_col: state              # panel unit
    time_col: time               # date column
    treatment_col: exposed       # 0/1 indicator
    # Option A: discover outcomes by column prefix
    outcomes_from_prefixes:
      outcome_prefix: births_    # births_total, births_nhblack, ...
      denominator_prefix: pop_   # must match label-for-label: pop_total, ...
      include: [total, nhblack]  # omit to take every matching column
    # Option B (mutually exclusive with A): list them explicitly
    # outcomes:
    #   - {outcome_col: births_total, label: total, denominator_col: pop_total}

  date_format: auto              # or an explicit strptime format
  start_date: "2016-01-01"       # inclusive
  end_date: "2024-01-01"         # EXCLUSIVE
  time_aggregation:              # prefer aggregating before fitting -- see below
    enabled: false
    period: bimonthly            # calendar bins: monthly | bimonthly | quarterly | yearly
    # n_periods: 3               # ...or combine N consecutive periods (any resolution)
  allow_unbalanced_panel: false
  outcome: births                # label used in output filenames

model:
  outcome_distribution: NB       # NB | Poisson
  nb_disp: 0.0001                # fixed dispersion; concentration = 1/nb_disp
  sample_disp: false             # sample the dispersion instead (NB only)
  # disp_by: group               # group (default) | unit: where a sampled
                                 # dispersion varies
  # disp_prior_rate: 100         # sampled: sqrt(disp) ~ Exponential(rate)
  adjust_for_missingness: true   # read NA as a suppressed count, integrate over it
  # suppression_range: [1, 9]    # the counts your source suppresses (default 1-9)
  model_treated: true            # false = baseline-only fit, no effects
  inference_mode: joint          # joint | cut
  # factor_variation_pct: 25     # expected swing of the unit-specific temporal
                                 # factors; unset = Gamma(20, 20)
  # time_level_variation_pct: 60 # expected swing of the common time level;
                                 # unset = sd(log) 1.28, which is very diffuse
  # time_level: centered         # centered (default) | uncentered (pre-2026-10
                                 # parameterization)
  rank_shrinkage: true           # shrink unused factor components, so one
                                 # generous rank replaces a rank sweep. `true`
                                 # takes the defaults below; omit it (or set
                                 # `false`) for the flat weight prior, in
                                 # which case every component you ask for is
                                 # fitted at full weight.
    # group_mass_prior: [2, 1]   # Gamma(shape, rate) on each group's DP mass
                                 # (one per group). Smaller mass = sparser
                                 # profile; implied eff rank is about 1+mass,
                                 # so the default centres near 3 components.
    # unit_sd_prior: 1           # HalfNormal scale for each group's
                                 # unit_weight_sd: how far that group's units
                                 # depart from its profile, as a log-scale sd.
  types:
    total:                       # name of the model type -> output subdirectory
      groups: [total]            # which outcome labels this type models
      max_rank: 8                # ONE fit at a generous truncation, pruned
                                 # below by rank_shrinkage (which max_rank
                                 # requires). Read eff_rank to see how much
                                 # was used. Mutually exclusive with
                                 # ranks_to_test.
      # ranks_to_test: [2, 3, 4] # ...or sweep: one fit per rank, each into
                                 # <type>/rank_<r>/, compared by hand.
      # total_from: [nhblack, nhwhite, hisp]   # build a synthetic "total"
      # total_all: false                       # ... or sum every label
      # exclude_units: [Alaska]

mcmc:
  auto_parallelism: true         # pick chains/cores automatically
  max_chains: 4
  # num_chains: 4                # manual (with auto_parallelism: false)
  # chain_method: parallel       # sequential | parallel
  num_warmup: 1000
  num_samples: 2500
  thinning: 1                    # retain num_samples / thinning draws
  target_accept: 0.8             # NUTS adapt_delta
  max_treedepth: 10              # NUTS tree-depth cap (cmdstanr's name)
  # backend: stanli              # cmdstan (default) | stanli (~2x faster; see Installation)
  random_seed: 8675309
  progress_bar: true
  gate_params: [mu_ctrl, te]     # gate on these prefixes (this is the default;
                                 # "all" gates on every sampled variable)
  convergence:
    rhat_warn: 1.01
    rhat_fail: 1.05
    ess_min: 400
    ess_fail_fraction: 0.25
    divergence_fail_fraction: 0.01   # share of retained draws; 0 = allow none

output:
  figures: false                 # true/all/none, or a list of figure names:
                                 # unit_fit, unit_gap, raw_rate, interval,
                                 # group_comparison, ppc, te_regression
  clean: false                   # wipe the type's output dir before writing
  save_traces: false             # also save full draws as .rds
  target_unit: Texas             # highlighted unit
                                 # (default: the aggregate unit, else the
                                 #  treated unit with the most periods)
  report_groups: [total]
  fit_gap_per_unit: false        # fit/gap figure for every treated unit
  print_tables: true             # by-unit summary table in the terminal
  print_target_table: false      # also print the target unit's own table
  html_tables: true              # write gt HTML tables (needs the gt package)
  draws_format: csv              # csv | parquet
  rate_normalizer: 1000          # rates are reported per this much exposure
  denominator_label: denominator # Noun for one unit of your denominator:
                                 # person, birth, vehicle-mile. Composed with
                                 # the time unit below into "person-years",
                                 # which names the exposure column and labels
                                 # the rate axes. Singular reads best; an
                                 # already-plural noun is taken as given
                                 # rather than pluralized twice.
  denominator_time_unit: year    # year | month | week | day | none.
                                 # Part of the quantity, not decoration:
                                 # rates are per denominator * time. Use
                                 # `none` when the denominator is itself a
                                 # per-period flow (births DURING each
                                 # quarter) rather than a level standing
                                 # through it (population). Also sets time
                                 # aggregation: `none` sums the denominator
                                 # within a block, anything else averages it.
  # rate_label: "deaths per 10,000 births"
                                 # Optional. Replaces the composed "Rate per
                                 # 10,000 births" wherever the rate is
                                 # labelled, so you can name what the
                                 # NUMERATOR counts -- which the package
                                 # cannot infer. Display only and unchecked:
                                 # rate_normalizer and denominator_time_unit
                                 # still set the numbers, so a label naming a
                                 # different scale just contradicts them.
  # denominator_may_be_affected: false # default true; set false only once
                                        # you've confirmed the denominator is
                                        # exogenous to treatment (see
                                        # "Where configs live" above)
  # ppc_units: [Texas]
  # ppc_exclude_units: [Alaska]
  # ppc_acf_lags: [1]
  # ppc_unit_corr_max_time: "2022-01-01"
  interval_aggregates: true      # show aggregate units/groups in interval.png
  # aggregate_units:             # synthetic reporting-only units
  #   - unit: "All treated"
  #     include_treated_units: true   # or include_all_units / include_units
  # aggregate_groups:            # synthetic reporting-only groups
  #   - group: "All races"             # needs 2+ groups to do anything
  #     include_all_groups: true       # or include_groups / exclude_groups

  # Optional: covariate model for the treatment effect (see the
  # "Treatment-effect covariates" vignette). Omit for the default
  # group / unit / group:unit hierarchy.
  # treatment_effects:
  #   formula: ~ 1 + event_time + dist_change + (1 + event_time | unit)
  #   covariates_file: clinic_distance.csv
  #   standardize: true

# Only read when model.inference_mode is "cut":
cut:
  num_stage1_draws: 25
  stage2_draws_per_component: 100
  # selection_seed: 8675311      # default: random_seed + 2
  # stage2_seed: 8675312         # default: random_seed + 3
  # stage2_mcmc:                 # overrides merged over the mcmc block
  #   num_warmup: 500
  #   num_samples: 500
  # stage1_method: variational   # sample (default, NUTS) | variational (ADVI)
  # stage1_variational:          # ADVI knobs; only read under "variational"
  #   algorithm: meanfield       # meanfield | fullrank
  #   draws: 1000
  #   iter: 10000
  #   tol_rel_obj: 0.01
```

Then:

```r
cfg <- read_countsynth_config("configs/myproject.yaml")
cfg                       # prints a summary: input, mode, types, mcmc
dat <- countsynth_data(cfg)    # prints K groups, D units, N periods, exposed cells
countsynth_run(cfg)
```

Inspect `dat` before you sample — it is the cheapest check that the schema
did what you meant. Zero exposed cells, an unexpected unit count, or a
surprising number of missing cells all show up here in seconds instead of
after an hour of NUTS.

The same config built in R:

```r
cfg <- countsynth_config(
  input_file = "data/my_panel.csv",
  output_dir = "results/my_panel",
  schema = countsynth_schema(
    unit_col = "state", time_col = "time", treatment_col = "exposed",
    outcomes_from_prefixes = countsynth_prefixes(
      outcome_prefix = "births_", denominator_prefix = "pop_",
      include = c("total", "nhblack")
    )
  ),
  model = countsynth_model_opts(
    outcome_distribution = "NB",
    types = list(total = countsynth_type(groups = "total", ranks_to_test = 3))
  ),
  mcmc = countsynth_mcmc_opts(iter_warmup = 1000, iter_sampling = 2500, thin = 1),
  output = countsynth_output_opts(figures = TRUE, target_unit = "Texas"),
  start_date = "2016-01-01", end_date = "2024-01-01",
  time_aggregation = countsynth_time_aggregation(enabled = TRUE, period = "bimonthly")
)
```

Each option group has its own constructor so that ~80 options do not collapse
into one unreadable signature. You do not have to call them, though: anywhere
a `countsynth_*` object is expected you can pass a **plain named list** of the same
arguments, which is then run through that very constructor — same validation,
same defaults, same result. So the config above can be written as one call
with the same shape as the YAML:

```r
cfg <- countsynth_config(
  input_file = "data/my_panel.csv",
  output_dir = "results/my_panel",
  schema = list(
    unit_col = "state", time_col = "time", treatment_col = "exposed",
    outcomes_from_prefixes = list(
      outcome_prefix = "births_", denominator_prefix = "pop_",
      include = c("total", "nhblack")
    )
  ),
  model = list(
    outcome_distribution = "NB",
    types = list(total = list(groups = "total", ranks_to_test = 3))
  ),
  mcmc = list(iter_warmup = 1000, iter_sampling = 2500, thin = 1),
  output = list(figures = TRUE, target_unit = "Texas"),
  start_date = "2016-01-01", end_date = "2024-01-01",
  time_aggregation = list(enabled = TRUE, period = "bimonthly")
)
```

Mix the two freely. A misspelled name in a list is an error naming the field
and listing the valid arguments, so the list form is not a way to smuggle a
typo past validation. Reach for the constructors when you want argument
completion and `?countsynth_model_opts` at your fingertips; reach for lists when
you want one call that mirrors the YAML.

Note that the R constructors use cmdstanr's MCMC names while the YAML keeps
the Stan-flavoured ones: `num_warmup` → `iter_warmup`, `num_samples` →
`iter_sampling`, `thinning` → `thin`, `target_accept` → `adapt_delta`,
`random_seed` → `seed`, `progress_bar` → `progress`, `num_chains` →
`chains`. Everything else keeps its name in both forms.

## 4. Some important decisions

**Groups and model types.** A *type* is one named bundle of outcome groups
fit together, and gets its own output subdirectory. Splitting outcomes across
types (`total`, `age`, `race`) means separate fits; putting several groups
inside one type means they share the hierarchical treatment block and borrow
strength from each other. A group named `total` that is not itself an outcome
column must be constructed — give the type either `total_from: [a, b, c]` or
`total_all: true`, or you get an error.

**Rank.** `ranks_to_test` is the number of latent factors in the
factorization of the untreated surface. It is the main capacity knob: too low
and the pre-treatment fit is visibly biased, too high and the model can start
absorbing the treatment effect itself.

There are two ways to address this issue.

*Preferred — let the model shrink unused components.* Set
`model.rank_shrinkage: true`, pick one generous rank, and read off how many
components were actually used. Instead of an independent uniform prior on
each unit's component weights, each group gets a stick-breaking profile
(`stick ~ Beta(1, group_weight_mass)`) saying how popular each component is
in that group, and each unit's weights are that profile perturbed and
renormalized. Components the panel has no use for get near-zero weight in
every unit, so an over-generous rank only increases the model runtime.

By default, `group_weight_mass` has a `Gamma(2, 1)`
hyperprior and `unit_weight_sd` a half-normal, and both are sampled. The fit
reports `eff_rank[k] = 1 / Σ_r group_weight[k, r]²`, the effective number of
components group `k` occupies — an inverse Simpson index, so it reads *m*
when `m` components split the weight evenly. Check it with
`countsynth_component_weight_plot()` (a Bayesian scree plot) and
`countsynth_rank_hyper_plot()` (hyperparameters against their priors), both
written to `model_diagnostics/rank_*.png`.

The rule is that `eff_rank` should sit comfortably below `R`; if it presses
against `R`, raise the rank and refit. On some
panels it keeps climbing instead of settling, which means the value of `R` is
still binding and the "generous" rank was not generous enough. Stick-breaking gives `1/(1 + mass)`

**Both hyperparameters are per group.** Each group draws its own
`group_weight_mass` and its own `unit_weight_sd`, independently, from the
same priors. Without `shared_curves`, component 3 in one group and component
3 in another are unrelated curves, so the profiles are not commensurable and
a shared mass would assert only that all groups are equally concentrated.
Share these iff you share the curves.

Pooling `unit_weight_sd` is the one that looks safest and is not: "how far a
unit sits from its own group's profile" sounds like the same quantity
everywhere, but groups differ in how much their units genuinely differ, and
a pooled scalar makes every group pay for the most heterogeneous one.
Measured on a 51-state infant-mortality panel, adding a fourth group moved
the pooled scalar from 0.270 to 1.203, collapsed the other three groups'
`eff_rank` from about 2 to about 1, and raised divergences from 2 to 112.
Per group, those three keep their own values (0.33, 0.32, 0.24 — the same
they take when fit without the fourth group), the heterogeneous group takes
its own 1.98, and `eff_rank` and divergences both return to where they were.

That fourth group's spread was real rather than a symptom of its sparse
data. Across observed cells alone, its state-level log rates have sd 0.512
against 0.17–0.32 for the other three: it was a residual "other
race/ethnicity" category whose composition, and so whose rate, differs by
state. The distinction matters when reading the figure below — thin data
would leave `unit_weight_sd` near its half-normal prior, whereas a group
that really is more variable pushes the whole posterior above it.

Read both panels of `countsynth_rank_hyper_plot()` across groups: a density
sitting well away from the others marks a group whose profile, or whose
units' spread about it, is unlike the rest. That is worth knowing before you
read its effects.

*Fallback — a rank sweep.* Give `ranks_to_test` several values
(`ranks_to_test: [2, 3, 4, 5]`), each fit separately into `<type>/rank_<r>/`,
and compare pre-period fit and the PPC suite across them. Rank 3 is a
reasonable starting point for panels the size of the bundled example (≈50
units × ≈50 periods). This costs one fit per value, where shrinkage costs
one fit total.

**Likelihood.** `NB` is the default and the safe choice for count data with
any overdispersion; `Poisson` is a good deal faster if the mean-variance
relationship really holds. `nb_disp` fixes the dispersion (concentration
`1/nb_disp`); `sample_disp: true` estimates it instead, which costs sampling
time and needs `NB`. A sampled dispersion is one per group by default
(`disp_by: group`): each is then informed by every unit's cells, and the
treated unit borrows its controls' noise level rather than estimating its own
partly from the exposed cells, where the treatment effect competes for the
same excess variance. `disp_by: unit` gives one per unit instead, as fits
before this option did. A sampled dispersion has the penalized-complexity
prior `sqrt(disp) ~ Exponential(disp_prior_rate)`, which shrinks toward the
Poisson: `P(disp > u) = exp(-rate * sqrt(u))`, so `-log(alpha) / cv` puts
probability `alpha` on an extra-Poisson CV above `cv`. The default rate, 100,
is the historical one and strong: it puts 4.5e-5 on a CV above 10%. Unit-level
noise the dispersion is not allowed to take goes into the low-rank factors
instead. The dispersion is floored at 1e-10, where the NB is already the
Poisson: well below it (under ~1e-12) Stan's NB gradient with respect to the
concentration loses all precision, and chains that wandered there froze.
Unless you pass `init`, each chain starts the dispersion near the prior's own
scale, `(1 / rate)^2`, jittered per chain, and it moves away only as far as the
data push it. A weaker rate is not free, though. On the county APPS panel, rate
`10` (5% on a CV above 30%) left one of four chains stuck with a large
dispersion and the factors switched off, and the other three mixed worse than
at 100 while moving the effects by about a point. That was with Stan's random
start, which put the dispersion at 0.12-0.88; no chain starts there any more,
but whether one can still drift there at rate 10 has not been re-measured.

**Latent factor scale.** `time_fac`, the rank-`R` temporal basis, has a
`Gamma(shape, shape)` prior: mean 1, entering the log-rate as
`log(time_fac)`, so `sd(log time_fac) ≈ 1/√shape`. It sets how far the
low-rank temporal structure may swing multiplicatively away from a unit's own
level — the *unit × time interaction*, since unit levels are carried by
`unit_fe` and the common trend by `time_fe`.

`factor_variation_pct` sets it in interpretable units: an expected swing of
`p` percent means `shape = 1 / log(1 + p/100)²`.

| `factor_variation_pct` | shape | central 95% multiplier |
|---|---|---|
| 10 | 110 | ×0.83 – ×1.20 |
| 25 | 20 | ×0.61 – ×1.48 |
| 50 | 6.1 | ×0.40 – ×2.05 |
| 100 | 2.1 | ×0.13 – ×2.75 |

Left unset it is `shape = 20`, carried over from the fertility application —
about a ±25% swing. Whether that is loose or tight depends entirely on the
grouping: on the bundled fertility panel the observed unit × time interaction
is ~3% for the race groups (`shape` ≈ 1000, so the prior is ~7× looser than
the data needs) but ~21% for the marital-status groups (`shape` ≈ 22, which
the default matches almost exactly). That order-of-magnitude spread within one
dataset is why the default is a fixed weakly-informative value rather than
something estimated: a fixed multiple of the empirical scale would be
reasonable for one grouping and degenerate for another.

**The common time level.** `time_fe` carries the group-wide temporal level,
shared by every unit. The likelihood sees it only through
`log(time_fe) + unit_fe_mu`, and `unit_fe_mu` has a flat prior, so the
*overall* level of `time_fe` is not identified by the data — the same
normalization problem two-way fixed effects has. By default
(`time_level: centered`) it is resolved the way TWFE resolves it:
`log(time_fe)` sums to zero over the periods of each group, so `unit_fe_mu`
owns the level and `time_fe` reads as each period relative to the group's
geometric mean. `time_level_variation_pct` sets the spread of those period
effects; unset, `sd(log time_fe) = 1.28`, a central 95% range of ×0.08 to
×12.3 about the group's level — the loosest prior in the model, and harmless
now that the level no longer leans on it.

Before centering became the default (still available as
`time_level: uncentered`; see **Reproducing older fits** below), the
time level had an uncentered `Gamma(shape, shape)` prior — `Gamma(1, 1)` by
default, with the same `sd(log) = 1.28` but left-skewed — and that prior was
the *only* thing separating its level from `unit_fe_mu`. On the bundled panel
the two correlated at −0.97 to −0.99 in the posterior, were the worst-mixing
parameters in the model, and kept the sampler at its tree-depth cap.
Centering removes that ridge by construction: in side-by-side fits on the
bundled panel, gradient evaluations per iteration fell from the cap (1023) to
about 190–250 at rank 1 and to about 520–545 at rank 8, with the worst-case
ESS of `mu_ctrl` unchanged at rank 1 and up 1.5–3× at rank 8 (two seeds) —
roughly 2.7–6× more effective samples per gradient. Posterior means of
`mu_ctrl` moved by at most 0.004 on the log scale: where the level
sits never changed the answer, only how hard the sampler had to work to get
there. (Under `uncentered`, tightening `time_level_variation_pct` narrows the
ridge — at 25% the correlation falls to about −0.82 — but only reallocates
the level between two parameters; centering removes the choice.)

Both knobs are read as an expected multiplicative swing and inverted exactly
(`trigamma(shape) = log(1 + p/100)²`), not through the usual `1/sd²`
approximation — which is fine above shape 10 but 28% off at shape 1, exactly
where `time_fe` sits.

**Missingness.** `adjust_for_missingness: true` is meaningful only for data
that suppresses small counts, i.e. where a blank cell means "somewhere in
1–9" (US vital-statistics conventions, among others). It integrates the
likelihood over exactly those values. Observed cells need nothing extra —
seeing a count of 25 already says it was not suppressed. (Fits before
2026-10-23, and the Python model, also multiplied every observed cell by
P(count not in 1–9); that counted the same fact twice and pulled cells with
counts near the range upward.) The range is
`model.suppression_range`, `[1, 9]` by default; set it to what your source
hides (`[1, 10]`, `[0, 4]`, ...). A cell that pools a suppressed count with
others is censored on the range it really has: a synthetic `total` with one
suppressed subgroup lies in the observed subgroups' sum plus 1–9, and so does
a time block with one suppressed month.

Three kinds of missing are kept apart. An `NA` outcome is a **suppressed**
count and is censored as above. A cell with **no row** was never reported:
with `allow_unbalanced_panel: true` it is left out of the likelihood, with no
censoring term. And if your `NA`s mean "genuinely unknown" or "not collected"
across the board, set `adjust_for_missingness: false` — every `NA` cell is
then simply dropped from the likelihood. Mixing the first two readings in one
column is what to avoid: an `NA` in a series running far above 9 says "1–9",
and the fit bends to agree. Drop those rows instead.

**Time filtering and aggregation.** `end_date` is exclusive. Each period's
length comes from the time grid (a period runs until the next one starts), so
person-year rates are right whether or not you aggregate here.

> **Prefer to aggregate before fitting.** `time_aggregation` is a convenience,
> and it is easy to get subtly wrong: the denominator rule, partly exposed
> blocks, suppressed and missing months, and bins the data does not fill all
> need a decision. Where you can, aggregate the data yourself, check it, and
> leave `time_aggregation` off; every run that aggregates here warns and says
> what it did. The exception is suppressed data — a pre-aggregated quarter
> has no way to say it contains a suppressed month, while `time_aggregation`
> censors it on its summed range. `?countsynth_time_aggregation` lists what to
> check.

Aggregation sums counts and takes the max of the treatment indicator within
each period — so a period that is partly exposed counts as exposed. Denominators follow
`output.denominator_time_unit`: a level standing through the period
(population, with `year`/`month`/...) is averaged, and a per-period flow
(births, with `none`) is summed like the counts, so a quarterly
deaths-per-birth rate is the quarter's deaths over the quarter's births.
A block pooling a suppressed month is censored on its summed range (see
**Missingness** above). A block missing any of its months for some unit is an
unbalanced panel: an error, or with `allow_unbalanced_panel: true` left out of
the likelihood — never summed over the months that happen to be there, which
would read as a drop in the rate. A bin the date window cuts short, or input
coarser than the bin, carries the dates the data really covers. Choose the
period to balance signal and length: coarser periods mean less noise per cell
but fewer time points for the factorization to work with.

`time_aggregation` bins the time axis one of two ways, and you set exactly one
of them. `period` bins by the **calendar** — rows are grouped into calendar
months, two-month blocks, quarters, or years, so bins land on calendar
boundaries (Q1 is always Jan–Mar) whatever date the panel starts on. It
assumes monthly-or-finer input, since it bins on year and month.

`n_periods` bins by **position**: every N consecutive time points in the panel
are combined, at whatever resolution the panel actually has. Daily data over a
single month has no calendar bin to fall back on — `period: monthly` would
collapse it to one point — but `n_periods: 7` turns it into weeks. Blocks are
cut from the panel's sorted distinct times rather than per unit, so units stay
aligned even when one is missing a period, and a short trailing block is kept
with its real (shorter) exposure recorded in `start_date`/`end_date`, so
person-year rates stay correct.

The older key name `aggregation` still loads, with a deprecation warning.

**Sampling and the convergence gate.** The defaults (1000 warmup, 2500
sampling, no thinning) are a real run, not a smoke test; expect a substantial
wait on a full panel. Thinning is off because it only discards draws: ESS can
never exceed the number retained, so a thinned run can miss `ess_min` on
arithmetic alone, however well it mixed. Raise `target_accept` toward 0.95 if you see
divergences. If instead a large share of transitions hit the maximum
treedepth, raise `max_treedepth` (to 12, say), not `target_accept`: a higher
target shrinks the step size and makes the cap bind more often. Treedepth
hits slow mixing but do not bias the posterior, so they are reported
alongside the gate rather than failing it. `converged` requires a PASS on both R-hat and ESS *and* a
divergent-transition rate at or below `divergence_fail_fraction` — 1% of the
retained draws by default, with 0 demanding none at all. The gate uses the
rate rather than a raw count so that the threshold means the same thing
however long you sample.

**The gate covers `mu_ctrl` and `te` by default**, not every sampled
variable. The factorization is rotation-non-identifiable by design: the
individual factors (`time_fac`, `unit_weight`) are not expected to mix well,
because chains that settle on different factor labelings give them an
enormous R-hat while nothing you report has moved. The identified,
interpretable quantities are the baseline log-rate surface `mu_ctrl` and the
treatment effects `te` — which the draws frame reports as `mu` and
`mu_treated` — so those are what the verdict is built from. Widen it by
listing more prefixes, or set `gate_params: all` to gate on every sampled
variable. Divergences always count run-wide, whatever the gate covers, and
`parameter_diagnostics(fit)` reports every variable with a `gated` column
showing which ones counted.

**Target unit.** `target_unit` selects the unit highlighted in tables and
per-unit figures. For a summary across treated units, add an
`aggregate_units` entry with `include_treated_units: true` — these are
reporting-only synthetic units, computed from draws after fitting, so they do
not change the model.

A pooled unit respects staggered adoption. Its effect — every column of the
summary tables, `post_treatment_summary.csv`, and its row in `interval.png` —
sums each member only over the periods that member is itself exposed, so a
state still waiting on its own start date adds nothing to the counterfactual
or the exposure. (Counting every member from the first member's start would
leave the count difference unchanged but pull every percent change and rate
difference toward zero.) Its fit and gap figures still draw the calendar-time
total over every member, with the dashed line at the first member's exposure.

Left unset, `target_unit` is auto-detected: **a configured aggregate unit wins
when there is one**, on the reasoning that if you defined a pooled unit, the
pooled effect is the headline. Failing that, it falls back to the treated unit
with the most treated periods. So a config with `aggregate_units` and no
`target_unit` reports "All treated", not whichever single state happens to
have the longest exposure.

Aggregate units also appear in `interval.png`, in their own band above the
individual units — they pool the same draws as the units they cover, so
ranking them together would read as a peer comparison when it is not. Set
`interval_aggregates: false` to plot only the real units.

**Aggregate groups.** `aggregate_groups` is the same idea on the other axis of
the cell: for a model fit by race, age or cause, it pools two or more of those
groups into one reporting-only group so the tables and figures also carry the
implied total. It needs at least two groups — a spec resolving to fewer is
skipped with a warning.

```yaml
output:
  aggregate_groups:
    - group: "All races"
      include_all_groups: true
```

This is not the same as adding `total` to a model type's `groups` via
`total_from` / `total_all`. That fits the total as an *additional modeled
group*: it re-enters the likelihood, double-counts the same events and
consumes a factor dimension. An aggregate group never touches the fit — it
pools the posterior that is already there.

The pooled effect is `sum(exp(mu_treated)) / sum(exp(mu))` over the member
groups: the total weighted by each group's own exposure, not the average of
the per-group percent changes, so a large group moves it more than a small
one. Member groups therefore need a shared denominator definition for the
summed exposure to mean anything. Specs apply after `aggregate_units`, so the
pooled group also covers the pooled units — the "all treated states, all
races" cell. The pooled group lands in every table and gets its own
`figures/<group>/` directory; it enters `interval.png` as an extra colored
series only when `interval_aggregates` is `true`, and never enters
`group_comparison.png`, which exists to contrast the fitted groups against
each other.

**Tables.** Every run writes `summary_table_by_unit.csv` (display-formatted:
counts, rates per `output.rate_normalizer` units of exposure (`denominator ×
time`, named by `output.denominator_label` / `output.denominator_time_unit`),
pre-formatted CIs, `*` for a two-sided
posterior p < 0.05) and `post_treatment_summary.csv` (the same estimands as
plain numeric columns, for joining and plotting). With the `gt` package
installed you also get `summary_table.html` and `summary_table_by_unit.html`,
which are the display tables rendered for publication — counts and rates under
their own spanners, one row group per unit.

Build one yourself from a draws frame:

```r
draws <- countsynth_draws(fit)
countsynth_gt_table(draws)                  # headline unit, one row per group
countsynth_gt_table(draws, by_unit = TRUE)  # every treated unit, grouped
gt::gtsave(countsynth_gt_table(draws, by_unit = TRUE), "summary.html")
```

The terminal prints the by-unit table only. `print_target_table: true` adds
the target unit's own table above it — its rows are already in the by-unit
table, so it is off by default.

**Reproducing older fits.** Settings that restore an earlier model —
`time_level: uncentered`, `disp_by: unit`, the default `disp_prior_rate`,
leaving `treatment_effects` or `rank_shrinkage` unset — restore the model, not
always its draws. Two rounds of numerical changes alter draws whatever the
settings:

- *2026-11-21:* the NB mass of a suppressed cell is computed in a form that
  stays accurate near the Poisson (NB fits with suppressed cells), and a
  sampled dispersion has a floor of 1e-10 and starts near the Poisson (fits
  with `sample_disp: true`).
- *2026-11-20:* cut stage 2 takes its NB concentration per cell, which rounds
  differently (NB cut fits).

Neither changes the posterior, apart from the floor, which drops about 1e-3 of
the default prior's mass, so converged fits agree to Monte Carlo error. The
2026-11-21 fixes also unfroze chains that used to get stuck, so an older fit
that failed the convergence gate may pass now. Other fits keep their draws.
Fits from before 2026-10-24 differ more: the missing-data rework of that date
changed the posterior itself for every fit with `adjust_for_missingness: true`,
the default, most where counts are small.

## 5. Results

`countsynth_run(cfg)` writes, per model type, per scale (and per rank when
more than one rank is requested):

```
<output_dir>/<type>/<rate|count>/[rank_<rank>/]
  raw_results/                               # for machines, not for reading
    {NB|Poisson}_{outcome}_{type}_{rank}_{rate|count}.csv
                                             # tidy draws (or .parquet)
    ..._convergence.json                     # gate: R-hat, ESS, divergences
    df_<type>.csv                            # the standardized long panel
    ..._draws.rds                            # if output.save_traces
  tables/                                    # the numbers
    summary_table_by_unit.csv                # display-formatted, per unit
    summary_table*.html                      # the same, via gt
    post_treatment_summary.csv               # numeric estimands + CIs
    expected_vs_observed.csv                 # per (unit, time, group) detail
  figures/                                   # what happened, if output.figures
    interval.png, group_comparison.png, raw_rate.png
    fit_<unit>.png, gap_<unit>.png
    <group>/                                 # per group, when a type has several
    te/                                      # treatment-effect figures
  model_diagnostics/                         # whether to believe the fit
    ppc_*.png, ppc_pvalues.csv               # posterior predictive checks
    ppc_te_mixed*.png                        # treated side: TE shrinkage
    rank_*.png, rank_*.csv                   # effective rank, under shrinkage
```

The four directories split by what you want from the output: the draws are
for machines and happen to be enormous, the tables and figures are the
result, and the diagnostics answer a different question — whether the fit is
worth reading at all — usually before you look at any of it. Everything a
rank produces sits under that rank, so a sweep gives complete parallel sets
rather than draws pooled at the top and figures nested below.

`rate` or `count` is chosen by whether the run had a denominator, which
changes what the estimates mean (see "Pct Change" above), not just which
columns appear. It is a directory rather than only a filename suffix because
everything under `figs/` has a fixed name: sharing one directory meant the
second run replaced the first one's tables and figures while both draws files
survived, which looks like nothing happened until you read the report. The
split also scopes `output.clean`, which wipes only the scale being written.

A failed gate is a warning, not a stop — artifacts are still written so you
can diagnose the run.

## Cut (modular) inference

In cut mode the baseline is fit on control cells only (stage 1), a set of
stage-1 draws is frozen as "cut components", and treatment effects are
estimated conditional on each (stage 2). This stops the treated cells from
informing the baseline surface.

```r
cfg  <- countsynth_example_config(
  model = countsynth_model_opts(
    types = list(total = countsynth_type("total", 3)),
    inference_mode = "cut"
  ),
  cut = countsynth_cut_opts(num_stage1_draws = 25, stage2_draws_per_component = 100)
)
cfit <- countsynth_cut_fit(countsynth_data(cfg), config = cfg)
summary(cfit)               # stage-1 gate + per-component table
draws <- countsynth_draws(cfit)  # pooled, with cut_component / stage1_* provenance
```

Cost scales as `num_stage1_draws` × the stage-2 run, so stage 2 is usually
configured much shorter than stage 1 via `cut.stage2_mcmc`. Retained draw
counts must be equal across components so that pooling weights them equally.
Seeds are derived from `mcmc.random_seed` unless you set `selection_seed` /
`stage2_seed` explicitly; `cut.stage2_mcmc` may not set a seed of its own.

### Fast stage 1 with ADVI

Stage 1 is the expensive half — the full factorization over every control
cell — and full MCMC on it can take hours. `stage1_method = "variational"`
runs Stan's ADVI there instead, turning that into minutes. Everything
downstream is unchanged: ADVI still yields draws of `mu_ctrl`, and the same
seeded, stratified selection promotes some of them to cut components.

```r
cfg <- countsynth_example_config(
  model = countsynth_model_opts(
    types = list(total = countsynth_type("total", 3)),
    inference_mode = "cut"
  ),
  cut = countsynth_cut_opts(
    num_stage1_draws = 25,
    stage1_method = "variational",
    stage1_variational = list(algorithm = "meanfield", draws = 1000)
  )
)
cfit <- countsynth_cut_fit(countsynth_data(cfg), config = cfg)
```

What you give up is real, and it is uncertainty rather than location.
Mean-field ADVI fits a factorized Gaussian in the unconstrained space, so it
understates marginal variance and drops posterior correlation between
baseline parameters. In cut mode that error propagates in one direction: the
stage-1 components span too narrow a range, so the pooled `te` posterior is
too narrow too and its intervals under-cover. Point estimates are usually
close; intervals are not trustworthy.

There is also no convergence gate to lean on — R-hat, ESS and divergences
are all chain-based quantities that ADVI simply does not have. The manifest
records this rather than papering over it:

- `manifest$stage1$converged` is `NA` (“not gated”), never `TRUE`/`FALSE`
- `manifest$stage1_gated` is `FALSE`, and `manifest$converged` then reflects
  only the stage-2 fits, which are still full MCMC and still gated
- `parameter_diagnostics()` and `countsynth_trace_plot()` error on a variational
  fit instead of returning a meaningless single-chain R-hat

CmdStan’s own run-specific complaints (“the variational approximation may be
poor”, “maximum number of iterations is reached”) are surfaced as R warnings.

Use ADVI to iterate on rank, priors, and data prep; re-run with
`stage1_method = "sample"` for anything you intend to report. The same switch
is available directly on a single fit as `countsynth_fit(..., method =
"variational")`.

## Treatment-effect covariates

By default the treatment effect is a group / unit / group:unit hierarchy,
which says how large the effect is but not what moves it. A
`treatment_effects` formula replaces that hierarchy with a regression
surface, in lme4-style syntax, shared by joint and cut inference:

```r
cfg <- countsynth_example_config(
  model = countsynth_model_opts(
    types = list(total = countsynth_type("total", 3)),
    treatment_effects = countsynth_te_opts(
      # Effect trending with time since treatment, plus a mediator, with
      # per-unit intercepts and slopes shrunk toward the surface.
      formula = ~ 1 + event_time + dist_change + (1 + event_time | unit),
      covariates = dist   # data frame or CSV, joined by unit / time / group
    )
  )
)
fit <- countsynth_fit(countsynth_data(cfg), config = cfg)

countsynth_te_regression_plot(fit, predictor = "event_time")            # surface
countsynth_te_regression_plot(fit, predictor = "event_time", by = "unit")  # by level
countsynth_te_coef_plot(fit, terms = "all")                             # forest
countsynth_te_coef_table(fit)                                           # summary
```

`event_time` (periods since the unit's first treated period), `time_idx`,
`group`, and `unit` are always available; covariates are joined onto the
exposed cells. All existing tables and figures are unchanged. Leaving
`treatment_effects` unset adds nothing to the model, down to the random-number
stream.

## License

MIT.
