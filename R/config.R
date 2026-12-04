# Config constructors + validation. Mirrors the pydantic v2 schema in the
# Python package (config.py): every constructor validates immediately, unknown
# fields are impossible by construction here and rejected by the YAML loader
# (config-yaml.R), and cross-field rules (outcomes XOR prefixes, cut requires
# model_treated, stage2 seed authority, aggregate-unit single selector) are
# enforced at build time so a bad config never reaches the sampler.

# Canonical figure names output$figures may select. Must stay in sync with the
# figure functions wired up in reports.R (the Python side derives this from
# PLOT_REGISTRY for the same no-drift reason). "te_regression" is the one
# exception: it needs the fit object (not just draws), so countsynth_run() renders
# it and countsynth_report() ignores it.
FIGURE_NAMES <- c(
  "unit_fit", "unit_gap", "raw_rate", "interval", "group_comparison", "ppc",
  "te_regression", "rank_shrinkage"
)

# Historical shapes of the Gamma(shape, shape) priors, carried over from the
# fertility application. Kept exact as defaults so a config that does not
# mention either prior keeps the priors earlier runs used.
DEFAULT_TIME_FAC_SHAPE <- 20   # unit-specific temporal basis
DEFAULT_TIME_FE_SHAPE <- 1     # common time level (Gamma(1, 1))

# Rate of the sampled NB dispersion's prior, sqrt(disp) ~ Exponential(rate),
# as hard-coded in joint.stan before it was an option. Kept as the default so
# a config that does not set it keeps the prior earlier fits used.
DEFAULT_DISP_PRIOR_RATE <- 100

# Lower bound on a sampled NB dispersion, so the concentration phi = 1 / disp
# stays at or below 1e10. Past phi ~1e12 Stan Math's NB2 gradient with respect
# to phi cancels to rounding (see joint.stan, where disp is declared). At the
# floor the NB is the Poisson to within a variance factor of 1 + 1e-10 * mu,
# and the default prior puts ~1e-3 of its mass below it.
DISP_FLOOR <- 1e-10

#' Gamma shape implied by an expected multiplicative swing
#'
#' Both temporal priors are `Gamma(shape, shape)`: mean 1, entering the
#' log-rate as `log(x)`, with `Var[log x] = trigamma(shape)` exactly. Asking
#' for a swing of `pct` percent means `sd(log x) = log1p(pct / 100)`, so the
#' shape solves `trigamma(shape) = log1p(pct / 100)^2`.
#'
#' Inverted numerically rather than via the usual `1 / sd^2` approximation:
#' that approximation is good above shape 10 or so (20.1 vs 20.6 at 25
#' percent) but is 28 percent off at shape 1, which is exactly where the
#' `time_fe` prior sits.
#'
#' @param pct Expected multiplicative variation, in percent. `NULL` returns
#'   `default_shape` unchanged.
#' @param default_shape Shape to return when `pct` is `NULL`.
#' @return The Gamma shape (and rate; they are equal).
#' @export
gamma_shape_from_pct <- function(pct, default_shape = DEFAULT_TIME_FAC_SHAPE) {
  if (is.null(pct)) {
    return(default_shape)
  }
  checkmate::assert_number(pct, lower = 1e-6, finite = TRUE)
  target <- log1p(pct / 100)^2
  # trigamma decreases from Inf at 0 to 0 at Inf, so the root is unique.
  stats::uniroot(
    function(s) trigamma(s) - target,
    interval = c(1e-8, 1e9), tol = .Machine$double.eps^0.5
  )$root
}

AGGREGATION_PERIODS <- c("monthly", "bimonthly", "quarterly", "yearly")

# Tuning knobs a variational (ADVI) stage-1 fit may set. cmdstanr's
# `variational()` also takes data / seed / refresh / message flags, but those
# are owned by the fitter (the seed comes from mcmc.seed) so they are not
# settable here.
VARIATIONAL_KEYS <- c(
  "algorithm", "iter", "grad_samples", "elbo_samples", "eta",
  "adapt_engaged", "adapt_iter", "tol_rel_obj", "eval_elbo",
  "output_samples", "draws"
)

# Every option group is its own constructor, which keeps 80-odd arguments from
# collapsing into one unreadable signature -- but it also meant an R script had
# to build objects the YAML loader lets you write as plain nested maps. These
# coercions close that gap: a named list is passed through the very same
# constructor, so nothing skips validation, and `countsynth_type(...)` and
# `list(...)` are interchangeable wherever one is expected.
coerce_countsynth <- function(x, ctor_name, class, field) {
  if (is.null(x) || inherits(x, class)) {
    return(x)
  }
  ctor <- get(ctor_name, envir = asNamespace("countsynth"))
  if (!is.list(x) || (length(x) > 0 && is.null(names(x)))) {
    cli::cli_abort(
      "{.field {field}} must be a {.fn {ctor_name}} object or a named list of
       its arguments."
    )
  }
  unknown <- setdiff(names(x), names(formals(ctor)))
  if (length(unknown) > 0) {
    cli::cli_abort(c(
      "Unknown {cli::qty(length(unknown))}name{?s} {.val {unknown}} in
       {.field {field}}.",
      i = "Valid arguments: {.val {setdiff(names(formals(ctor)), '...')}}."
    ))
  }
  do.call(ctor, x)
}

# The same, for a list of them (model types, outcomes, aggregate units).
coerce_countsynth_list <- function(x, ctor_name, class, field) {
  if (is.null(x)) {
    return(x)
  }
  if (!is.list(x)) {
    cli::cli_abort("{.field {field}} must be a list.")
  }
  nms <- names(x) %||% rep("", length(x))
  out <- lapply(seq_along(x), function(i) {
    label <- if (nzchar(nms[i])) {
      sprintf("%s$%s", field, nms[i])
    } else {
      sprintf("%s[[%d]]", field, i)
    }
    coerce_countsynth(x[[i]], ctor_name, class, label)
  })
  names(out) <- names(x)
  out
}

new_countsynth_class <- function(x, class) {
  structure(x, class = c(class, "list"))
}

#' Define one explicit outcome column
#'
#' @param outcome_col Name of the count column in the input CSV.
#' @param label Group label the outcome is reported under.
#' @param denominator_col Optional exposure/denominator column.
#' @return A `countsynth_outcome` spec.
#' @export
countsynth_outcome <- function(outcome_col, label, denominator_col = NULL) {
  checkmate::assert_string(outcome_col, min.chars = 1)
  checkmate::assert_string(label, min.chars = 1)
  checkmate::assert_string(denominator_col, min.chars = 1, null.ok = TRUE)
  new_countsynth_class(
    list(
      outcome_col = outcome_col, label = label,
      denominator_col = denominator_col
    ),
    "countsynth_outcome"
  )
}

#' Derive outcomes from shared column prefixes
#'
#' @param outcome_prefix Prefix of the count columns (e.g. `"births_"`);
#'   labels are the column names with the prefix stripped.
#' @param denominator_prefix Optional prefix of matching denominator columns.
#' @param include Optional character vector restricting which labels are kept.
#' @return A `countsynth_prefixes` spec.
#' @export
countsynth_prefixes <- function(outcome_prefix, denominator_prefix = NULL,
                           include = NULL) {
  checkmate::assert_string(outcome_prefix, min.chars = 1)
  checkmate::assert_string(denominator_prefix, min.chars = 1, null.ok = TRUE)
  checkmate::assert_character(
    include,
    min.len = 1, any.missing = FALSE, null.ok = TRUE
  )
  new_countsynth_class(
    list(
      outcome_prefix = outcome_prefix,
      denominator_prefix = denominator_prefix,
      include = include
    ),
    "countsynth_prefixes"
  )
}

#' Column roles and outcome definitions for the input data
#'
#' Exactly one of `outcomes` or `outcomes_from_prefixes` must be given.
#'
#' @param unit_col,time_col,treatment_col Column names for the panel unit,
#'   time period, and 0/1 treatment indicator.
#' @param outcomes A list of [countsynth_outcome()] specs.
#' @param outcomes_from_prefixes A [countsynth_prefixes()] spec.
#' @return A `countsynth_schema` object.
#' @export
countsynth_schema <- function(unit_col, time_col, treatment_col,
                         outcomes = NULL, outcomes_from_prefixes = NULL) {
  checkmate::assert_string(unit_col, min.chars = 1)
  checkmate::assert_string(time_col, min.chars = 1)
  checkmate::assert_string(treatment_col, min.chars = 1)
  if (is.null(outcomes) == is.null(outcomes_from_prefixes)) {
    cli::cli_abort(
      "schema must define exactly one of {.field outcomes} or {.field outcomes_from_prefixes}."
    )
  }
  if (!is.null(outcomes)) {
    outcomes <- coerce_countsynth_list(outcomes, "countsynth_outcome", "countsynth_outcome", "outcomes")
    checkmate::assert_list(outcomes, min.len = 1, types = "countsynth_outcome")
  }
  if (!is.null(outcomes_from_prefixes)) {
    outcomes_from_prefixes <- coerce_countsynth(
      outcomes_from_prefixes, "countsynth_prefixes", "countsynth_prefixes",
      "outcomes_from_prefixes"
    )
    checkmate::assert_class(outcomes_from_prefixes, "countsynth_prefixes")
  }
  new_countsynth_class(
    list(
      unit_col = unit_col, time_col = time_col, treatment_col = treatment_col,
      outcomes = outcomes, outcomes_from_prefixes = outcomes_from_prefixes
    ),
    "countsynth_schema"
  )
}

#' Temporal aggregation settings
#'
#' Two ways to coarsen the time axis, one of which must be chosen when
#' `enabled` is `TRUE`:
#'
#' * `period` bins by the **calendar**: rows are grouped by calendar month,
#'   two-month block, quarter, or year, so bins land on calendar boundaries
#'   (Q1 is always Jan-Mar) no matter when the panel starts. This assumes the
#'   input is monthly or finer.
#' * `n_periods` bins by **position**: every `n_periods` consecutive time
#'   points in the panel are combined, whatever the underlying resolution --
#'   daily, weekly, monthly, or an arbitrary integer index. Blocks are cut
#'   from the panel's sorted distinct times, so all units stay aligned. Use
#'   this when the data is not monthly, or when you want blocks anchored to
#'   the panel's own start rather than to the calendar.
#'
#' @param enabled Aggregate input rows into coarser periods?
#' @param period Calendar bin: one of `"monthly"`, `"bimonthly"`,
#'   `"quarterly"`, `"yearly"`. Mutually exclusive with `n_periods`.
#' @param n_periods Number of consecutive input periods to combine into one.
#'   Mutually exclusive with `period`. A trailing block with fewer than
#'   `n_periods` points is kept (and warned about); its shorter exposure is
#'   carried in `start_date`/`end_date`, so exposure-weighted rates stay
#'   correct.
#'
#' Within a block, counts are summed and the treatment indicator is max'd, so
#' a partly exposed block counts as exposed. The denominator is averaged when
#' it is a level standing through the period (population), and summed when
#' it is a per-period flow (births during the period). Which one is set by
#' `denominator_time_unit` in [countsynth_output_opts()]: `"none"` marks a flow.
#'
#' @section Warning -- prefer to aggregate before fitting:
#' Aggregating inside the package is a convenience, and it is easy to get
#' subtly wrong. Where you can, aggregate the data yourself before fitting,
#' check the result, and leave `enabled` off; every run that aggregates here
#' warns, and says what it did to your data. If you do use it, check:
#'
#' * **The denominator.** It is averaged unless `denominator_time_unit` is
#'   `"none"`. Births, conceptions or any other per-period flow must be summed;
#'   averaging them leaves every rate inflated by the block length.
#' * **Exposure.** A block is exposed if any period in it is, so a block that
#'   straddles a unit's start date mixes exposed and unexposed months into one
#'   exposed cell. Choose bins that line up with adoption where you can.
#' * **Suppressed periods.** A block pooling a suppressed period with others
#'   is censored on its summed range -- the observed periods' total plus the
#'   `suppression_range` once per suppressed period -- which is right only if
#'   the source suppressed each period on its own. This is the one thing that
#'   is hard to do by hand: a pre-aggregated block cannot say it contains a
#'   suppressed month (an `NA` there would be read as a lone suppressed count),
#'   so for suppressed data this option is the better route.
#' * **Gaps.** A block missing any of its input periods for some unit is an
#'   unbalanced panel: an error, or with `allow_unbalanced_panel` left out of
#'   the likelihood, never summed over the periods that are present.
#' * **Bins the data does not fill.** A bin cut short by the date window, or
#'   input coarser than the bin, is labelled with the dates the data actually
#'   covers, so person-time stays right; the warning lists them.
#' @export
countsynth_time_aggregation <- function(enabled = FALSE, period = NULL,
                                   n_periods = NULL) {
  checkmate::assert_flag(enabled)
  checkmate::assert_choice(period, AGGREGATION_PERIODS, null.ok = TRUE)
  checkmate::assert_int(n_periods, lower = 1, null.ok = TRUE)
  if (!is.null(period) && !is.null(n_periods)) {
    cli::cli_abort(
      "Set only one of {.field period} (calendar bins) and
       {.field n_periods} (combine N consecutive periods)."
    )
  }
  # Keeping the historical default here rather than in the signature means
  # `period`/`n_periods` can stay NULL-by-default and still be exclusive.
  if (enabled && is.null(period) && is.null(n_periods)) {
    period <- "bimonthly"
  }
  new_countsynth_class(
    list(enabled = enabled, period = period, n_periods = n_periods),
    "countsynth_time_aggregation"
  )
}

#' One model type: a set of groups fit independently at one or more ranks
#'
#' @param groups Character vector of group labels this type models. May
#'   include the synthetic `"total"` group (see `total_from` / `total_all`).
#' @param ranks_to_test Integer vector of factorization ranks to fit, one fit
#'   each, into `<type>/rank_<r>/`. Give this or `max_rank`, not both.
#' @param max_rank A single truncation to fit once and let the model prune
#'   below, rather than a set of ranks to compare. Requires
#'   [countsynth_rank_shrinkage_opts()] on the model, since without shrinkage
#'   nothing prunes and a truncation is only a rank by another name. Read
#'   `eff_rank` off the fit to see how much of it was used.
#' @param total_from Labels summed to build the synthetic `"total"` group.
#' @param total_all If `TRUE`, `"total"` sums every resolved outcome label.
#' @param exclude_units Units dropped before fitting this type.
#' @export
countsynth_type <- function(groups, ranks_to_test = NULL, max_rank = NULL,
                       total_from = NULL,
                       total_all = FALSE, exclude_units = NULL) {
  checkmate::assert_character(groups, min.len = 1, any.missing = FALSE)
  checkmate::assert_int(max_rank, lower = 1, null.ok = TRUE)
  if (is.null(ranks_to_test) == is.null(max_rank)) {
    cli::cli_abort(c(
      "A type needs exactly one of {.field ranks_to_test} and
       {.field max_rank}.",
      i = "{.field ranks_to_test} fits each rank separately and compares
           them; {.field max_rank} fits once and lets the shrinkage prune
           below the truncation."
    ))
  }
  if (!is.null(max_rank)) {
    ranks_to_test <- max_rank
  }
  checkmate::assert_integerish(
    ranks_to_test,
    lower = 1, min.len = 1, any.missing = FALSE
  )
  checkmate::assert_character(
    total_from,
    min.len = 1, any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_flag(total_all)
  checkmate::assert_character(exclude_units, any.missing = FALSE, null.ok = TRUE)
  new_countsynth_class(
    list(
      groups = groups, ranks_to_test = as.integer(ranks_to_test),
      # Downstream reads ranks_to_test either way; this only records which
      # field the user wrote, so model opts can require shrinkage and the
      # config print can say "max rank" rather than imply a sweep of one.
      max_rank = if (is.null(max_rank)) NULL else as.integer(max_rank),
      total_from = total_from, total_all = total_all,
      exclude_units = exclude_units
    ),
    "countsynth_type"
  )
}

#' Rank-shrinkage options: shrink unused factor components
#'
#' Turns the flat per-unit component weights into a two-level hierarchy over
#' the `R` candidate temporal curves -- the finite-dimensional form of a
#' hierarchical Dirichlet process. Each group gets a shared
#' component-popularity profile `group_weight[k]`, built by truncated
#' stick-breaking (`stick ~ Beta(1, group_weight_mass)`), and each unit's
#' weights are that profile perturbed multiplicatively and renormalized:
#' `softmax(log group_weight[k] + unit_weight_sd * z)` with `z` standard
#' normal.
#'
#' Two things follow. Components past the rank a group actually uses get
#' near-zero profile weight for *every* unit in it, so an over-specified rank
#' stops changing the fit -- pick a generous `R` once instead of sweeping.
#' And the prior amplitude of the low-rank term stops depending on `R`: under
#' the default `Dirichlet(1, ..., 1)`,
#' `E[sum_r unit_weight^2] = 2 / (R + 1)`, so the variance of the low-rank
#' term falls off like `1 / R` and [countsynth_model_opts()]'s
#' `factor_variation_pct` only means what it says at a fixed rank.
#'
#' The fit reports `eff_rank[k] = 1 / sum_r group_weight[k, r]^2` -- the
#' effective number of components group `k` occupies. If its posterior sits
#' well below `R` the truncation was generous enough; if it presses against
#' `R`, raise the rank and refit. See [countsynth_component_weight_plot()] and
#' [countsynth_rank_hyper_plot()].
#'
#' `NULL` in [countsynth_model_opts()] leaves the weights iid uniform on the
#' simplex; the Stan parameters this adds are then zero-size, so a fit is
#' unchanged draw for draw.
#'
#' @param group_mass_prior `Gamma(shape, rate)` prior on
#'   `group_weight_mass`, the DP mass behind the stick-breaking profile
#'   (`stick ~ Beta(1, mass)`). Smaller mass means a sparser profile: the
#'   implied effective rank is about `1 + mass`, so the default `c(2, 1)`
#'   (mean 2) centres it near three components and reaches about seven.
#' @param unit_sd_prior Half-normal prior scale for `unit_weight_sd`, the
#'   multiplicative spread of a unit's component loadings about its group's
#'   profile (a standard deviation on the log scale, so `0.5` is roughly a
#'   1.6-fold departure and `1` a 2.7-fold one). Near zero pins every unit to
#'   the shared profile, large lets each unit load on its own few components;
#'   it is sampled rather than fixed because how much cross-unit sharing the
#'   panel supports is exactly what is not known in advance. Default `1`.
#'
#'   Logistic-normal rather than the textbook HDP's
#'   `Dirichlet(conc * profile)` for a computational reason, not a modelling
#'   one: the Dirichlet form measured 5.4x slower on the bundled 51-unit
#'   fertility panel (1193s against 223s for 300 iterations at rank 8), at
#'   the same leapfrog count and with no divergences either way, because a
#'   Dirichlet whose concentration is itself sampled costs an `lgamma` and a
#'   `digamma` per component per unit on every gradient. It also needs a
#'   concentration floor to keep unused components off the simplex boundary,
#'   and no floor is both large enough to do that and small enough to keep
#'   the rank-invariance. A concentration `c` corresponds to `unit_sd_prior`
#'   near `sqrt(2 / c)`.
#' @return A `countsynth_rank_shrinkage_opts` object.
#' @export
countsynth_rank_shrinkage_opts <- function(group_mass_prior = c(2, 1),
                                      unit_sd_prior = 1) {
  checkmate::assert_numeric(
    group_mass_prior,
    lower = .Machine$double.xmin, finite = TRUE, any.missing = FALSE, len = 2,
    .var.name = "group_mass_prior"
  )
  checkmate::assert_number(
    unit_sd_prior, lower = .Machine$double.xmin, finite = TRUE
  )
  new_countsynth_class(
    list(
      group_mass_prior = as.numeric(group_mass_prior),
      unit_sd_prior = as.numeric(unit_sd_prior)
    ),
    "countsynth_rank_shrinkage_opts"
  )
}

#' Model options: likelihood family, model types, dispersion, treatment
#'
#' @param outcome_distribution `"NB"` or `"Poisson"`.
#' @param types Named list of [countsynth_type()] specs; names are the model-type
#'   labels (e.g. `"total"`, `"age"`).
#' @param nb_disp Fixed NB dispersion (concentration is `1/nb_disp`).
#' @param sample_disp Sample the dispersion instead of fixing it.
#' @param disp_by Where a sampled dispersion varies: `"group"` (default), one
#'   per group shared by every unit, or `"unit"`, one per unit shared by every
#'   group. Per group is better identified -- each is informed by every
#'   unit's cells rather than by one unit's handful of groups -- and lets the
#'   treated unit borrow its controls' noise level instead of estimating its
#'   own partly from its exposed cells, where the treatment effect competes
#'   for the same excess variance. `"unit"` is the historical form, the
#'   model sampled-dispersion fits had before this option existed. Ignored
#'   unless `sample_disp` is `TRUE`.
#' @param disp_prior_rate Rate of the prior on a sampled dispersion,
#'   `sqrt(disp) ~ Exponential(disp_prior_rate)`: a penalized-complexity prior
#'   shrinking toward the Poisson, with `P(disp > u) = exp(-rate * sqrt(u))`.
#'   To put probability `alpha` on an extra-Poisson CV above `cv`, set it to
#'   `-log(alpha) / cv`. The default 100 is the historical value and a strong
#'   one: `P(disp > 0.01) = 4.5e-5`, so a 10% extra-Poisson CV is all but
#'   ruled out, and where the low-rank factors can absorb unit-level noise
#'   that pushes residual variation into the factors rather than the
#'   dispersion. `10` puts 5% on a CV above 30%. The dispersion is also
#'   bounded above by 1, which truncates the prior noticeably only for rates
#'   below about 3. Ignored unless `sample_disp` is `TRUE`.
#' @param adjust_for_missingness Read an `NA` outcome as a suppressed count and
#'   integrate the likelihood over the values it could have been (see
#'   `suppression_range`). `FALSE` drops `NA` cells from the likelihood
#'   instead -- the right reading when they mean "not collected".
#' @param suppression_range Integer vector `c(lower, upper)`: the counts the
#'   source data suppresses, so that an `NA` outcome is known to lie in
#'   `lower:upper`. The default `c(1, 9)` is the US vital-statistics
#'   convention (CDC WONDER and NCHS hide counts of 1-9); set it to match your
#'   source, e.g. `c(1, 10)` or `c(0, 4)`. A cell that pools a suppressed
#'   count with others -- a time block or a synthetic `total` -- lies in the
#'   sum of its parts' ranges, and is censored on that. Ignored when
#'   `adjust_for_missingness` is `FALSE`.
#' @param model_treated Include the treatment-effect block.
#' @param inference_mode `NULL` (default joint), `"joint"`, or `"cut"`.
#' @param treatment_effects Optional [countsynth_te_opts()] object replacing the
#'   default treatment-effect hierarchy with a covariate regression surface
#'   (applies to both joint inference and cut stage 2). `NULL` keeps the
#'   legacy `(1 | group) + (1 | unit) + (1 | group:unit)` model.
#' @param factor_variation_pct Expected multiplicative variation of the
#'   low-rank temporal basis, in percent, setting the `Gamma(shape, shape)`
#'   prior on `time_fac` via [gamma_shape_from_pct()]. `NULL` (default)
#'   keeps the historical shape of 20, which corresponds to about 25 percent.
#'   Raise it for panels whose within-unit seasonality or volatility is larger
#'   than that; lower it for smooth series.
#' @param rank_shrinkage Optional [countsynth_rank_shrinkage_opts()] object
#'   shrinking unused factor components, so that an over-specified rank stops
#'   changing the fit. `NULL` (default) keeps the flat
#'   `Dirichlet(1, ..., 1)` weights, in which case results do depend on the
#'   rank chosen and should be checked by sweeping `ranks_to_test`.
#' @param time_level_variation_pct Expected multiplicative variation of the
#'   *common* time level (`time_fe`, shared by all units within a group), in
#'   percent: the spread of `log(time_fe)` across periods. `NULL` (default)
#'   keeps the historical spread, `sd(log time_fe) = 1.28` -- very diffuse, a
#'   central 95% range of x0.08 to x12.3 about the group's level. Under
#'   `time_level = "uncentered"` it sets the `Gamma(shape, shape)` prior as it
#'   always has; under `"centered"` it sets the sd of the centered (normal) log
#'   time level to the same value. The spread matches, the shape does not: the
#'   Gamma's log is left-skewed (x0.045 to x6.6 about its geometric mean at
#'   the default), the centered prior symmetric.
#' @param time_level How the common time level is identified against the
#'   unit levels. The likelihood sees only `log(time_fe) + unit_fe_mu`, and
#'   `unit_fe_mu` has a flat prior, so the overall level of `time_fe` is not
#'   identified by the data -- the normalization problem two-way fixed
#'   effects has. `"centered"` (default) resolves it the way TWFE does:
#'   `log(time_fe)` sums to zero over periods within each group, so
#'   `unit_fe_mu` owns the level and `time_fe` is each period relative to the
#'   group's geometric mean. `"uncentered"` is the historical
#'   parameterization, where only `time_fe`'s Gamma prior separates the two:
#'   the model fits had before centering became the default (for which of
#'   them it also reproduces draw for draw, see the README's "Reproducing
#'   older fits"). Neither changes `mu_ctrl` or any reported estimand, which
#'   do not depend on where the level sits. What changes is sampling: on the
#'   bundled panel the uncentered ridge correlated at -0.97 to -0.99 and kept
#'   the sampler at its tree-depth cap, and centering cut gradient
#'   evaluations per iteration 2-5x at equal or better ESS of `mu_ctrl`.
#' @export
countsynth_model_opts <- function(outcome_distribution = "NB", types = list(),
                             nb_disp = 1e-4, sample_disp = FALSE,
                             disp_by = c("group", "unit"),
                             disp_prior_rate = DEFAULT_DISP_PRIOR_RATE,
                             adjust_for_missingness = TRUE,
                             suppression_range = DEFAULT_SUPPRESSION_RANGE,
                             model_treated = TRUE, inference_mode = NULL,
                             treatment_effects = NULL,
                             factor_variation_pct = NULL,
                             time_level_variation_pct = NULL,
                             rank_shrinkage = NULL,
                             time_level = c("centered", "uncentered")) {
  time_level <- match.arg(time_level)
  disp_by <- match.arg(disp_by)
  checkmate::assert_choice(outcome_distribution, c("NB", "Poisson"))
  types <- coerce_countsynth_list(types, "countsynth_type", "countsynth_type", "types")
  checkmate::assert_list(types, types = "countsynth_type")
  if (length(types) > 0) {
    checkmate::assert_names(names(types), type = "unique")
  }
  checkmate::assert_number(nb_disp, lower = .Machine$double.xmin)
  checkmate::assert_flag(sample_disp)
  checkmate::assert_number(disp_prior_rate, lower = .Machine$double.xmin, finite = TRUE)
  checkmate::assert_flag(adjust_for_missingness)
  checkmate::assert_integerish(
    suppression_range,
    lower = 0, len = 2, any.missing = FALSE
  )
  suppression_range <- as.integer(suppression_range)
  if (suppression_range[[2]] < suppression_range[[1]]) {
    cli::cli_abort(
      "{.field model.suppression_range} must be {.code c(lower, upper)} with
       lower <= upper; got {.val {suppression_range}}."
    )
  }
  checkmate::assert_flag(model_treated)
  checkmate::assert_choice(inference_mode, c("joint", "cut"), null.ok = TRUE)
  if (identical(inference_mode, "cut") && !model_treated) {
    cli::cli_abort(
      "{.field model.inference_mode}='cut' requires {.field model_treated}=TRUE
       (the cut model estimates treatment effects)."
    )
  }
  if (sample_disp && outcome_distribution == "Poisson") {
    cli::cli_abort(
      "{.field model.sample_disp}=TRUE requires {.field outcome_distribution}='NB'."
    )
  }
  checkmate::assert_number(
    factor_variation_pct,
    lower = 1e-6, finite = TRUE, null.ok = TRUE
  )
  checkmate::assert_number(
    time_level_variation_pct,
    lower = 1e-6, finite = TRUE, null.ok = TRUE
  )
  # `TRUE` / `FALSE` are the natural shorthand for "on at the defaults" /
  # "off", and the YAML loader accepts the same, so honour them here too.
  if (is.logical(rank_shrinkage) && length(rank_shrinkage) == 1 &&
    !is.na(rank_shrinkage)) {
    rank_shrinkage <- if (rank_shrinkage) countsynth_rank_shrinkage_opts() else NULL
  }
  rank_shrinkage <- coerce_countsynth(
    rank_shrinkage, "countsynth_rank_shrinkage_opts", "countsynth_rank_shrinkage_opts",
    "rank_shrinkage"
  )
  checkmate::assert_class(treatment_effects, "countsynth_te_opts", null.ok = TRUE)
  if (!is.null(treatment_effects) && !is.null(treatment_effects$formula) &&
    !model_treated) {
    cli::cli_abort(
      "{.field model.treatment_effects} requires {.field model_treated}=TRUE."
    )
  }
  # A truncation nothing prunes below is just a rank, and a generous one
  # fitted flat is the single worst combination: every unused component is
  # sampled at full weight. Catch it here rather than let it run.
  max_rank_types <- names(types)[vapply(
    types, function(tp) !is.null(tp$max_rank), logical(1)
  )]
  if (length(max_rank_types) > 0 && is.null(rank_shrinkage)) {
    cli::cli_abort(c(
      "{.field max_rank} needs {.field model.rank_shrinkage}
       (type{?s} {.val {max_rank_types}}).",
      i = "Without shrinkage nothing prunes below the truncation, so
           {.field max_rank} would just be a rank -- and a generous one
           fitted flat costs accuracy and time.",
      i = "Set {.code rank_shrinkage: true}, or use {.field ranks_to_test}
           to sweep ranks instead."
    ))
  }
  new_countsynth_class(
    list(
      outcome_distribution = outcome_distribution, types = types,
      nb_disp = nb_disp, sample_disp = sample_disp, disp_by = disp_by,
      disp_prior_rate = disp_prior_rate,
      adjust_for_missingness = adjust_for_missingness,
      suppression_range = suppression_range,
      model_treated = model_treated, inference_mode = inference_mode,
      treatment_effects = treatment_effects,
      factor_variation_pct = factor_variation_pct,
      time_level_variation_pct = time_level_variation_pct,
      rank_shrinkage = rank_shrinkage,
      time_level = time_level
    ),
    "countsynth_model_opts"
  )
}

#' Convergence-gate thresholds
#'
#' A parameter PASSes below `rhat_warn` with ESS at/above `ess_min`; FAILs at/
#' above `rhat_fail` or below `ess_min * ess_fail_fraction`; WARNs in between.
#' ESS is `min(bulk, tail)` per parameter.
#'
#' Divergent transitions are gated separately, as a rate over the retained
#' draws rather than a raw count, so the threshold does not drift as the
#' sampling length changes. `divergence_fail_fraction = 0` restores the
#' zero-divergence rule.
#' @param rhat_warn,rhat_fail,ess_min,ess_fail_fraction Gate thresholds.
#' @param divergence_fail_fraction Largest share of retained transitions that
#'   may be divergent while still counting as converged.
#' @export
countsynth_convergence <- function(rhat_warn = 1.01, rhat_fail = 1.05,
                              ess_min = 400, ess_fail_fraction = 0.25,
                              divergence_fail_fraction = 0.01) {
  checkmate::assert_number(rhat_warn, lower = 1)
  checkmate::assert_number(rhat_fail, lower = 1)
  checkmate::assert_number(ess_min, lower = 0)
  checkmate::assert_number(ess_fail_fraction, lower = 0, upper = 1)
  checkmate::assert_number(divergence_fail_fraction, lower = 0, upper = 1)
  new_countsynth_class(
    list(
      rhat_warn = rhat_warn, rhat_fail = rhat_fail,
      ess_min = ess_min, ess_fail_fraction = ess_fail_fraction,
      divergence_fail_fraction = divergence_fail_fraction
    ),
    "countsynth_convergence"
  )
}

#' MCMC options
#'
#' Names follow cmdstanr conventions; the YAML loader translates the Python
#' names (`num_warmup` -> `iter_warmup`, `num_samples` -> `iter_sampling`,
#' `thinning` -> `thin`, `target_accept` -> `adapt_delta`,
#' `random_seed` -> `seed`).
#'
#' @param auto_parallelism Choose chains/parallelism from available cores.
#' @param max_chains Chain cap under `auto_parallelism`.
#' @param chains,parallel_chains Manual chain settings (used when
#'   `auto_parallelism = FALSE`; both default to 4 / sequential).
#' @param iter_warmup,iter_sampling,thin Warmup / sampling iterations and
#'   retention stride (both implementations run `iter_sampling` post-warmup
#'   iterations and retain `iter_sampling / thin`).
#' @param adapt_delta NUTS target acceptance probability in (0, 1).
#' @param max_treedepth NUTS maximum tree depth (default 10, Stan's own).
#'   Each level doubles the most leapfrog steps a single iteration may take,
#'   so it is the remedy when the run reports a large share of transitions at
#'   the cap -- at up to twice the cost per iteration for each level added.
#'   Raising `adapt_delta` does the opposite: it shrinks the step size, so
#'   trajectories need more steps and hit the cap more often.
#' @param seed Base RNG seed (cut-mode stage seeds derive from it).
#' @param progress Show sampler progress.
#' @param backend What runs the Stan programs: `"cmdstan"` (the default,
#'   through cmdstanr) or `"stanli"`, which interprets the same programs
#'   with no C++ compilation and keeps the draws in memory. Both run Stan's
#'   NUTS on the same log density; stanli's gradients measured about 2x
#'   faster on the bundled panels. It covers both cut stages; an ADVI stage
#'   1 still runs on CmdStan. Needs the 'stanli' package from
#'   <https://seantalts.r-universe.dev> and its runtime
#'   (`stanli::stanli_install()`).
#' @param gate_params Parameter-name prefixes the convergence gate is
#'   restricted to (divergences always count run-wide). Defaults to
#'   `c("mu_ctrl", "te")` -- the counterfactual surface and the treatment
#'   effect, which is what the reported estimands are built from. Pass a wider
#'   vector to gate on more, or `"all"` to gate on every diagnosable variable
#'   (the behaviour before this became a default). [parameter_diagnostics()]
#'   always reports every variable regardless.
#' @param convergence A [countsynth_convergence()] object.
#' @export
countsynth_mcmc_opts <- function(auto_parallelism = TRUE, max_chains = 4,
                            chains = NULL, parallel_chains = NULL,
                            iter_warmup = 1000, iter_sampling = 2500,
                            thin = 1, adapt_delta = 0.8, seed = 8675309,
                            progress = TRUE, max_treedepth = 10,
                            backend = c("cmdstan", "stanli"),
                            gate_params = DEFAULT_GATE_PARAMS,
                            convergence = countsynth_convergence()) {
  checkmate::assert_flag(auto_parallelism)
  checkmate::assert_int(max_chains, lower = 1)
  checkmate::assert_int(chains, lower = 1, null.ok = TRUE)
  checkmate::assert_int(parallel_chains, lower = 1, null.ok = TRUE)
  checkmate::assert_int(iter_warmup, lower = 1)
  checkmate::assert_int(iter_sampling, lower = 1)
  checkmate::assert_int(thin, lower = 1)
  checkmate::assert_number(adapt_delta)
  if (adapt_delta <= 0 || adapt_delta >= 1) {
    cli::cli_abort("{.field adapt_delta} must be strictly between 0 and 1.")
  }
  checkmate::assert_int(seed)
  checkmate::assert_flag(progress)
  checkmate::assert_int(max_treedepth, lower = 1)
  backend <- match.arg(backend)
  # Resolve here rather than relying on the signature default: the YAML
  # loader passes gate_params = NULL explicitly when the key is absent, and an
  # explicit NULL skips an R default.
  gate_params <- gate_params %||% DEFAULT_GATE_PARAMS
  checkmate::assert_character(gate_params, min.len = 1, any.missing = FALSE)
  convergence <- coerce_countsynth(
    convergence, "countsynth_convergence", "countsynth_convergence", "convergence"
  )
  checkmate::assert_class(convergence, "countsynth_convergence")
  new_countsynth_class(
    list(
      auto_parallelism = auto_parallelism, max_chains = as.integer(max_chains),
      chains = if (is.null(chains)) NULL else as.integer(chains),
      parallel_chains = if (is.null(parallel_chains)) NULL else as.integer(parallel_chains),
      iter_warmup = as.integer(iter_warmup),
      iter_sampling = as.integer(iter_sampling), thin = as.integer(thin),
      adapt_delta = adapt_delta, seed = as.integer(seed), progress = progress,
      max_treedepth = as.integer(max_treedepth), backend = backend,
      gate_params = gate_params, convergence = convergence
    ),
    "countsynth_mcmc_opts"
  )
}

#' One synthetic reporting-only aggregate unit
#'
#' Exactly one of `include_treated_units`, `include_all_units`, or
#' `include_units` must select the member units.
#'
#' @param unit Name of the synthetic unit.
#' @param include_treated_units,include_all_units Selector flags.
#' @param include_units Explicit member unit names.
#' @param exclude_units Units removed after selection.
#' @param strict Error (instead of warn) when a listed unit is absent.
#' @param overwrite Replace an existing unit of the same name.
#' @export
countsynth_aggregate_unit <- function(unit, include_treated_units = FALSE,
                                 include_all_units = FALSE,
                                 include_units = NULL, exclude_units = NULL,
                                 strict = FALSE, overwrite = FALSE) {
  checkmate::assert_string(unit, min.chars = 1)
  checkmate::assert_flag(include_treated_units)
  checkmate::assert_flag(include_all_units)
  checkmate::assert_character(
    include_units,
    min.len = 1, any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_character(exclude_units, any.missing = FALSE, null.ok = TRUE)
  checkmate::assert_flag(strict)
  checkmate::assert_flag(overwrite)
  active <- c(
    include_treated_units = include_treated_units,
    include_all_units = include_all_units,
    include_units = !is.null(include_units)
  )
  if (sum(active) != 1) {
    cli::cli_abort(
      "aggregate unit {.val {unit}} must have exactly one include selector;
       got {.val {names(active)[active]}}."
    )
  }
  new_countsynth_class(
    list(
      unit = unit, include_treated_units = include_treated_units,
      include_all_units = include_all_units, include_units = include_units,
      exclude_units = exclude_units, strict = strict, overwrite = overwrite
    ),
    "countsynth_aggregate_unit"
  )
}

#' One synthetic reporting-only aggregate group
#'
#' The group-axis counterpart to [countsynth_aggregate_unit()]: pools two or
#' more of the fitted groups into a synthetic one so the report can show the
#' implied total behind a by-race, by-age or by-cause split. Reporting only --
#' it never enters the fit (contrast `total_from` / `total_all` in the data
#' schema, which fit `"total"` as an additional modeled group).
#'
#' Exactly one of `include_all_groups` or `include_groups` must select the
#' member groups. There is no treated-group selector: treatment varies over
#' units and time, not over groups.
#'
#' @param group Name of the synthetic group.
#' @param include_all_groups Pool every group present in the draws.
#' @param include_groups Explicit member group names.
#' @param exclude_groups Groups removed after selection.
#' @param strict Error (instead of warn) when a listed group is absent.
#' @param overwrite Replace an existing group of the same name.
#' @export
countsynth_aggregate_group <- function(group, include_all_groups = FALSE,
                                       include_groups = NULL,
                                       exclude_groups = NULL,
                                       strict = FALSE, overwrite = FALSE) {
  checkmate::assert_string(group, min.chars = 1)
  checkmate::assert_flag(include_all_groups)
  checkmate::assert_character(
    include_groups,
    min.len = 1, any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_character(exclude_groups, any.missing = FALSE, null.ok = TRUE)
  checkmate::assert_flag(strict)
  checkmate::assert_flag(overwrite)
  active <- c(
    include_all_groups = include_all_groups,
    include_groups = !is.null(include_groups)
  )
  if (sum(active) != 1) {
    cli::cli_abort(
      "aggregate group {.val {group}} must have exactly one include selector;
       got {.val {names(active)[active]}}."
    )
  }
  new_countsynth_class(
    list(
      group = group, include_all_groups = include_all_groups,
      include_groups = include_groups, exclude_groups = exclude_groups,
      strict = strict, overwrite = overwrite
    ),
    "countsynth_aggregate_group"
  )
}

normalize_figures <- function(v) {
  if (is.logical(v) && length(v) == 1 && !is.na(v)) {
    return(if (v) sort(FIGURE_NAMES) else character())
  }
  if (is.character(v) && length(v) == 1 && v %in% c("all", "none")) {
    return(if (v == "all") sort(FIGURE_NAMES) else character())
  }
  if (is.character(v) || (is.list(v) && all(vapply(v, is.character, logical(1))))) {
    v <- as.character(v)
    unknown <- setdiff(v, FIGURE_NAMES)
    if (length(unknown) > 0) {
      cli::cli_abort(c(
        "output.figures contains unknown figure name{?s} {.val {unknown}}.",
        i = "Valid names: {.val {sort(FIGURE_NAMES)}}."
      ))
    }
    return(v)
  }
  cli::cli_abort(
    "output.figures must be TRUE/FALSE, 'all', 'none', or a character vector
     of figure names."
  )
}

#' Output options: figures, tables, reporting/PPC filters
#'
#' @param figures `TRUE`/`FALSE`, `"all"`/`"none"`, or a character vector of
#'   figure names from `r toString(FIGURE_NAMES)`. Tables always render.
#' @param clean Remove the per-type output dir before writing.
#' @param save_traces Save full posterior draws (RDS via \pkg{posterior}).
#' @param target_unit Unit highlighted in tables and per-unit figures.
#' @param report_groups Restrict per-unit figures to these groups.
#' @param fit_gap_per_unit Also render fit/gap for every treated unit
#'   (restricted to the `"total"` group).
#' @param print_tables,print_target_table Terminal-table switches.
#'   `print_target_table` adds the target unit's own table above the by-unit
#'   one; its rows are already in the by-unit table, so it defaults to off.
#' @param html_tables Also write the `gt` HTML summary tables.
#' @param aggregate_units List of [countsynth_aggregate_unit()] specs.
#' @param aggregate_groups List of [countsynth_aggregate_group()] specs:
#'   reporting-only groups pooling two or more of the fitted groups, so the
#'   tables and per-group figures also carry the implied total behind a
#'   by-race or by-age split. Needs at least two groups to do anything; a
#'   spec that resolves to fewer is skipped with a warning. Like the pooled
#'   units, they appear in `interval.png` only when `interval_aggregates` is
#'   `TRUE` -- a pooled group shares every draw with the groups it covers.
#' @param ppc_units,ppc_exclude_units Unit filters for the PPC suite.
#' @param ppc_acf_lags Integer lags for the ACF check (default 1).
#' @param ppc_unit_corr_max_time Cutoff date for the unit-correlation check.
#' @param draws_format `"csv"` or `"parquet"` for the draws artifact.
#' @param rate_normalizer Reported rates are per this many units of exposure
#'   (default 1000). Purely a display scale: it cancels out of every
#'   percent-change figure and only sets the scale of the rate columns and
#'   the rate-difference axis.
#' @param denominator_label Noun for one unit of the denominator --
#'   `"person"`, `"birth"`, `"vehicle-mile"`, whatever your denominator
#'   column counts. Combined with `denominator_time_unit` to name the
#'   exposure ("person-years"), which labels the rate columns and axes.
#'   Defaults to the neutral `"denominator"`, since the package has no way to
#'   know what yours measures. Singular reads best, but an already-plural
#'   noun is taken as given rather than pluralized twice.
#' @param rate_label Complete text for the rate label, used verbatim in place
#'   of the composed "Rate per 10,000 births" -- set it to say what the
#'   numerator counts, e.g. `"deaths per 10,000 births"`. It labels the rate
#'   spanner in the summary tables, the rate axis in the fit figures, and the
#'   rate-difference axis in the interval plot. Display only, and unchecked:
#'   `rate_normalizer` and `denominator_time_unit` still set the numbers, so
#'   a label quoting a different scale will contradict them. `NULL` (default)
#'   composes the text from the parts.
#' @param denominator_time_unit Time unit the denominator is weighted by when
#'   forming exposure: one of `"year"` (default), `"month"`, `"week"`,
#'   `"day"`, or `"none"`. This is part of the quantity, not decoration --
#'   rates are counts per `denominator * time`, so changing it changes the
#'   numbers. Use `"none"` when the denominator is itself a per-period flow
#'   (births *during* each quarter) rather than a level standing through the
#'   period (population), since time-weighting a flow double-counts the
#'   period length. The same setting decides how [countsynth_time_aggregation()]
#'   combines the denominator within a block: `"none"` sums it, like the
#'   counts, and every other unit averages it.
#' @param denominator_may_be_affected The model treats the denominator as a
#'   fixed, treatment-unaffected exposure: `mu_ctrl` bakes in
#'   `log(denominator)` as a constant offset, so "Expected"/"Pct Change" are
#'   the counterfactual count conditional on the *observed* denominator, not
#'   a counterfactual where the denominator itself is also allowed to vary.
#'   That's usually fine (e.g. population as the denominator for a mortality
#'   rate), but not when treatment could plausibly change the denominator
#'   too (e.g. births as the denominator for an infant mortality rate, when
#'   the exposure could also change the number of births). `TRUE` (the
#'   default) surfaces that caveat in the printed report and the `gt`
#'   tables; it changes no computation. Set `FALSE` only once you've
#'   confirmed the denominator is exogenous to treatment, to quiet the
#'   caveat -- the default errs toward showing it, since a user who doesn't
#'   already know about the issue has no reason to go looking for a flag to
#'   turn it on.
#' @export
countsynth_output_opts <- function(figures = FALSE, clean = FALSE,
                              save_traces = FALSE, target_unit = NULL,
                              report_groups = NULL, fit_gap_per_unit = FALSE,
                              interval_aggregates = TRUE,
                              print_tables = TRUE, print_target_table = FALSE,
                              html_tables = TRUE,
                              aggregate_units = NULL,
                              aggregate_groups = NULL, ppc_units = NULL,
                              ppc_exclude_units = NULL, ppc_acf_lags = NULL,
                              ppc_unit_corr_max_time = NULL,
                              draws_format = "csv",
                              rate_normalizer = 1000,
                              denominator_label = "denominator",
                              denominator_time_unit = "year",
                              rate_label = NULL,
                              denominator_may_be_affected = TRUE) {
  figures <- normalize_figures(figures)
  checkmate::assert_flag(clean)
  checkmate::assert_flag(save_traces)
  checkmate::assert_string(target_unit, min.chars = 1, null.ok = TRUE)
  checkmate::assert_character(
    report_groups,
    min.len = 1, any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_flag(fit_gap_per_unit)
  checkmate::assert_flag(interval_aggregates)
  checkmate::assert_flag(print_tables)
  checkmate::assert_flag(print_target_table)
  checkmate::assert_flag(html_tables)
  checkmate::assert_number(rate_normalizer, lower = .Machine$double.eps)
  checkmate::assert_string(denominator_label, min.chars = 1)
  checkmate::assert_choice(denominator_time_unit, DENOMINATOR_TIME_UNITS)
  checkmate::assert_string(rate_label, min.chars = 1, null.ok = TRUE)
  checkmate::assert_flag(denominator_may_be_affected)
  aggregate_units <- coerce_countsynth_list(
    aggregate_units, "countsynth_aggregate_unit", "countsynth_aggregate_unit",
    "aggregate_units"
  )
  checkmate::assert_list(
    aggregate_units,
    types = "countsynth_aggregate_unit", null.ok = TRUE
  )
  aggregate_groups <- coerce_countsynth_list(
    aggregate_groups, "countsynth_aggregate_group", "countsynth_aggregate_group",
    "aggregate_groups"
  )
  checkmate::assert_list(
    aggregate_groups,
    types = "countsynth_aggregate_group", null.ok = TRUE
  )
  checkmate::assert_character(ppc_units, any.missing = FALSE, null.ok = TRUE)
  checkmate::assert_character(
    ppc_exclude_units,
    any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_integerish(
    ppc_acf_lags,
    lower = 1, any.missing = FALSE, null.ok = TRUE
  )
  checkmate::assert_string(ppc_unit_corr_max_time, null.ok = TRUE)
  checkmate::assert_choice(draws_format, c("csv", "parquet"))
  new_countsynth_class(
    list(
      figures = figures, clean = clean, save_traces = save_traces,
      target_unit = target_unit, report_groups = report_groups,
      fit_gap_per_unit = fit_gap_per_unit,
      interval_aggregates = interval_aggregates, print_tables = print_tables,
      print_target_table = print_target_table, html_tables = html_tables,
      aggregate_units = aggregate_units,
      aggregate_groups = aggregate_groups, ppc_units = ppc_units,
      ppc_exclude_units = ppc_exclude_units,
      ppc_acf_lags = if (is.null(ppc_acf_lags)) NULL else as.integer(ppc_acf_lags),
      ppc_unit_corr_max_time = ppc_unit_corr_max_time,
      draws_format = draws_format,
      rate_normalizer = rate_normalizer,
      denominator_label = denominator_label,
      denominator_time_unit = denominator_time_unit,
      rate_label = rate_label,
      denominator_may_be_affected = denominator_may_be_affected
    ),
    "countsynth_output_opts"
  )
}

#' Two-stage cut-posterior settings
#'
#' @param num_stage1_draws Stage-1 posterior draws promoted to cut components.
#' @param stage2_draws_per_component Retained draws per component after evenly
#'   strided output thinning (`NULL` keeps all; counts must be equal across
#'   components so pooling weights them equally).
#' @param selection_seed Seed for the chain-stratified stage-1 draw selection
#'   (default `seed + 2`).
#' @param stage2_seed Base seed for stage-2 sampling (default `seed + 3`;
#'   component `i` runs at `stage2_seed + i`).
#' @param stage2_mcmc Named list shallow-merged over the top-level MCMC options
#'   for stage 2 (accepts both R and Python key names; must not set the seed --
#'   `stage2_seed` is the authority).
#' @param stage1_method How stage 1 is fit: `"sample"` (NUTS, the default) or
#'   `"variational"` (Stan's ADVI). ADVI turns a stage-1 fit that takes hours
#'   into one that takes minutes, at the cost of an approximation: mean-field
#'   ADVI understates posterior variance and ignores posterior correlations,
#'   so the stage-1 components it hands to stage 2 are drawn from too narrow a
#'   spread and the pooled cut posterior for `te` comes out over-confident.
#'   There is also no R-hat / ESS / divergence gate for a variational fit, so
#'   `manifest$stage1$converged` is `NA` rather than `TRUE`/`FALSE`. Use it to
#'   iterate; re-run with `"sample"` for results you intend to report.
#' @param stage1_variational Named list of ADVI tuning arguments passed to
#'   cmdstanr's `variational()` -- any of
#'   `r toString(VARIATIONAL_KEYS)`. The seed is not settable here (stage 1
#'   runs at `mcmc$seed`, as it does under `"sample"`). Ignored when
#'   `stage1_method = "sample"`.
#' @export
countsynth_cut_opts <- function(num_stage1_draws = 25,
                           stage2_draws_per_component = 100,
                           selection_seed = NULL, stage2_seed = NULL,
                           stage2_mcmc = NULL, stage1_method = "sample",
                           stage1_variational = NULL) {
  checkmate::assert_int(num_stage1_draws, lower = 1)
  checkmate::assert_int(stage2_draws_per_component, lower = 1, null.ok = TRUE)
  checkmate::assert_int(selection_seed, null.ok = TRUE)
  checkmate::assert_int(stage2_seed, null.ok = TRUE)
  checkmate::assert_list(stage2_mcmc, names = "unique", null.ok = TRUE)
  checkmate::assert_choice(stage1_method, c("sample", "variational"))
  checkmate::assert_list(stage1_variational, names = "unique", null.ok = TRUE)
  if (!is.null(stage2_mcmc) &&
    any(c("random_seed", "seed") %in% names(stage2_mcmc))) {
    cli::cli_abort(
      "cut.stage2_mcmc must not set the seed; {.field cut.stage2_seed} is the
       Stage-2 seed authority."
    )
  }
  if (!is.null(stage1_variational)) {
    unknown <- setdiff(names(stage1_variational), VARIATIONAL_KEYS)
    if (length(unknown) > 0) {
      cli::cli_abort(c(
        "Unknown {cli::qty(length(unknown))}key{?s} {.val {unknown}} in
         {.field cut.stage1_variational}.",
        i = "Valid keys: {.val {VARIATIONAL_KEYS}}."
      ))
    }
    if (identical(stage1_method, "sample")) {
      cli::cli_warn(
        "{.field cut.stage1_variational} is ignored because
         {.field cut.stage1_method} is {.val sample}."
      )
    }
  }
  new_countsynth_class(
    list(
      num_stage1_draws = as.integer(num_stage1_draws),
      stage2_draws_per_component =
        if (is.null(stage2_draws_per_component)) {
          NULL
        } else {
          as.integer(stage2_draws_per_component)
        },
      selection_seed = if (is.null(selection_seed)) NULL else as.integer(selection_seed),
      stage2_seed = if (is.null(stage2_seed)) NULL else as.integer(stage2_seed),
      stage2_mcmc = stage2_mcmc,
      stage1_method = stage1_method,
      stage1_variational = stage1_variational
    ),
    "countsynth_cut_opts"
  )
}

#' Top-level countsynth configuration
#'
#' Anywhere a `countsynth_*` options object is expected -- here and in
#' [countsynth_schema()], [countsynth_model_opts()], [countsynth_mcmc_opts()] and
#' [countsynth_output_opts()] -- a plain **named list** of that constructor's
#' arguments is accepted and passed through the constructor itself. Validation
#' and defaults are identical either way, and an unrecognized name is an error
#' rather than a silently ignored option, so the list form is a shorthand
#' rather than a way around the checks. Use the constructors for argument
#' completion, or lists for a single call shaped like the YAML config.
#'
#' @param input_file Path to the input CSV.
#' @param output_dir Directory run artifacts are written to.
#' @param schema A [countsynth_schema()] object, or a named list of its arguments.
#' @param model A [countsynth_model_opts()] object, or a named list of its arguments.
#' @param mcmc A [countsynth_mcmc_opts()] object, or a named list of its arguments.
#' @param output A [countsynth_output_opts()] object, or a named list of its arguments.
#' @param cut A [countsynth_cut_opts()] object, a named list, or `NULL`.
#' @param date_format `"auto"` or a `strptime` format for the time column.
#' @param start_date,end_date Optional date filter; `start_date` inclusive,
#'   `end_date` **exclusive**.
#' @param time_aggregation A [countsynth_time_aggregation()] object, or a named
#'   list of its arguments.
#' @param allow_unbalanced_panel Leave structurally absent (unit, time) cells
#'   out of the likelihood instead of erroring. A cell with no row was never
#'   reported, which is not a suppressed count, so it gets no censoring term.
#'   Under time aggregation, a block missing any of its input periods counts
#'   as absent too.
#' @param outcome Optional label used in draws filenames (falls back to the
#'   outcome prefix, then `"outcome"`).
#' @return A validated `countsynth_config` object.
#' @export
countsynth_config <- function(input_file, output_dir, schema,
                         model = countsynth_model_opts(),
                         mcmc = countsynth_mcmc_opts(),
                         output = countsynth_output_opts(),
                         cut = NULL,
                         date_format = "auto", start_date = NULL,
                         end_date = NULL,
                         time_aggregation = countsynth_time_aggregation(),
                         allow_unbalanced_panel = FALSE, outcome = NULL) {
  checkmate::assert_string(input_file, min.chars = 1)
  checkmate::assert_string(output_dir, min.chars = 1)
  schema <- coerce_countsynth(schema, "countsynth_schema", "countsynth_schema", "schema")
  model <- coerce_countsynth(model, "countsynth_model_opts", "countsynth_model_opts", "model")
  mcmc <- coerce_countsynth(mcmc, "countsynth_mcmc_opts", "countsynth_mcmc_opts", "mcmc")
  output <- coerce_countsynth(output, "countsynth_output_opts", "countsynth_output_opts", "output")
  cut <- coerce_countsynth(cut, "countsynth_cut_opts", "countsynth_cut_opts", "cut")
  checkmate::assert_class(schema, "countsynth_schema")
  checkmate::assert_class(model, "countsynth_model_opts")
  checkmate::assert_class(mcmc, "countsynth_mcmc_opts")
  checkmate::assert_class(output, "countsynth_output_opts")
  checkmate::assert_class(cut, "countsynth_cut_opts", null.ok = TRUE)
  checkmate::assert_string(date_format, min.chars = 1)
  checkmate::assert_string(start_date, null.ok = TRUE)
  checkmate::assert_string(end_date, null.ok = TRUE)
  time_aggregation <- coerce_countsynth(
    time_aggregation, "countsynth_time_aggregation", "countsynth_time_aggregation",
    "time_aggregation"
  )
  checkmate::assert_class(time_aggregation, "countsynth_time_aggregation")
  checkmate::assert_flag(allow_unbalanced_panel)
  checkmate::assert_string(outcome, min.chars = 1, null.ok = TRUE)
  # An enumerated `figures` list written before rank shrinkage existed will
  # not name it, so turning the model option on quietly buys no scree plot --
  # and the two share a name, which makes them look like one switch. Only
  # when figures were asked for at all: `figures: false` means no figures.
  if (!is.null(model$rank_shrinkage) && length(output$figures) > 0 &&
    !"rank_shrinkage" %in% output$figures) {
    cli::cli_warn(c(
      "{.field model.rank_shrinkage} is on, but {.field output.figures} does
       not list {.val rank_shrinkage}, so the scree and hyperparameter
       figures will be skipped.",
      i = "Add {.val rank_shrinkage} to {.field output.figures}, or set
           {.code figures: true} for all of them.",
      i = "{.file rank_eff_rank.csv} and {.file rank_component_weight.csv}
           are written either way."
    ))
  }
  new_countsynth_class(
    list(
      input_file = input_file, output_dir = output_dir, schema = schema,
      model = model, mcmc = mcmc, output = output, cut = cut,
      date_format = date_format, start_date = start_date, end_date = end_date,
      time_aggregation = time_aggregation,
      allow_unbalanced_panel = allow_unbalanced_panel, outcome = outcome
    ),
    "countsynth_config"
  )
}

#' @export
print.countsynth_config <- function(x, ...) {
  cli::cli_h1("countsynth config")
  cli::cli_li("input: {.file {x$input_file}}")
  cli::cli_li("output dir: {.file {x$output_dir}}")
  cli::cli_li("distribution: {x$model$outcome_distribution}")
  mode <- x$model$inference_mode %||% "joint"
  cli::cli_li("inference mode: {mode}")
  if (identical(mode, "cut")) {
    cli::cli_li("cut stage 1: {fit_method_label(x$cut$stage1_method %||% 'sample')}")
  }
  if (length(x$model$types) > 0) {
    for (nm in names(x$model$types)) {
      tp <- x$model$types[[nm]]
      # Worded in R rather than with cli's {?s}: the two branches carry
      # different numbers of interpolated quantities, and a marker that does
      # not pair with exactly one of them is an error at print time.
      n_grp <- length(tp$groups)
      grp_word <- if (n_grp == 1) "group" else "groups"
      rank_text <- if (is.null(tp$max_rank)) {
        rw <- if (length(tp$ranks_to_test) == 1) "rank" else "ranks"
        paste(rw, "{.val {tp$ranks_to_test}}")
      } else {
        "max rank {.val {tp$max_rank}}"
      }
      cli::cli_li(
        paste0("type {.strong {nm}}: {n_grp} {grp_word}, ", rank_text)
      )
    }
  }
  cli::cli_li(
    "mcmc: warmup {x$mcmc$iter_warmup}, sampling {x$mcmc$iter_sampling}, thin {x$mcmc$thin}, adapt_delta {x$mcmc$adapt_delta}, max_treedepth {x$mcmc$max_treedepth %||% 10L}, seed {x$mcmc$seed}"
  )
  invisible(x)
}
