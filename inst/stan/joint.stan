// Joint Bayesian panel NMF model (port of models/joint.py). With
// model_treated=0 this is also the cut stage-1 baseline model
// (models/cut_baseline.py is scientifically identical to that branch; here a
// data flag replaces the Python file duplication).
//
// Cells of the (K groups, D units, N times) panel are addressed by 1-based
// row-major flat indices, cell = ((k-1)*D + (d-1))*N + n, matching numpy's
// reshape(-1); all index vectors are precomputed in R (stan-data.R).
functions {
  #include censoring.stanfunctions
  // Component weights for one unit under rank shrinkage: its group's log
  // profile perturbed multiplicatively and renormalized. Defined once and
  // called from both transformed parameters (what the likelihood uses) and
  // generated quantities (what the report reads), so the two cannot drift.
  vector hdp_unit_weight(vector log_profile, real spread, vector z) {
    return softmax(log_profile + spread * z);
  }
}
data {
  int<lower=1> K;                        // groups
  int<lower=1> D;                        // units
  int<lower=1> N;                        // time periods
  int<lower=1> R;                        // factorization rank
  int<lower=1> KDN;                      // K * D * N
  vector[KDN] log_denom;                 // log scaled exposure denominators
  // NB dispersion levels: one per group (n_disp = K) or one per unit
  // (n_disp = D), chosen in R; every *_disp array maps a cell to its level.
  int<lower=1> n_disp;
  array[KDN] int<lower=1, upper=n_disp> cell_disp; // level of each flat cell

  // Direct-likelihood cells: !missing & (model_treated | control).
  int<lower=0> n_obs;
  array[n_obs] int<lower=1, upper=KDN> obs_cell;
  array[n_obs] int<lower=0> y;
  array[n_obs] int<lower=1, upper=n_disp> obs_disp;

  // Exposed (treated) cells in canonical flat order; defines treatment_kt_z.
  int<lower=0> n_exposed;
  array[n_exposed] int<lower=1, upper=K> exp_k;
  array[n_exposed] int<lower=1, upper=D> exp_d;
  array[n_exposed] int<lower=1, upper=K * D> exp_kd; // (d-1)*K + k gather index
  array[n_exposed] int<lower=1, upper=KDN> exp_cell;

  // Censoring adjustment sets (all cells if model_treated, else control).
  int<lower=0> n_cens;                   // suppressed: add log P(y in supp range)
  array[n_cens] int<lower=1, upper=KDN> cens_cell;
  array[n_cens] int<lower=1, upper=n_disp> cens_disp;
  // Suppressed cells with a range of their own: a time block or synthetic
  // total pooling a suppressed count with others lies in the sum of its
  // parts' ranges, icens_lo..icens_hi. Each adds log P(y in that range).
  int<lower=0> n_icens;
  array[n_icens] int<lower=1, upper=KDN> icens_cell;
  array[n_icens] int<lower=1, upper=n_disp> icens_disp;
  array[n_icens] int<lower=0> icens_lo;
  array[n_icens] int<lower=0> icens_hi;
  int<lower=0> supp_lo;                  // the counts the source suppresses
  int<lower=supp_lo> supp_hi;

  int<lower=0, upper=1> model_treated;
  int<lower=0, upper=1> is_nb;           // 1 = NB2, 0 = Poisson
  int<lower=0, upper=1> sample_disp;
  int<lower=0, upper=1> adjust_missing;
  real<lower=0> nb_disp;                 // fixed dispersion (phi = 1/nb_disp)
  real<lower=0> disp_prior_rate;         // sampled: sqrt(disp) ~ Exponential(rate)
  real<lower=0, upper=1> disp_floor;     // sampled: lower bound on disp
  int<lower=0, upper=1> gen_ypred;       // emit counterfactual predictive
  // Gamma(shape, shape) on the temporal basis: mean 1, and sd(log) ~
  // 1/sqrt(shape), so this sets how far the low-rank temporal structure may
  // swing multiplicatively away from a unit's own level. 20 is the historical
  // default (about a +/-25% swing).
  real<lower=0> time_fac_shape;
  // The common time level time_fe[n, k]. The likelihood sees it only
  // through log(time_fe) + unit_fe_mu, and unit_fe_mu is flat, so its overall
  // level is not identified by the data -- the two-way fixed-effects
  // normalization problem. center_time == 1 (the default) resolves it the
  // way TWFE does: log time_fe is constrained to sum to zero over periods
  // within each group, so unit_fe_mu owns the level and time_fe is each
  // period relative to its group's geometric mean. center_time == 0 is the
  // historical parameterization, where only time_fe's Gamma prior separates
  // the two: a ridge that measured -0.97 to -0.99 in correlation on the
  // bundled panel and kept the sampler at its tree-depth cap. Centering cut
  // gradient evaluations per iteration 2-5x at equal or better ESS of mu_ctrl,
  // which is invariant to where the level sits.
  int<lower=0, upper=1> center_time;
  // Uncentered: Gamma(shape, shape) on time_fe (1 = the historical, very
  // diffuse Gamma(1, 1), sd(log) = 1.28).
  real<lower=0> time_fe_shape;
  // Centered: marginal sd of each log time_fe[n, k] about its group's level;
  // R passes sqrt(trigamma(time_fe_shape)), so time_level_variation_pct
  // means the same spread under either parameterization.
  real<lower=0> time_fe_sd;

  // Optional rank shrinkage (rank_shrink == 1): the per-unit component
  // weights stop being iid uniform on the simplex and become multiplicative
  // perturbations of a shared per-group component-popularity profile, itself
  // a stick-breaking draw truncated at R sticks -- a two-level HDP over the
  // R candidate temporal curves, with a logistic-normal lower level (see the
  // parameters block for why not the textbook Dirichlet). Every parameter it adds is zero-size when
  // rank_shrink == 0, so the unconstrained vector -- and therefore any draw
  // from a given seed -- is bit-identical to the pre-shrinkage model.
  //
  // Why it matters beyond rank selection: under Dirichlet(1,...,1),
  // E[sum_r unit_weight^2] = 2 / (R + 1), so the prior variance of the whole
  // low-rank term, v * sum_r w_r^2, falls off like 1/R. `time_fac_shape`
  // therefore does not mean what it says unless the rank is held fixed. A
  // stick-breaking profile has E[sum_r profile^2] = 1 / (1 + mass) with no R
  // in it at all, and the per-unit weights inherit that.
  int<lower=0, upper=1> rank_shrink;
  real<lower=0> group_mass_shape;        // Gamma prior on group_weight_mass
  real<lower=0> group_mass_rate;
  real<lower=0> unit_sd_scale;           // HalfNormal prior on unit_weight_sd

  // Optional treatment-effect regression (te_reg == 1, requires
  // model_treated == 1): the legacy group/unit/group:unit hierarchy is
  // replaced by a linear fixed-effect surface X * te_beta plus J ragged
  // random-effect terms whose per-level coefficients shrink toward that
  // surface. The iid exposed-cell effect (treatment_kt_z) is kept in both
  // parameterizations. All sizes below are zero when te_reg == 0.
  int<lower=0, upper=1> te_reg;
  int<lower=0> P;                        // fixed-effect design columns
  matrix[n_exposed, P] X;
  int<lower=0> J;                        // random-effect terms
  int<lower=0> Qtot;                     // total term predictors, sum(Q)
  int<lower=0> Utot;                     // total coefficients, sum(L .* Q)
  array[J] int<lower=1> L;               // levels per term
  array[J] int<lower=1> Q;               // predictors per term
  matrix[n_exposed, Qtot] Z;             // column-concatenated term designs
  array[J, n_exposed] int<lower=1> re_level; // level of each exposed cell
  vector<lower=0>[P] te_beta_prior_scale;
  vector<lower=0>[Qtot] te_re_prior_scale;
}
transformed data {
  int DN = D * N;
  // Legacy treatment hierarchy is active only without the regression design.
  int te_legacy = (model_treated == 1 && te_reg == 0) ? 1 : 0;
  int n_sup = supp_hi - supp_lo + 1;
  vector[n_sup] sup;                     // censored-count support supp_lo..supp_hi
  vector[n_sup] lgamma_sup1;
  for (j in 1 : n_sup) {
    sup[j] = supp_lo + j - 1;
    lgamma_sup1[j] = lgamma(sup[j] + 1);
  }
  vector[n_sup] neg_lgamma_sup1 = -lgamma_sup1;
  // Fixed-dispersion fast path: when sample_disp == 0 the concentration is
  // data, so the likelihood's phi and the censoring coefficients carry no
  // autodiff cost at all.
  real phi_fixed = inv(nb_disp);
  real log_phi_fixed = log(phi_fixed);
  vector[n_sup] b_fixed = nb_censor_coeff(phi_fixed, sup);

  // Ranged cells' supports, laid end to end: cell i's run starts at
  // icens_start[i] and holds icens_len[i] values.
  array[n_icens] int icens_start;
  array[n_icens] int icens_len;
  int n_isup = 0;
  for (i in 1 : n_icens) {
    if (icens_hi[i] < icens_lo[i]) {
      reject("icens_hi[", i, "] is below icens_lo[", i, "]");
    }
    icens_start[i] = n_isup + 1;
    icens_len[i] = icens_hi[i] - icens_lo[i] + 1;
    n_isup += icens_len[i];
  }
  vector[n_isup] isup;
  vector[n_isup] ilgamma_sup1;
  for (i in 1 : n_icens) {
    for (j in 1 : icens_len[i]) {
      isup[icens_start[i] + j - 1] = icens_lo[i] + j - 1;
      ilgamma_sup1[icens_start[i] + j - 1] = lgamma(icens_lo[i] + j);
    }
  }
  vector[n_isup] ineg_lgamma_sup1 = -ilgamma_sup1;
  vector[n_isup] ib_fixed = nb_censor_coeff(phi_fixed, isup);
}
parameters {
  array[K] matrix<lower=0>[N, R] time_fac;   // Gamma(shape, shape), logged
  vector[K] unit_fe_mu;                     // improper flat (no statement)
  vector<lower=0>[K] unit_fe_sigma;         // HalfNormal(0.5)
  matrix[D, K] unit_fe_z;                   // std normal (non-centered)
  // Uncentered time level, Gamma(shape, shape); zero-size when centered. Same
  // size and position as the historical time_fe, so center_time == 0 is the
  // earlier model with the same unconstrained vector (the name moved: time_fe
  // is now the transformed parameter both parameterizations report).
  matrix<lower=0>[center_time == 1 ? 0 : N, center_time == 1 ? 0 : K]
    time_fe_free;
  // Centered time level: sum to zero over periods, per group.
  array[center_time == 1 ? K : 0] sum_to_zero_vector[N] log_time_fe;
  // Flat weights, Dirichlet(1,...,1) per (k, d). Rank shrinkage replaces
  // them wholesale (zero-size here, weights built in transformed parameters
  // from the two blocks below), so with rank_shrink == 0 this declaration --
  // its name, size and position -- is exactly the pre-shrinkage model's.
  array[rank_shrink == 1 ? 0 : K, rank_shrink == 1 ? 0 : D] simplex[R]
    unit_weight;

  // Rank shrinkage, all zero-size when rank_shrink == 0.
  //
  // Stick fractions rather than a sparse symmetric Dirichlet on the simplex.
  // The two are close in distribution (both approximate a DP truncated at R
  // atoms) and far apart in geometry, so they are not interchangeable: on
  // the simplex a near-zero profile weight demands a coordinate pinned to
  // the boundary, whose transformed tail decays only like exp(alpha * z) and
  // so runs out to z ~ -1/alpha, and NUTS diverges getting there. Here the
  // same near-zero weight is a *product* of moderate stick fractions -- an
  // unused eighth component needs no extreme coordinate anywhere.
  array[rank_shrink == 1 ? K : 0] vector<lower=0, upper=1>[R - 1] stick;
  // One DP mass per group, not one shared across them: with per-group
  // time_fac, component r is a different curve in every group, so the
  // profiles are not commensurable and a shared mass only asserts that all
  // groups are equally concentrated. Share the mass iff the curves are
  // shared.
  //
  // This is not enough to isolate groups, and was not measured to be. On a
  // 51-state infant-mortality panel a fourth group with 47% censored cells
  // collapsed the other three groups' eff_rank from ~2 to ~1 under a shared
  // mass, and still did so per-group (62 divergences against 112, but the
  // same collapse); with rank_shrink == 0 the same four groups fit cleanly.
  // So the remaining channel is unit_weight_sd below, the one scalar still
  // pooled across groups.
  array[rank_shrink == 1 ? K : 0] real<lower=0> group_weight_mass;
  // Per-unit deviation from the group profile: logistic-normal rather than
  // Dirichlet, and non-centered. unit_weight_sd is the multiplicative spread
  // of a unit's loadings about its group's profile (an sd on the log scale),
  // the same knob a Dirichlet concentration c would set at about
  // sqrt(2 / c).
  //
  // Dirichlet(unit_conc * profile) is the textbook HDP form and was measured
  // at 5.4x the wall time of this on the 51-unit fertility panel (1193s vs
  // 223s for 300 iterations at rank 8) with the same leapfrog count and no
  // divergences either way -- so the price is per gradient, not geometry: a
  // Dirichlet whose concentration is itself sampled needs an lgamma and a
  // digamma per component per unit, 408 of each per gradient there, where
  // the softmax below needs an exp. Non-centering is the second reason and
  // the one that should scale: here the deviation's prior is std_normal
  // whatever the profile does, so an unused component's z is merely
  // unidentified -- flat likelihood, proper prior, no boundary -- while
  // under the Dirichlet its width is set by profile[r], which is sampled.
  //
  // It also drops a fudge factor the Dirichlet form needs. There, unused
  // components sit at concentration ~0, where the simplex transform funnels,
  // so a floor is required; but a per-component floor puts back weight that
  // grows with R (breaking the invariance this exists to buy) and a floor
  // spread as total/R shrinks back toward the boundary. No Dirichlet, no
  // floor, no tension.
  array[rank_shrink == 1 ? K : 0] real<lower=0> unit_weight_sd;
  // Columns are (k, d) pairs at (k - 1) * D + d, the same group-major order
  // the flat cell index uses; R rows so each unit's deviation is one
  // contiguous column.
  matrix[rank_shrink == 1 ? R : 0, rank_shrink == 1 ? K * D : 0] unit_weight_z;

  // Treatment block; zero-size when model_treated == 0. Declaration order
  // matches the pre-regression model, and the legacy hierarchy is zero-size
  // exactly when the regression replaces it, so the legacy unconstrained
  // vector is unchanged -- same seed, same draws.
  array[model_treated] real<lower=0> treatment_it_scale;      // HalfNormal(0.1)
  array[te_legacy] real<lower=0> treatment_unit_scale;       // HalfNormal(1)
  array[te_legacy] real<lower=0> treatment_category_scale;    // HalfNormal(1)
  array[te_legacy] real<lower=0> unit_category_scale;        // HalfNormal(1)
  vector[model_treated == 1 ? n_exposed : 0] treatment_kt_z;
  vector[te_legacy == 1 ? D : 0] unit_treatment_effect_z;
  matrix[te_legacy == 1 ? K : 0, te_legacy == 1 ? D : 0] unit_category_te_z;
  vector[te_legacy == 1 ? K : 0] category_treatment_effect;   // centered

  // Dispersion per level (see n_disp); Uniform(disp_floor, 1) via constraint
  // + factor prior below. Per group is the default, per unit the historical
  // form (same size and position as before the level was an option). A
  // group's dispersion is informed by all D units' cells, a unit's
  // by only K groups' -- and the treated unit's would rest partly on its own
  // exposed cells, where treatment_kt_z competes for the same excess
  // variance. Per group, it borrows the controls' noise level instead. The
  // NB2 dispersion is a squared coefficient of variation, so unit size, which
  // enters through mu, is no reason to vary it across units; residual
  // heterogeneity differing across groups is (see unit_weight_sd).
  //
  // The floor (1e-10, R's DISP_FLOOR) keeps phi = 1 / disp at or below 1e10.
  // Past phi ~1e12 the log density is still exact (censoring.stanfunctions)
  // but its gradient is not: the NB2 phi-partials, digamma(n + phi) -
  // digamma(phi) and the like, cancel to rounding, and the chain rule to
  // logit(disp) multiplies them by phi. On the county APPS panel the gradient
  // on logit(disp) read 0.31, 27, -378 and 27,634 at disp = 1e-12, 1e-14,
  // 1e-15 and 1e-16, against a finite difference of 0.500 at each, in
  // CmdStan and stanli alike; chains that reached ~1e-16 in early warmup
  // froze there. Below the floor the NB is the Poisson anyway.
  vector<lower=disp_floor, upper=1>[sample_disp == 1 ? n_disp : 0] disp;

  // Regression surface; all sizes are zero when te_reg == 0.
  vector[P] te_beta;
  vector<lower=0>[Qtot] te_re_scale;     // HalfNormal(te_re_prior_scale)
  vector[Utot] te_re_z;                  // non-centered level coefficients
}
transformed parameters {
  vector[KDN] mu_ctrl;                   // untreated log-count surface
  // The common time level on the natural scale, whichever way it is
  // parameterized; everything downstream reads this.
  matrix<lower=0>[N, K] time_fe;
  if (center_time == 1) {
    for (k in 1 : K) {
      time_fe[, k] = exp(log_time_fe[k]);
    }
  } else {
    time_fe = time_fe_free;
  }
  // Shared component-popularity profile per group, in logs: the truncated
  // stick-breaking weights, with the final stick taking the whole remainder
  // so the profile sums to one. Kept logged because that is the form the
  // weights are built from below -- a profile weight can underflow to zero
  // for a component nothing uses, and log(0) would then hand autodiff an
  // infinite gradient. `generated quantities` reports the natural scale.
  array[rank_shrink == 1 ? K : 0] vector[R] log_group_weight;
  vector[model_treated == 1 ? n_exposed : 0] te;
  vector[is_nb == 1 ? n_disp : 0] phi;   // NB2 concentration per level

  for (k in 1 : (rank_shrink == 1 ? K : 0)) {
    real log_rem = 0;
    for (r in 1 : (R - 1)) {
      log_group_weight[k][r] = log_rem + log(stick[k][r]);
      log_rem += log1m(stick[k][r]);
    }
    log_group_weight[k][R] = log_rem;
  }

  for (k in 1 : K) {
    // Natural-scale low-rank product: log(TF_k %*% W_k) equals the Python
    // log-sum-exp assembly of log time_fac + log weights; both factors are
    // positive and O(1), so the direct product is stable and faster.
    matrix[R, D] W;
    if (rank_shrink == 1) {
      // softmax(log profile + sd * z) is the profile perturbed
      // multiplicatively and renormalized, so each column still sums to one
      // and the level stays with unit_fe exactly as in the flat model. The
      // softmax is invariant to shifting z by a constant, which leaves one
      // flat direction per unit; std_normal keeps it proper and perfectly
      // conditioned, and constraining it away would buy nothing.
      for (d in 1 : D) {
        W[, d] = hdp_unit_weight(log_group_weight[k], unit_weight_sd[k],
                                 col(unit_weight_z, (k - 1) * D + d));
      }
    } else {
      for (d in 1 : D) {
        W[, d] = unit_weight[k, d];
      }
    }
    matrix[N, D] factor_kd = time_fac[k] * W;
    row_vector[D] fe_k = unit_fe_mu[k]
                         + unit_fe_sigma[k] * to_row_vector(unit_fe_z[, k]);
    int base = (k - 1) * DN;
    // to_vector is column-major: column d contributes N contiguous entries,
    // exactly the row-major (k, d, n) flat layout of this group's cells.
    mu_ctrl[(base + 1) : (base + DN)]
      = to_vector(log(factor_kd) + rep_matrix(log(time_fe[, k]), D)
                  + rep_matrix(fe_k, N))
        + log_denom[(base + 1) : (base + DN)];
  }

  if (model_treated == 1) {
    te = treatment_kt_z * treatment_it_scale[1];
    if (te_reg == 0) {
      te += unit_treatment_effect_z[exp_d] * treatment_unit_scale[1]
            + category_treatment_effect[exp_k]
            + to_vector(unit_category_te_z)[exp_kd] * unit_category_scale[1];
    } else {
      if (P > 0) {
        te += X * te_beta;
      }
      // Ragged gather: term j predictor q holds L[j] level coefficients laid
      // out term-major then predictor-major in te_re_z.
      int uo = 0;
      int qo = 0;
      for (j in 1 : J) {
        for (q in 1 : Q[j]) {
          te += col(Z, qo + q)
                .* (segment(te_re_z, uo + 1, L[j]) * te_re_scale[qo + q])[re_level[j]];
          uo += L[j];
        }
        qo += Q[j];
      }
    }
  }

  if (is_nb == 1) {
    phi = sample_disp == 1 ? inv(disp) : rep_vector(inv(nb_disp), n_disp);
  }
}
model {
  // mu with the treatment effect scattered onto exposed cells (local: the
  // reporting layer reconstructs it from mu_ctrl + te).
  vector[KDN] mu = mu_ctrl;
  if (model_treated == 1) {
    mu[exp_cell] = mu_ctrl[exp_cell] + te;
  }

  // Baseline priors (joint.py:32-63).
  for (k in 1 : K) {
    to_vector(time_fac[k]) ~ gamma(time_fac_shape, time_fac_shape);
  }
  unit_fe_sigma ~ normal(0, 0.5);           // half-normal via <lower=0>
  to_vector(unit_fe_z) ~ std_normal();
  if (center_time == 1) {
    // The constraint removes one direction, which leaves each element with
    // marginal variance sigma^2 (N - 1) / N under normal(0, sigma); scaling
    // sigma by sqrt(N / (N - 1)) makes the marginal sd time_fe_sd exactly.
    real tfe_scale = N > 1 ? time_fe_sd * sqrt(N / (N - 1.0)) : time_fe_sd;
    for (k in 1 : K) {
      log_time_fe[k] ~ normal(0, tfe_scale);
    }
  } else {
    to_vector(time_fe_free) ~ gamma(time_fe_shape, time_fe_shape);
  }
  // Component weights. Without rank shrinkage, unit_weight ~
  // Dirichlet(1,...,1) is uniform on the simplex and the declaration alone
  // supplies the prior (a dirichlet statement would add only a constant).
  // With it, the two-level HDP: a sparse shared profile per group, and each
  // unit's weights Dirichlet-distributed around that profile.
  //
  // The sticks are the whole trick. stick ~ Beta(1, mass) makes the profile
  // a DP(mass) draw truncated at R atoms, for which
  // E[sum_r profile^2] = 1 / (1 + mass) exactly -- the number of components
  // a group occupies, and with it the prior amplitude of the low-rank term,
  // is set by the mass and not by the truncation. Components past that count
  // get group_weight[k, r] near zero, and every unit in the group inherits
  // that near-zero weight instead of independently finding a use for the
  // spare column. That is what makes the fit robust to an over-specified
  // rank.
  //
  // unit_weight_sd sets how far a unit may depart from its group's profile:
  // near zero pins every unit to the shared profile, large lets each unit
  // load on its own few components. Both it and the mass are sampled, not
  // fixed, because how much cross-unit sharing the panel supports is exactly
  // what one does not know in advance -- and their posteriors say more about
  // that than a rank sweep does.
  //
  // Both are per group. Pooling unit_weight_sd looks defensible -- "how far
  // a unit sits from its own group's profile" sounds like the same quantity
  // everywhere -- but groups differ in how much their units really do differ,
  // and a pooled scalar makes every group pay for the most heterogeneous one.
  // Measured on a 51-state infant-mortality panel, adding a fourth group
  // moved the pooled scalar from 0.270 [0.058, 0.518] to 1.203 [0.702,
  // 2.013]. A value that large lets every group's units drift freely from
  // their profile, which makes the profile redundant and collapses the
  // stick-breaking onto one component: the other three groups' eff_rank fell
  // from ~2 to ~1, and their masses followed (1.74 -> 0.97, 1.73 -> 0.54,
  // 1.57 -> 0.44). Per-group masses alone did not stop it, because the masses
  // were downstream of this.
  //
  // The fourth group's spread was genuine, not an artifact of its 47%
  // censored cells: across observed cells only, its state-level log rates
  // have sd 0.512 against 0.17-0.32 for the other three. It was a residual
  // "other race/ethnicity" category whose composition, and so whose rate,
  // varies by state. Thin data would have left unit_weight_sd near its
  // half-normal prior; instead the whole posterior sat above it.
  //
  // The cost is K - 1 extra scalars, but each is informed by that group's D
  // units -- far better identified than a mass informed by R - 1 sticks.
  if (rank_shrink == 1) {
    to_vector(unit_weight_z) ~ std_normal();
    for (k in 1 : K) {
      unit_weight_sd[k] ~ normal(0, unit_sd_scale); // half-normal via <lower=0>
      // Same prior on each: with only R - 1 sticks informing a group's mass,
      // the Gamma does most of the regularizing anyway. Independence is what
      // buys the isolation; pooling them hierarchically would need a
      // between-group scale that K groups cannot identify.
      group_weight_mass[k] ~ gamma(group_mass_shape, group_mass_rate);
      stick[k] ~ beta(1, group_weight_mass[k]);
    }
  }

  // Treatment priors (joint.py:164-207).
  if (model_treated == 1) {
    treatment_it_scale[1] ~ normal(0, 0.1);
    treatment_kt_z ~ std_normal();
    if (te_reg == 0) {
      treatment_unit_scale[1] ~ normal(0, 1);
      treatment_category_scale[1] ~ normal(0, 1);
      unit_category_scale[1] ~ normal(0, 1);
      unit_treatment_effect_z ~ std_normal();
      to_vector(unit_category_te_z) ~ std_normal();
      category_treatment_effect ~ normal(0, treatment_category_scale[1]);
    } else {
      te_beta ~ normal(0, te_beta_prior_scale);
      te_re_scale ~ normal(0, te_re_prior_scale);
      te_re_z ~ std_normal();
    }
  }

  // Dispersion factor prior (joint.py:224-232): disp ~ Uniform(disp_floor, 1)
  // via the constraint, plus factor -1/2 log(disp) - rate sqrt(disp) per
  // level, i.e. sqrt(disp) ~ Exponential(rate) truncated to
  // [sqrt(disp_floor), 1]. The rate was a literal 100 until it became data;
  // at 100 the factor is the one it replaced.
  if (sample_disp == 1) {
    target += sum(-0.5 * log(disp) - disp_prior_rate * sqrt(disp));
  }

  // Direct likelihood on observed cells. With fixed dispersion phi is a
  // data scalar, letting the vectorized lpmf hoist every phi-only term.
  if (is_nb == 1) {
    if (sample_disp == 1) {
      y ~ neg_binomial_2_log(mu[obs_cell], phi[obs_disp]);
    } else {
      y ~ neg_binomial_2_log(mu[obs_cell], phi_fixed);
    }
  } else {
    y ~ poisson_log(mu[obs_cell]);
  }

  // Censored small-count marginalization: a suppressed cell contributes
  // log P(y in supp range), all that is known about it. An observed cell
  // needs nothing beyond its direct likelihood above -- P(y = 25) already
  // says 25 was not suppressed; the Python model's extra
  // log P(y not in range) on observed cells counted that twice and pulled
  // small cells' means up. Concentration-only terms are precomputed once
  // per dispersion level (or in transformed data when dispersion is fixed);
  // each cell then costs a single log_sum_exp over the support. Ranged cells
  // have a support each, so with sampled dispersion their coefficients are
  // computed per cell.
  if (adjust_missing == 1) {
    vector[n_cens] mass_c;
    vector[n_icens] mass_ic;
    if (is_nb == 1 && sample_disp == 1) {
      vector[n_disp] log_phi = log(phi);
      array[n_disp] vector[n_sup] b;
      for (j in 1 : n_disp) {
        b[j] = nb_censor_coeff(phi[j], sup);
      }
      for (i in 1 : n_cens) {
        int j = cens_disp[i];
        mass_c[i] = suppressed_mass_nb(mu[cens_cell[i]], phi[j],
                                       log_phi[j], b[j], sup);
      }
      for (i in 1 : n_icens) {
        int j = icens_disp[i];
        vector[icens_len[i]] s = segment(isup, icens_start[i], icens_len[i]);
        mass_ic[i] = suppressed_mass_nb(
          mu[icens_cell[i]], phi[j], log_phi[j],
          nb_censor_coeff(phi[j], s),
          s);
      }
    } else if (is_nb == 1) {
      for (i in 1 : n_cens) {
        mass_c[i] = suppressed_mass_nb(mu[cens_cell[i]], phi_fixed,
                                       log_phi_fixed, b_fixed, sup);
      }
      for (i in 1 : n_icens) {
        mass_ic[i] = suppressed_mass_nb(
          mu[icens_cell[i]], phi_fixed, log_phi_fixed,
          segment(ib_fixed, icens_start[i], icens_len[i]),
          segment(isup, icens_start[i], icens_len[i]));
      }
    } else {
      for (i in 1 : n_cens) {
        mass_c[i] = suppressed_mass_pois(mu[cens_cell[i]],
                                         neg_lgamma_sup1, sup);
      }
      for (i in 1 : n_icens) {
        mass_ic[i] = suppressed_mass_pois(
          mu[icens_cell[i]],
          segment(ineg_lgamma_sup1, icens_start[i], icens_len[i]),
          segment(isup, icens_start[i], icens_len[i]));
      }
    }
    target += sum(mass_c);
    target += sum(mass_ic);
  }
}
generated quantities {
  // The shared component-popularity profile on the natural scale (the model
  // itself only needs its log), and the effective number of components each
  // group is using: the inverse Simpson index 1 / sum_r group_weight[k, r]^2.
  // eff_rank reads m when m components split the mass evenly and the other
  // R - m are unused, so it is the rank actually in use -- with no cutoff to
  // pick, and invariant to the component relabeling that makes group_weight
  // useless to monitor coordinate by coordinate across chains (stick-breaking
  // orders the profile only in expectation, not within a draw). Its prior
  // mean is about 1 + mass. If it sits well below R the truncation was
  // generous enough; if it presses against R, raise the rank and refit.
  array[rank_shrink == 1 ? K : 0] vector[R] group_weight;
  vector[rank_shrink == 1 ? K : 0] eff_rank;
  // The realized per-unit component weights. Under rank shrinkage the
  // sampled simplex is empty and the weights are a function of the profile
  // and each unit's deviation, so without this they would not reach the
  // output at all -- the flat model exposes `unit_weight` only incidentally,
  // because it happens to be a parameter there. Whichever of the two is
  // non-empty holds the weights the likelihood actually used.
  array[rank_shrink == 1 ? K : 0, rank_shrink == 1 ? D : 0]
    vector[R] unit_weight_fitted;
  for (k in 1 : (rank_shrink == 1 ? K : 0)) {
    group_weight[k] = exp(log_group_weight[k]);
    eff_rank[k] = inv(dot_self(group_weight[k]));
    for (d in 1 : D) {
      unit_weight_fitted[k, d] = hdp_unit_weight(
        log_group_weight[k], unit_weight_sd[k],
        col(unit_weight_z, (k - 1) * D + d)
      );
    }
  }

  // Counterfactual untreated posterior predictive: rate exp(mu_ctrl), never
  // exp(mu) -- matches Python's Predictive(model_treated=False) recomputing
  // from latents. Log-mean clamped so the count RNG cannot overflow (2^30).
  vector[gen_ypred == 1 ? KDN : 0] ypred;
  if (gen_ypred == 1) {
    for (c in 1 : KDN) {
      real lm = fmin(mu_ctrl[c], 20.79);
      ypred[c] = is_nb == 1
                 ? neg_binomial_2_log_rng(lm, phi[cell_disp[c]])
                 : poisson_log_rng(lm);
    }
  }
}
