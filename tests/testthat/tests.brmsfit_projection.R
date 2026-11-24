context("Tests for as_brmsfit() of projpred objects")

skip_on_cran()
skip_if_not_installed("projpred", "3.0.0")

SW <- suppressWarnings

# Reference model fit without Stan: an empty brmsfit with draws from the
# normal approximation of a GLM fit, in 'nchains' chains. The projections of
# the tests are GLM projections, so these tests do not compile a model.
# @param glm_formula formula of the GLM if it differs from 'formula'
# @param glm_weights name of the weights variable of the GLM
ref_fit_glm <- function(formula, data, family, ndraws = 400, nchains = 2,
                        seed = 1, glm_formula = formula, glm_weights = NULL) {
  set.seed(seed)
  fit <- SW(brm(formula, data = data, family = family, empty = TRUE))
  fam <- family(fit)$family
  glm_fam <- switch(fam,
    gaussian = gaussian(), poisson = poisson(), bernoulli = binomial(),
    binomial = binomial()
  )
  # glm() looks up 'weights' in 'data' first
  w <- if (is.null(glm_weights)) rep(1, nrow(data)) else data[[glm_weights]]
  data$.glm_weights <- w
  fit_glm <- glm(glm_formula, data = data, family = glm_fam,
                 weights = .glm_weights)
  cf <- coef(fit_glm)
  z <- matrix(rnorm(ndraws * length(cf)), ndraws)
  draws <- z %*% chol(vcov(fit_glm)) + rep(cf, each = ndraws)
  nms <- sub("^\\(Intercept\\)$", "Intercept", names(cf))
  colnames(draws) <- paste0("b_", brms:::rename(nms))
  if (fam == "gaussian") {
    df <- df.residual(fit_glm)
    sigma <- sqrt(sum(w * residuals(fit_glm)^2) / rchisq(ndraws, df))
    draws <- cbind(draws, sigma = sigma)
  }
  par_nms <- brms:::projection_par_names(fit)
  stopifnot(setequal(par_nms, colnames(draws)))
  fit$fit <- brms:::stanfit_from_draws(
    draws[, par_nms, drop = FALSE],
    chain = rep(seq_len(nchains), each = ndraws / nchains),
    model_name = "reference"
  )
  fit
}

# elpd of submodel size 'k' from summary.vsel()
summary_elpd <- function(vs, k, col = "elpd") {
  ps <- summary(vs, stats = "elpd", deltas = FALSE)$perf_sub
  ps[ps$size == k, col]
}

# rows 'keep' of the output of a projpred prediction function
sub_rows <- function(p, keep) {
  unname(unclass(p)[keep, , drop = FALSE])
}

# all messages of an expression
get_messages <- function(expr) {
  msgs <- character(0)
  withCallingHandlers(expr, message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  msgs
}

# class of the LOO object without validated search
PSIS_LOO_CLASS <- c("psis_loo", "importance_sampling_loo", "loo")

# The tests compare with these elements of projpred objects (projpred
# 3.0.0): 'summaries$sub[[k + 1]]$lppd' and 'loo_inds' of a vsel, 'cl_ref'
# of a projection.

set.seed(201)
n <- 40
dat <- data.frame(
  x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n),
  f = factor(sample(c("a", "b", "c"), n, replace = TRUE)),
  expo = runif(n, 0.5, 3), tr = sample(5:10, n, replace = TRUE),
  w = runif(n, 0.5, 2)
)
dat$y <- 1 + 0.8 * dat$x1 - 0.5 * dat$x2 + 0.6 * (dat$f == "b") + rnorm(n)
dat$cnt <- rpois(n, dat$expo * exp(0.2 + 0.5 * dat$x1))
dat$yb <- rbinom(n, 1, plogis(0.2 + 0.9 * dat$x1))
dat$ybin <- rbinom(n, dat$tr, plogis(0.5 * dat$x1))
nd <- dat[1:7, ]
nd$x1 <- nd$x1 + 1
nd$expo <- nd$expo * 2

fit_gauss <- ref_fit_glm(y ~ x1 + x2 + x3 + f, dat, gaussian())
ndraws_chain <- ndraws(fit_gauss) / nchains(fit_gauss)

test_that("stanfit_from_draws() keeps the draws and chains", {
  m <- cbind(a = rnorm(20), b = rnorm(20))
  chain <- rep(1:2, each = 10)
  sf <- brms:::stanfit_from_draws(m, chain = chain)
  arr <- rstan::extract(sf, permuted = FALSE)
  expect_equal(dim(arr), c(10, 2, 2))
  expect_equal(unname(arr[, 1, "a"]), unname(m[chain == 1, "a"]))
  expect_equal(unname(arr[, 2, "b"]), unname(m[chain == 2, "b"]))
})

test_that("as_brmsfit() of a projection gives the projected draws", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("f", "x1"),
                           ndraws = 100, seed = 1)
  fit_prj <- SW(as_brmsfit(prj))
  expect_s3_class(fit_prj, c("brmsfit_projection", "brmsfit"), exact = TRUE)
  expect_true(is.brmsfit_projection(fit_prj))
  expect_false(is.brmsfit_projection(fit_gauss))
  expect_equal(
    sort(variables(fit_prj)),
    sort(c("b_Intercept", "b_fb", "b_fc", "b_x1", "sigma"))
  )
  expect_equal(fit_prj$projpred$predictor_terms, c("f", "x1"))
  # the reference draw of each projected draw, from projpred
  keep <- fit_prj$projpred$draw_ids_prj
  ids_ref <- fit_prj$projpred$draw_ids_ref
  expect_equal(ids_ref, vapply(keep, function(j) which(prj$cl_ref == j), 1L))
  # each projected draw keeps the chain of its reference draw
  expect_equal(nchains(fit_prj), 2)
  expect_equal(as_draws_df(fit_prj)$.chain,
               (ids_ref - 1) %/% ndraws_chain + 1)

  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))

  sm <- capture.output(print(summary(fit_prj)))
  expect_true(any(grepl("Draws were projected from the reference model",
                        sm, fixed = TRUE)))
})

test_that("as_brmsfit() of a projection keeps the offset of the reference", {
  fit_pois <- ref_fit_glm(cnt ~ x1 + x2 + offset(log(expo)), dat, poisson())
  prj <- projpred::project(fit_pois, predictor_terms = "x1", ndraws = 100,
                           seed = 2)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "offset(log(expo))",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(posterior_linpred(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, transform = FALSE)$pred, keep)
  )
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))
})

test_that("as_brmsfit() supports trials(), weights() and special terms", {
  fit_bin <- ref_fit_glm(ybin | trials(tr) ~ x1 + x2, dat, binomial(),
                         glm_formula = cbind(ybin, tr - ybin) ~ x1 + x2)
  prj <- projpred::project(fit_bin, predictor_terms = "x1", ndraws = 100,
                           seed = 3)
  fit_prj <- SW(as_brmsfit(prj))
  keep <- fit_prj$projpred$draw_ids_prj
  # brms gives the expected number of successes, projpred the proportion
  expect_equal(unname(sweep(posterior_epred(fit_prj), 2, dat$tr, "/")),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )

  fit_w <- ref_fit_glm(y | weights(w) ~ x1 + x2 + x3, dat, gaussian(),
                       glm_formula = y ~ x1 + x2 + x3, glm_weights = "w")
  prj <- projpred::project(fit_w, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 4)
  fit_prj <- SW(as_brmsfit(prj))
  expect_match(deparse1(formula(fit_prj)$formula), "weights(w)",
               fixed = TRUE)
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj)),
               sub_rows(projpred::proj_epred(prj), keep))
  expect_equal(
    unname(log_lik(fit_prj)),
    sub_rows(projpred::proj_linpred(prj, integrated = FALSE)$lpd, keep)
  )

  fit_sp <- ref_fit_glm(y ~ x1 + x2 + I(x1^2) + x1:x2, dat, gaussian())
  terms_sp <- c("x1", "x2", "I(x1^2)", "x1:x2")
  prj <- projpred::project(fit_sp, predictor_terms = terms_sp, ndraws = 100,
                           seed = 5)
  fit_prj <- SW(as_brmsfit(prj))
  expect_true(all(c("b_Ix1E2", "b_x1:x2") %in% variables(fit_prj)))
  keep <- fit_prj$projpred$draw_ids_prj
  expect_equal(unname(posterior_epred(fit_prj, newdata = nd)),
               sub_rows(projpred::proj_epred(prj, newdata = nd), keep))
})

test_that("the stored LOO of a projection uses the reference ratios", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 6)
  fit_prj <- SW(as_brmsfit(prj))
  lo <- loo(fit_prj)
  expect_s3_class(lo, PSIS_LOO_CLASS, exact = TRUE)
  expect_identical(lo, fit_prj$criteria$loo)
  # independent computation with loo::E_loo() and the reference draws
  ll_sub <- log_lik(fit_prj)
  ll_ref <- log_lik(fit_gauss, draw_ids = fit_prj$projpred$draw_ids_ref)
  ps <- SW(loo::psis(-ll_ref, r_eff = 1))
  e <- SW(loo::E_loo(exp(ll_sub), ps, type = "mean",
                     log_ratios = -ll_ref))$value
  expect_equal(unname(lo$pointwise[, "elpd_loo"]), log(e))
  # the effective sample sizes use the relative efficiency of the chains
  chain <- as_draws_df(fit_prj)$.chain
  r_eff <- loo::relative_eff(exp(ll_ref), chain_id = chain)
  expect_equal(lo$diagnostics$r_eff, r_eff)
  # loo_epred() uses the same ratios
  ep <- SW(loo::E_loo(posterior_epred(fit_prj), ps, type = "mean",
                      log_ratios = -ll_ref))$value
  expect_equal(as.vector(SW(loo_epred(fit_prj))), as.vector(ep))

  expect_error(loo(fit_prj, ndraws = 10), "the stored LOO uses all draws")
  fit_prj0 <- SW(as_brmsfit(prj, loo = FALSE))
  expect_null(fit_prj0$criteria$loo)
  expect_error(loo(fit_prj0), "No stored LOO")
})

test_that("as_brmsfit() gives all chains the same number of draws", {
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 101,
                           seed = 7)
  expect_message(fit_prj <- SW(as_brmsfit(prj)), "Dropped 1 projected draw")
  expect_equal(nchains(fit_prj), 2)
  expect_equal(ndraws(fit_prj), 100)

  # too few draws in a chain: one chain
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 3,
                           seed = 7)
  msgs <- get_messages(fit_prj <- SW(as_brmsfit(prj)))
  expect_true(any(grepl("fewer than 2 projected draws", msgs)))
  expect_equal(nchains(fit_prj), 1)
  expect_equal(ndraws(fit_prj), 3)

  # few draws: standard importance sampling, no LOO predictions
  prj <- projpred::project(fit_gauss, predictor_terms = "x1", ndraws = 20,
                           seed = 7)
  expect_message(fit_prj <- SW(as_brmsfit(prj)),
                 "standard importance sampling")
  expect_s3_class(loo(fit_prj), "sis_loo")
  expect_error(SW(loo_epred(fit_prj)), "Use more projected draws")
})

test_that("as_brmsfit() refuses unsupported projections", {
  fit_bern <- ref_fit_glm(yb ~ x1 + x2, dat, bernoulli())
  ref_lat <- SW(projpred::get_refmodel(fit_bern, latent = TRUE))
  prj_lat <- SW(projpred::project(ref_lat, predictor_terms = "x1",
                                  ndraws = 100, seed = 8))
  expect_error(as_brmsfit(prj_lat), "latent projection is not supported")

  prj_cl <- SW(projpred::project(fit_bern, predictor_terms = "x1",
                                 nclusters = 5, seed = 9))
  expect_error(as_brmsfit(prj_cl), "come from clustering")
  # one cluster gives constant weights, but the draws come from clustering
  prj_cl1 <- SW(projpred::project(fit_bern, predictor_terms = "x1",
                                  nclusters = 1, seed = 9))
  expect_error(as_brmsfit(prj_cl1), "come from clustering")

  prj <- projpred::project(fit_bern, predictor_terms = "x1", ndraws = 100,
                           seed = 10)
  prj_te <- prj
  prj_te$predictor_terms <- c("x1", "te(x2)")
  expect_error(as_brmsfit(prj_te), "te\\(\\)")
  # 'abs(x2)' contains "s(", but it is not a smooth term
  fit_abs <- ref_fit_glm(yb ~ x1 + abs(x2), dat, bernoulli())
  prj_abs <- projpred::project(fit_abs, predictor_terms = c("x1", "abs(x2)"),
                               ndraws = 100, seed = 11)
  expect_s3_class(SW(as_brmsfit(prj_abs)), "brmsfit_projection")
})

vs_val <- SW(projpred::cv_varsel(fit_gauss, validate_search = TRUE,
                                 nterms_max = 2, seed = 5, verbose = FALSE))

test_that("as_brmsfit() of a vsel stores the validated LOO", {
  fit_prj <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  expect_equal(fit_prj$projpred$predictor_terms,
               vs_val$predictor_ranking[1:2])
  lo <- loo(fit_prj)
  expect_s3_class(lo, c("projpred_loo", "loo"), exact = TRUE)
  expect_equal(lo$estimates["elpd_loo", "Estimate"], summary_elpd(vs_val, 2))
  expect_equal(unname(lo$pointwise[, "elpd_loo"]),
               vs_val$summaries$sub[[3]]$lppd)
  # p_loo is the lpd of the projected draws minus the validated elpd
  lpd <- sum(apply(log_lik(fit_prj), 2, brms:::log_mean_exp))
  expect_equal(lo$estimates["p_loo", "Estimate"],
               lpd - summary_elpd(vs_val, 2))
  # the Pareto k values are those of the reference PSIS-LOO weights
  pk_ref <- loo::pareto_k_values(SW(loo::psis(-log_lik(fit_gauss),
                                              r_eff = 1)))
  expect_equal(lo$diagnostics$pareto_k, as.vector(pk_ref))
  pr <- capture.output(print(lo))
  expect_true(any(grepl("with validated search, submodel size 2", pr)))
  # the Pareto k threshold is at most 0.7, as in kfold()
  lo_big <- lo
  attr(lo_big, "dims")[1] <- 1e5
  pr_big <- capture.output(print(lo_big))
  expect_true(any(grepl("are > 0.7.", pr_big, fixed = TRUE)))

  # LOO predictions use the ratios of the LOO without validated search
  ll_ref <- log_lik(fit_gauss, draw_ids = fit_prj$projpred$draw_ids_ref)
  ps <- SW(loo::psis(-ll_ref, r_eff = 1))
  ep <- SW(loo::E_loo(posterior_epred(fit_prj), ps, type = "mean",
                      log_ratios = -ll_ref))$value
  expect_equal(as.vector(SW(loo_epred(fit_prj))), as.vector(ep))

  # comparison of two submodel sizes and with the reference model
  fit_prj1 <- SW(as_brmsfit(vs_val, nterms = 1, ndraws = 100))
  lc <- SW(loo_compare(fit_prj, fit_prj1))
  expect_equal(max(abs(lc[, "elpd_diff"])),
               abs(summary_elpd(vs_val, 2) - summary_elpd(vs_val, 1)))
  fit_ref <- SW(add_criterion(fit_gauss, "loo"))
  expect_warning(lc_ref <- loo_compare(fit_ref, fit_prj), NA)
  expect_equal(nrow(lc_ref), 2)

  # the same terms in another order keep the validated LOO
  fit_perm <- SW(as_brmsfit(
    vs_val, predictor_terms = rev(vs_val$predictor_ranking[1:2]),
    ndraws = 100
  ))
  expect_s3_class(fit_perm$criteria$loo, "projpred_loo")
})

test_that("as_brmsfit() of a vsel says when the LOO is not validated", {
  vs_nv <- SW(projpred::cv_varsel(fit_gauss, validate_search = FALSE,
                                  nterms_max = 2, seed = 5, verbose = FALSE))
  expect_message(fit_nv <- SW(as_brmsfit(vs_nv, nterms = 2, ndraws = 100)),
                 "no validated search results")
  expect_s3_class(fit_nv$criteria$loo, PSIS_LOO_CLASS, exact = TRUE)
  # it is the LOO of the projection
  prj <- projpred::project(vs_nv, nterms = 2, ndraws = 100)
  fit_prj <- SW(as_brmsfit(prj))
  expect_equal(fit_nv$criteria$loo$pointwise, fit_prj$criteria$loo$pointwise)

  vs_vs <- SW(projpred::varsel(fit_gauss, nterms_max = 2, seed = 5,
                               verbose = FALSE))
  expect_message(fit_vs <- SW(as_brmsfit(vs_vs, nterms = 2, ndraws = 100)),
                 "varsel\\(\\) results")
  expect_s3_class(fit_vs$criteria$loo, PSIS_LOO_CLASS, exact = TRUE)

  terms_other <- setdiff(c("x1", "x2", "x3", "f"),
                         vs_val$predictor_ranking[1])[1:2]
  expect_message(
    fit_other <- SW(as_brmsfit(vs_val, predictor_terms = terms_other,
                               ndraws = 100)),
    "not the first terms of the predictor ranking"
  )
  expect_s3_class(fit_other$criteria$loo, PSIS_LOO_CLASS, exact = TRUE)
})

test_that("as_brmsfit() of a vsel refuses clustered projected draws", {
  expect_error(as_brmsfit(vs_val, nterms = 2, nclusters = 5), "nclusters")
  expect_error(as_brmsfit(vs_val, nterms = 2, refit_prj = FALSE),
               "refit_prj")
  expect_error(SW(as_brmsfit(vs_val, nterms = 1:2)), "single value")
})

test_that("as_brmsfit() of a subsampled vsel stores 'loo_subsample'", {
  nloo <- 15
  vs_ss <- SW(projpred::cv_varsel(fit_gauss, validate_search = TRUE,
                                  nterms_max = 2, nloo = nloo, seed = 5,
                                  verbose = FALSE))
  expect_message(fit_ss <- SW(as_brmsfit(vs_ss, nterms = 2, ndraws = 100)),
                 "validated elpd is the 'loo_subsample' criterion")
  ss <- fit_ss$criteria$loo_subsample
  expect_s3_class(ss, "psis_loo_ss")
  expect_s3_class(fit_ss$criteria$loo, PSIS_LOO_CLASS, exact = TRUE)
  expect_equal(nrow(ss$pointwise), nloo)
  expect_equal(unname(ss$pointwise[, "idx"]), sort(vs_ss$loo_inds))
  expect_equal(ss$estimates["elpd_loo", "Estimate"], summary_elpd(vs_ss, 2))
  se <- sqrt(ss$estimates["elpd_loo", "SE"]^2 +
               ss$estimates["elpd_loo", "subsampling SE"]^2)
  expect_equal(se, summary_elpd(vs_ss, 2, col = "elpd.se"))
  # the same subsample in the reference model
  fit_ref <- SW(add_criterion(fit_gauss, "loo_subsample", observations = ss))
  ss_ref <- fit_ref$criteria$loo_subsample
  expect_equal(ss_ref$pointwise[, "idx"], ss$pointwise[, "idx"])
  lc <- SW(loo::loo_compare(ss_ref, ss))
  expect_equal(nrow(lc), 2)
})

test_that("as_brmsfit() of a K-fold vsel stores 'kfold'", {
  K <- 4
  folds <- rep(seq_len(K), length.out = n)
  cvfits <- lapply(seq_len(K), function(k) {
    ref_fit_glm(y ~ x1 + x2 + x3 + f, dat[folds != k, ], gaussian(),
                seed = k + 10)
  })
  attr(cvfits, "folds") <- folds
  vs_kf <- SW(projpred::cv_varsel(fit_gauss, cv_method = "kfold",
                                  cvfits = cvfits, nterms_max = 2, seed = 5,
                                  verbose = FALSE))
  msgs <- get_messages(fit_kf <- SW(as_brmsfit(vs_kf, nterms = 2,
                                               ndraws = 100)))
  expect_true(any(grepl("validated elpd is the 'kfold' criterion", msgs)))
  expect_false(any(grepl("folds", msgs)))
  kf <- fit_kf$criteria$kfold
  expect_s3_class(kf, c("projpred_loo", "kfold", "loo"), exact = TRUE)
  expect_s3_class(fit_kf$criteria$loo, PSIS_LOO_CLASS, exact = TRUE)
  expect_equal(attr(kf, "K"), K)
  expect_equal(as.integer(attr(kf, "folds")), folds)
  expect_equal(kf$estimates["elpd_kfold", "Estimate"],
               summary_elpd(vs_kf, 2))
  pr <- capture.output(print(kf))
  expect_true(any(grepl("4-fold CV", pr, fixed = TRUE)))
  fit_kf1 <- SW(as_brmsfit(vs_kf, nterms = 1, ndraws = 100))
  lc <- SW(loo_compare(fit_kf, fit_kf1, criterion = "kfold"))
  expect_equal(max(abs(lc[, "elpd_diff"])),
               abs(summary_elpd(vs_kf, 2) - summary_elpd(vs_kf, 1)))

  # the folds of a stored 'kfold' criterion of the reference model fit
  vs_kf2 <- vs_kf
  vs_kf2$refmodel$fit$criteria$kfold <-
    structure(list(), folds = folds, class = c("kfold", "loo"))
  msgs <- get_messages(SW(as_brmsfit(vs_kf2, nterms = 2, ndraws = 100)))
  expect_false(any(grepl("folds", msgs)))
  vs_kf2$refmodel$fit$criteria$kfold <-
    structure(list(), folds = rev(folds), class = c("kfold", "loo"))
  expect_message(SW(as_brmsfit(vs_kf2, nterms = 2, ndraws = 100)),
                 "folds or fold labels of projpred::cv_varsel\\(\\) differ")
})

test_that("brmsfit_projection objects refuse invalid methods", {
  prj <- projpred::project(fit_gauss, predictor_terms = c("x1", "x2"),
                           ndraws = 100, seed = 12)
  fit_prj <- SW(as_brmsfit(prj))
  msg <- "is not available for a 'brmsfit_projection'"
  expect_error(update(fit_prj), msg)
  expect_error(waic(fit_prj), msg)
  expect_error(kfold(fit_prj), msg)
  expect_error(psis(fit_prj), msg)
  expect_error(reloo(fit_prj), msg)
  expect_error(loo_moment_match(fit_prj), msg)
  expect_error(loo_subsample(fit_prj), msg)
  expect_error(loo_R2(fit_prj), msg)
  expect_error(loo_model_weights(fit_prj), msg)
  # model_weights() with weights = "loo" uses the stored LOO
  looic <- c(fit_prj$criteria$loo$estimates["looic", "Estimate"],
             SW(loo(fit_gauss))$estimates["looic", "Estimate"])
  w_exp <- exp(-(looic - min(looic)) / 2)
  w_exp <- setNames(w_exp / sum(w_exp), c("fit_prj", "fit_gauss"))
  expect_equal(SW(model_weights(fit_prj, fit_gauss, weights = "loo")), w_exp)
  expect_equal(SW(model_weights(fit_gauss, fit_prj, weights = "loo")),
               rev(w_exp))
  w_ab <- SW(model_weights(fit_prj, fit_gauss, weights = "loo",
                           model_names = c("a", "b")))
  expect_equal(w_ab, setNames(unname(w_exp), c("a", "b")))
  # the validated LOO of a vsel
  fit_val <- SW(as_brmsfit(vs_val, nterms = 2, ndraws = 100))
  looic_val <- c(summary_elpd(vs_val, 2) * -2, looic[2])
  w_val <- exp(-(looic_val - min(looic_val)) / 2)
  expect_equal(unname(SW(model_weights(fit_val, fit_gauss, weights = "loo"))),
               w_val / sum(w_val))
  expect_error(model_weights(fit_prj, fit_gauss), msg)
  expect_error(model_weights(fit_prj, fit_gauss, weights = "waic"), msg)
  expect_error(SW(model_weights(fit_gauss, fit_prj)), msg)
  expect_error(SW(model_weights(fit_gauss, fit_prj, weights = "waic")), msg)
  # no marginal likelihood for projected draws
  msg_bs <- "Bridge sampling .* is not available"
  expect_error(bridge_sampler(fit_prj), msg_bs)
  expect_error(post_prob(fit_prj, fit_gauss), msg_bs)
  expect_error(bayes_factor(fit_prj, fit_gauss), msg_bs)
  expect_error(model_weights(fit_prj, fit_gauss, weights = "bma"), msg)
  expect_error(add_criterion(fit_prj, "marglik"), msg)
  # a stored marglik criterion avoids the bridge sampling of the first model
  fit_gm <- fit_gauss
  fit_gm$criteria$marglik <- structure(list(logml = -100), class = "bridge")
  expect_error(post_prob(fit_gm, fit_prj), msg_bs)
  expect_error(loo(fit_prj, moment_match = TRUE), msg)
  expect_error(loo(fit_prj, newdata = dat), msg)
  expect_error(loo(fit_prj, fit_gauss), "takes one model")
  # also when the brmsfit_projection is a further model in the call; loo()
  # uses the stored LOO and stops only if it must compute the LOO
  lo2 <- SW(loo(fit_gauss, fit_prj))
  expect_equal(lo2$loos[[2]]$pointwise, fit_prj$criteria$loo$pointwise)
  fit_prj0 <- SW(as_brmsfit(prj, loo = FALSE))
  expect_error(SW(loo(fit_gauss, fit_prj0)), "loo\\(\\) of a further model")
  expect_error(SW(waic(fit_gauss, fit_prj)), "waic\\(\\) of a further model")
  # a stored K-fold criterion avoids the refit of the first model
  fit_gk <- fit_gauss
  fit_gk$criteria$kfold <- structure(list(), class = c("kfold", "loo"))
  expect_error(SW(kfold(fit_gk, fit_prj)), "kfold\\(\\) of a further model")
  expect_error(SW(loo_subsample(fit_gauss, fit_prj0, observations = 20)),
               "loo_subsample\\(\\) of a further model")
  expect_error(add_criterion(fit_prj, "waic"), msg)
  expect_error(add_criterion(fit_prj, "loo", overwrite = TRUE), msg)
  expect_identical(add_criterion(fit_prj, "loo"), fit_prj)
  fit_r2 <- add_criterion(fit_prj, "bayes_R2")
  expect_equal(dim(fit_r2$criteria$bayes_R2), c(ndraws(fit_prj), 1))
})
