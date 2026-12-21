context("Tests for miscellaneous functions")

test_that("p performs correct indexing", {
  expect_equal(p(1:10), 1:10)
  x <- rnorm(10)
  expect_equal(p(x, i = 3), x[3])
  A <- matrix(x, nrow = 5)
  expect_equal(p(A, i = 3), A[3, , drop = FALSE])
  expect_equal(p(A, i = 2, row = FALSE), A[, 2, drop = FALSE])
})

test_that("rmNULL removes all NULL entries", {
  expect_equal(rmNULL(list(a = NULL, b = 1, c = list(NULL, 1))),
               list(b = 1, c = list(1)))
  expect_equal(rmNULL(list(a = NULL, b = 1, c = NULL)),
               list(b = 1))
})

test_that("rename returns an error on duplicated names", {
  expect_error(rename(c(letters[1:4],"a()","a["), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'a', 'a()', 'a['"))
  expect_error(rename(c("aDb","a/b","b"), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'aDb', 'a/b'"))
  expect_error(rename(c("log(a,b)","logab","bac","ba"), check_dup = TRUE), fixed = TRUE,
               paste("Occured for: 'log(a,b)', 'logab'"))
})

test_that("rename perform correct renaming", {
  names <- c("acd", "a[23]", "b__")
  expect_equal(
    rename(names, c("[", "]", "__"), c(".", ".", ":")),
    c("acd", "a.23.", "b:")
  )
  expect_equal(
    rename(names, c("^\\[", "\\]", "__$"), c(".", ".", ":"), fixed = FALSE),
    c("acd", "a[23.", "b:")
  )
})

test_that("collapse_lists performs correct collapsing after names", {
  x <- list(a = "a <- ", b = "b <- ")
  y <- list(b = "cauchy(1,2)", c = "normal(0,1)", a = "gamma(1,1)")
  expect_equal(collapse_lists(list()), list())
  expect_equal(collapse_lists(x, y),
               list(a = "a <- gamma(1,1)", b = "b <- cauchy(1,2)",
                    c = "normal(0,1)"))
  expect_equal(collapse_lists(ls = list(c(x, c = "c <- "), y)),
               list(a = "a <- gamma(1,1)", b = "b <- cauchy(1,2)",
                    c = "c <- normal(0,1)"))
})

test_that("nlist works correctly", {
  x <- 1
  y <- 2:3
  exlist <- list(x = x, y = y)
  expect_equal(nlist(x = x, y = y), exlist)
  expect_equal(nlist(x, y), exlist)
  expect_equal(nlist(x = x, y), exlist)
  expect_identical(nlist(x, b = 2, sqrt(4)), list(x = 1, b = 2, `sqrt(4)` = 2))
  expect_identical(names(nlist()), character(0))
  f <- function(...) nlist(x, ...)
  expect_identical(do.call(f, list(z = 1:3)), list(x = 1, z = 1:3))
  expect_identical(names(do.call(f, list(1, z = 2))), c("x", "1", "z"))
})

test_that("nlist does not deparse named values passed via do.call()", {
  skip_on_cran()
  x <- 1
  f <- function(...) nlist(x, ...)
  # non-integer doubles: deparsing 1e6 of them takes several seconds
  big <- sqrt(seq_len(1e6))
  expect_lt(system.time(do.call(f, list(z = big)))[["elapsed"]], 1)
})

test_that("use_alias works correctly", {
  a <- 2
  b <- 3
  expect_warning(use_alias(a, b), fixed = TRUE,
                 "'b' is deprecated. Please use argument 'a' instead.")
  dots <- list(c = 1)
  expect_warning(use_alias(a, dots$c), fixed = TRUE,
                 "'c' is deprecated. Please use argument 'a' instead.")
  expect_equal(use_alias(a, dots$c, warn = FALSE), dots$c)
})

test_that("rhs keeps attributes", {
  form <- structure(y~x, test = TRUE)
  expect_equal(attributes(form), attributes(rhs(form)))
})

test_that("lsp works correctly", {
  expect_true(all(
    c("log", "log10", "log1p", "log2", "logb", "logical") %in%
      lsp("base", pattern = "^log")
  ))
  expect_equal(
    lsp("brms", pattern = "^inv_logit"),
    c("inv_logit", "inv_logit_scaled")
  )
})

test_that("projpred helper names the columns of 'data_oscale'", {
  # the names of the columns of 'data_oscale' are those of deparse1() in
  # projpred, also for expressions longer than the width of deparse()
  x <- quote(I(n_trials_a + n_trials_b + n_trials_c + n_trials_d +
                 n_trials_e + n_trials_f + n_trials_g + n_trials_h))
  expect_true(length(deparse(x)) > 1L)
  expect_equal(
    brms:::oscale_var_label(x),
    paste0("I(n_trials_a + n_trials_b + n_trials_c + n_trials_d + ",
           "n_trials_e + n_trials_f + n_trials_g + n_trials_h)")
  )
})

test_that("projpred helper compares the terms of 'mu' and 'zi'", {
  shared <- function(f) {
    bterms <- brmsterms(bf(f, family = zero_inflated_negbinomial()))
    brms:::has_shared_terms(bterms$dpars$mu, bterms$dpars$zi)
  }
  expect_true(shared(bf(y ~ x1 + mo(x2) + (1 | g),
                        zi ~ (1 | g) + mo(x2) + x1)))
  expect_true(shared(bf(y ~ x1 * x2, zi ~ x2 * x1)))
  expect_true(shared(bf(y ~ x1 + offset(o), zi ~ x1)))
  expect_false(shared(bf(y ~ x1 + x2, zi ~ x1)))
  expect_false(shared(bf(y ~ x1, zi ~ x1 + offset(o))))
  expect_false(shared(bf(y ~ 0 + x1, zi ~ x1)))
  expect_false(shared(bf(y ~ x1 + (1 | p | g), zi ~ x1 + (1 | g))))
})

test_that("projpred helper gives the KL divergence of zero-inflated models", {
  # the log density of the families
  lpmf <- function(family, y, mu, p, shape) {
    count <- if (grepl("negbinomial$", family)) {
      dnbinom(y, size = shape, mu = mu, log = TRUE)
    } else {
      dpois(y, mu, log = TRUE)
    }
    count0 <- if (grepl("negbinomial$", family)) {
      dnbinom(0, size = shape, mu = mu, log = TRUE)
    } else {
      -mu
    }
    if (grepl("^hurdle", family)) {
      ifelse(y == 0, log(p), log1p(-p) + count - log(-expm1(count0)))
    } else {
      ifelse(y == 0, log(p + (1 - p) * exp(count0)), log1p(-p) + count)
    }
  }
  families <- c("zero_inflated_poisson", "zero_inflated_negbinomial",
                "hurdle_poisson", "hurdle_negbinomial")
  set.seed(1234)
  for (family in families) {
    eta_ref <- matrix(rnorm(6, 1), 2)
    eta_sub <- matrix(rnorm(6, 1), 2)
    zeta_ref <- matrix(rnorm(6), 2)
    zeta_sub <- matrix(rnorm(6), 2)
    shape <- c(0.7, 3)
    kl <- brms:::latent_kl_count(
      family, eta_ref, zeta_ref, eta_sub, zeta_sub, link = "log",
      link_dpar = "logit", shape = shape
    )
    # the sum over the response values
    kl_sum <- kl * NA
    for (s in 1:2) {
      for (i in 1:3) {
        y <- 0:5000
        lr <- lpmf(family, y, exp(eta_ref[s, i]), plogis(zeta_ref[s, i]),
                   shape[s])
        ls <- lpmf(family, y, exp(eta_sub[s, i]), plogis(zeta_sub[s, i]),
                   shape[s])
        kl_sum[s, i] <- sum(exp(lr) * (lr - ls))
      }
    }
    expect_equal(kl, kl_sum, tolerance = 1e-10, info = family)
    # finite values for probabilities of 0 or 1 and for small and large
    # means, and 0 for the same distribution
    eta_edge <- matrix(c(-50, 50, 0, 1, 2, -2), 2)
    zeta_edge <- matrix(c(40, -40, 40, -40, Inf, -Inf), 2)
    kl_edge <- brms:::latent_kl_count(
      family, eta_edge, zeta_edge, eta_edge, zeta_edge, link = "log",
      link_dpar = "logit", shape = c(1e8, 2)
    )
    expect_true(all(is.finite(kl_edge)), info = family)
    expect_equal(kl_edge, matrix(0, 2, 3), info = family)
    kl_edge2 <- brms:::latent_kl_count(
      family, eta_edge, zeta_edge, eta_edge + 1, -zeta_edge, link = "log",
      link_dpar = "logit", shape = c(1e8, 2)
    )
    expect_true(all(!is.na(kl_edge2) & kl_edge2 >= 0), info = family)
    expect_true(all(is.finite(kl_edge2[, 1:2])), info = family)
    # p = 1 against p = 0 is infinite for hurdle models, and -log of the
    # probability of zero of the second distribution for zero-inflated models
    mu_sub <- exp(eta_edge[1, 3] + 1)
    kl_p01 <- switch(family,
      zero_inflated_poisson = mu_sub,
      zero_inflated_negbinomial = 1e8 * log1p(mu_sub / 1e8),
      Inf
    )
    expect_equal(kl_edge2[, 3], c(kl_p01, Inf), tolerance = 1e-12,
                 info = family)
    if (grepl("negbinomial$", family)) {
      # means exp(50) and exp(51) with shape 2: the sum over the response
      # values gives 40 + 2 / e up to an error below 1e-15
      expect_equal(kl_edge2[2, 1], 40 + 2 / exp(1), tolerance = 1e-12,
                   info = family)
    }
  }
})

test_that("projpred helper gives the log likelihood of zero-inflated models", {
  families <- c("zero_inflated_poisson", "zero_inflated_negbinomial",
                "hurdle_poisson", "hurdle_negbinomial")
  ndraws <- 3
  y <- c(0, 0, 0, 2, 4, 1)
  nobs <- length(y)
  # one column per observation, with the pattern c1, c2, c1', c1, c2, c1:
  # c1' is c1 with a mean of 500 in place of 1e8 (cell [2, 3]), because
  # dzero_inflated_poisson() gives -Inf (underflow) for y = 0 with zi = 0 and a
  # mean of 1e8
  mu <- cbind(
    c(1e-300, 1e8, 2), c(0.5, 1e-300, 1e8), c(1e-300, 500, 2),
    c(1e-300, 1e8, 2), c(0.5, 1e-300, 1e8), c(1e-300, 1e8, 2)
  )
  # the probability as a matrix and as one value per draw
  probs <- list(
    matrix(c(0, 1, 0.3, 1, 0, 0.7, 0.5, 0, 1), ndraws, nobs),
    c(0, 0.4, 1)
  )
  y_all <- matrix(y, ndraws, nobs, byrow = TRUE)
  # no NaN and no +Inf
  is_valid <- function(x) !anyNA(x) && all(x < Inf)
  for (family in families) {
    dpar_p <- brms:::latent_shared_dpar(family)
    ll_fun <- get(paste0("log_lik_", family), asNamespace("brms"))
    is_hurdle <- grepl("^hurdle", family)
    mu_fam <- mu
    if (is_hurdle) {
      # dhurdle_*() gives +Inf or NaN for positive responses with 'mu' below
      # about 1e-16, so the hurdle families have a tiny 'mu' only where y = 0
      mu_fam[y_all > 0 & mu < 1e-6] <- 1e-6
    }
    for (p in probs) {
      # the cells with a likelihood of 0
      p_all <- matrix(p, ndraws, nobs)
      ll_zero <- p_all == 1 & y_all > 0
      if (is_hurdle) {
        ll_zero <- ll_zero | (p_all == 0 & y_all == 0)
      }
      prep <- structure(list(ndraws = ndraws, nobs = nobs), class = "brmsprep")
      prep$family <- brmsfamily(family)
      prep$data <- list(Y = y)
      prep$dpars <- list(mu = mu_fam)
      if (grepl("negbinomial$", family)) {
        prep$dpars$shape <- c(0.5, 2, 50)
      }
      prep$dpars[[dpar_p]] <- p
      ll_obs <- do.call(cbind, lapply(seq_len(nobs), ll_fun, prep = prep))
      ll <- brms:::latent_ll_count(family, prep)
      expect_true(is_valid(ll_obs), info = family)
      expect_true(is_valid(ll), info = family)
      expect_identical(ll_obs == -Inf, ll_zero, info = family)
      expect_identical(ll == -Inf, ll_zero, info = family)
      expect_equal(ll, ll_obs, info = family)
    }
    prep$dpars[[dpar_p]] <- c(0.1, 0.2)
    expect_error(brms:::latent_ll_count(family, prep), "length(x) %in%",
                 fixed = TRUE)
  }
})
