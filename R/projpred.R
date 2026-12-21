#' Projection Predictive Variable Selection: Get Reference Model
#'
#' The \code{get_refmodel.brmsfit} method can be used to create the reference
#' model structure which is needed by the \pkg{projpred} package for performing
#' a projection predictive variable selection. This method is called
#' automatically when performing variable selection via
#' \code{\link[projpred:varsel]{varsel}} or
#' \code{\link[projpred:cv_varsel]{cv_varsel}}, so you will rarely need to call
#' it manually yourself.
#'
#' @inheritParams posterior_predict.brmsfit
#' @param cvfun Optional cross-validation function
#' (see \code{\link[projpred:get_refmodel]{get_refmodel}} for details).
#' If \code{NULL} (the default), \code{cvfun} is defined internally
#' based on \code{\link{kfold.brmsfit}}.
#' @param dis Passed to argument \code{dis} of
#'   \code{\link[projpred:init_refmodel]{init_refmodel}}, but leave this at
#'   \code{NULL} unless \pkg{projpred} complains about it.
#' @param latent See argument \code{latent} of
#'   \code{\link[projpred:extend_family]{extend_family}}. Setting this to
#'   \code{TRUE} requires a \pkg{projpred} version >= 3.1.0. For some
#'   families, \pkg{brms} defines the functions for response-scale analyses
#'   (see 'Details').
#' @param brms_seed A seed used to infer seeds for \code{\link{kfold.brmsfit}}
#'   and for sampling group-level effects for new levels (in multilevel models).
#'   If \code{NULL}, then \code{\link{set.seed}} is not called at all. If not
#'   \code{NULL}, then the pseudorandom number generator (PRNG) state is reset
#'   (to the state before calling this function) upon exiting this function.
#' @param cvrefbuilder Optional function that creates the reference model for
#'   one fold of \eqn{K}-fold cross-validation
#'   (see \code{\link[projpred:init_refmodel]{init_refmodel}} for details).
#'   If \code{NULL} (the default), \code{cvrefbuilder} is defined internally
#'   and calls \code{get_refmodel} with the arguments of the original call.
#'   A custom function is needed, for example, if the reference model uses
#'   functions that depend on the posterior draws (see
#'   \code{\link[projpred:extend_family]{extend_family}}). It gets only the
#'   fold-wise fit, so set the other arguments of \code{get_refmodel} inside
#'   it.
#' @param ... Further arguments passed to
#' \code{\link[projpred:init_refmodel]{init_refmodel}}.
#'
#' @details The \code{extract_model_data} function used internally by
#'   \code{get_refmodel.brmsfit} ignores arguments \code{wrhs} and \code{orhs}
#'   (a warning is thrown if these are non-\code{NULL}). For example, arguments
#'   \code{weightsnew} and \code{offsetnew} of
#'   \code{\link[projpred:proj_linpred]{proj_linpred}},
#'   \code{\link[projpred:proj_predict]{proj_predict}}, and
#'   \code{\link[projpred:predict.refmodel]{predict.refmodel}} are passed to
#'   \code{wrhs} and \code{orhs}, respectively.
#'
#'   With \code{latent = TRUE}, \pkg{brms} defines the functions for
#'   response-scale analyses (see the latent-projection vignette of
#'   \pkg{projpred}) for the families \code{gaussian}, \code{bernoulli},
#'   \code{binomial}, \code{poisson}, \code{negbinomial},
#'   \code{zero_inflated_poisson}, \code{zero_inflated_negbinomial},
#'   \code{hurdle_poisson}, \code{hurdle_negbinomial}, \code{weibull},
#'   \code{lognormal}, \code{beta_binomial}, \code{zero_inflated_binomial},
#'   and \code{zero_inflated_beta_binomial}. These functions support the
#'   addition terms \code{cens} (except interval censoring), \code{trunc}
#'   (with the same bounds for all observations; not for the beta-binomial,
#'   zero-inflated, and hurdle families), and \code{trials}. For
#'   \code{binomial} models with one trial per observation and without
#'   \code{cens} and \code{trunc}, and for \code{poisson} and \code{bernoulli}
#'   models without addition terms, \pkg{projpred} defines the functions
#'   instead. For other families and addition terms, \pkg{brms} gives a
#'   warning, and the response-scale results are \code{NA} or not valid. For
#'   \code{binomial} models, it gives an error instead, unless the user passes
#'   all of \code{latent_ilink}, \code{latent_ll_oscale}, and
#'   \code{latent_ppd_oscale}.
#'
#'   \pkg{projpred} does not support distributional models, with two
#'   exceptions. The first exception is a distributional parameter with only
#'   an intercept in its formula, for example \code{zi ~ 1}. \pkg{projpred}
#'   selects no terms for this parameter. The response-scale functions of
#'   \pkg{brms} use its draws in the same way as the draws of a parameter
#'   without a formula. For \code{sigma} of \code{gaussian} and
#'   \code{lognormal} models and for \code{shape} of \code{Gamma} models, its
#'   draws are the default of argument \code{dis}. This exception does not
#'   apply to the parameters \code{mu} of mixture models and \code{disc} of
#'   ordinal models.
#'
#'   The second exception needs \code{latent = TRUE}: the families
#'   \code{zero_inflated_poisson} and \code{zero_inflated_negbinomial} with a
#'   formula for \code{zi}, and \code{hurdle_poisson} and
#'   \code{hurdle_negbinomial} with a formula for \code{hu}. This formula must
#'   have the same terms as the formula of \code{mu}, written in the same way
#'   (the order of the terms and of the variables of an interaction can
#'   differ), and no offset. The submodels then have the same terms for both
#'   parameters. The search uses the Kullback-Leibler divergence of the
#'   response distributions. \pkg{brms} computes it from the latent predictors
#'   of both parameters, with the \code{shape} of each posterior draw for the
#'   negative binomial families, and without the censoring. The addition term
#'   \code{trunc} is not supported in this case. For the functions of
#'   \pkg{projpred} that do not support this case, see argument \code{dpars}
#'   of \code{\link[projpred:init_refmodel]{init_refmodel}}.
#'
#'   With \code{latent = FALSE}, \pkg{projpred} ignores the addition terms
#'   \code{se}, \code{mi} (with argument \code{sdy}), \code{trunc},
#'   \code{cens}, and \code{rate}, and \pkg{brms} gives a warning. Models with
#'   \code{se(sigma = FALSE)} and \code{latent = FALSE} and models with missing
#'   response values (\code{mi()}) give an error.
#'
#' @return A \code{refmodel} object to be used in conjunction with the
#'   \pkg{projpred} package.
#'
#' @examples
#' \dontrun{
#' # fit a simple model
#' fit <- brm(count ~ zAge + zBase * Trt,
#'            data = epilepsy, family = poisson())
#' summary(fit)
#'
#' # The following code requires the 'projpred' package to be installed:
#' library(projpred)
#'
#' # perform variable selection without cross-validation
#' vs <- varsel(fit)
#' summary(vs)
#' plot(vs)
#'
#' # perform variable selection with cross-validation
#' cv_vs <- cv_varsel(fit)
#' summary(cv_vs)
#' plot(cv_vs)
#' }
#' @exportS3Method projpred::get_refmodel brmsfit
get_refmodel.brmsfit <- function(object, newdata = NULL, resp = NULL,
                                 cvfun = NULL, dis = NULL, latent = FALSE,
                                 brms_seed = NULL, cvrefbuilder = NULL, ...) {
  require_package("projpred")
  object <- restructure(object)
  stopifnot_resp(object, resp)
  resp <- validate_resp(resp, object, multiple = FALSE)
  formula <- formula(object)
  if (!is.null(resp)) {
    formula <- formula$forms[[resp]]
  }

  # Infer "sub-seeds":
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
  }
  if (!is.null(brms_seed)) {
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(brms_seed)
  }
  kfold_seed <- sample.int(.Machine$integer.max, 1)
  refprd_seed <- sample.int(.Machine$integer.max, 1)

  # prepare the family object for use in projpred
  family <- family(object, resp = resp)
  family_name <- family$family
  if (family$family == "bernoulli") {
    family$family <- "binomial"
  } else if (family$family == "gamma") {
    family$family <- "Gamma"
  } else if (family$family == "beta") {
    family$family <- "Beta"
  }
  aug_data <- (is_categorical(family) || is_ordinal(family)) && !latent
  # For the augmented-data and the latent approach, do not re-define the family
  # to preserve family-specific extra arguments ("extra" meaning "additionally
  # to `link`") like `refcat` and `thresholds` (see ?brmsfamily):
  if (!aug_data && !latent) {
    family <- get(family$family, mode = "function")(link = family$link)
  }

  # check if the model is supported by projpred
  bterms <- brmsterms(formula)
  # the predicted dpars other than 'mu' (see latent_shared_dpar())
  dpars_pred <- character(0)
  if (!conv_cats_dpars(family)) {
    # a dpar with only an intercept (for example 'zi ~ 1') has no terms to
    # select, so brms uses its draws as those of a dpar without a formula
    # (except for the 'mu' dpars of mixtures and for 'disc')
    dpars_other <- setdiff(names(bterms$dpars), "mu")
    icpt_only <- ulapply(bterms$dpars[dpars_other], is_intercept_only_dpar) &
      !dpar_class(dpars_other) %in% c("mu", "disc")
    dpars_pred <- dpars_other[!icpt_only]
    shared <- latent &&
      identical(dpars_pred, latent_shared_dpar(family_name)) &&
      all(ulapply(dpars_pred, function(dp) {
        has_shared_terms(bterms$dpars$mu, bterms$dpars[[dp]])
      }))
    if (length(dpars_pred) && !shared) {
      dpar_shared <- latent_shared_dpar(family_name)
      stop2("Projpred does not support distributional models.",
            str_if(length(dpar_shared),
                   paste0(" An exception is a formula of '", dpar_shared,
                          "' with the terms of 'mu' and 'latent = TRUE'.")))
    }
    if (length(dpars_pred) &&
        !"dpars" %in% names(formals(projpred::init_refmodel))) {
      stop2("Distributional models need a version of projpred that ",
            "supports them. Please update package 'projpred'.")
    }
  }
  if (conv_cats_dpars(family) && length(formula$pforms)) {
    stop2("Projpred does not support category-specific formulas.")
  }
  if (length(bterms$nlpars) > 0L) {
    stop2("Projpred does not support non-linear models.")
  }
  # get_effect() checks the terms of all dpars: if conv_cats_dpars(family),
  # the dpars are 'mu<category>' (no 'mu'); other dpars stopped above, have
  # only an intercept, or have the terms of 'mu' (see has_shared_terms())
  not_ok_term_types <- setdiff(
    all_term_types(), c("fe", "re", "offset", "sm", "sp")
  )
  has_not_ok <- ulapply(not_ok_term_types, function(t) {
    length(get_effect(bterms, target = t)) > 0L
  })
  if (any(has_not_ok)) {
    stop2("Projpred only supports standard multilevel, smoothing, and ",
          "monotonic terms as well as offsets.")
  }
  sp_terms <- get_effect(bterms, target = "sp")
  if (length(sp_terms)) {
    # 'sp' terms are mo(), me(), and mi() terms (see terms_sp())
    uni_me <- ulapply(sp_terms, attr, "uni_me")
    uni_mi <- ulapply(sp_terms, attr, "uni_mi")
    if (length(uni_me) || length(uni_mi)) {
      stop2("Projpred does not support me() or mi() terms.")
    }
    # check for the feature instead of a version number, so that development
    # versions of projpred with mo() support also work
    if (!"mo_effects" %in% getNamespaceExports("projpred")) {
      stop2("Monotonic terms need a version of projpred that supports them. ",
            "Please update package 'projpred'.")
    }
  }

  # projpred does not impute missing responses
  if (is.formula(bterms$adforms$mi)) {
    y <- model.response(model.frame(bterms$respform, object$data,
                                    na.action = na.pass))
    if (anyNA(y)) {
      stop2("Projpred does not support missing response values ",
            "(addition argument 'mi').")
    }
  }
  # the traditional projection has no submodel with a fixed SD per observation
  if (!latent && no_sigma(bterms)) {
    stop2("Projpred does not support addition argument 'se' with ",
          "'sigma = FALSE' if 'latent = FALSE'.")
  }

  # the unique numbers of trials of the fit, for the families with
  # 'trials = TRUE' in latent_oscale_families(); only the response-scale
  # functions use them, so projpred gets observation weights of 1
  trials_fit <- NULL
  # formula of the numbers of trials of each observation, which projpred
  # passes to the response-scale functions of brms
  trials_var <- NULL
  if (latent) {
    # the response-scale functions of brms need arguments 'latent_epred' and
    # 'latent_oscale_vars' of projpred::extend_family()
    require_package("projpred", "3.1.0")
    # brms adds its functions only if the user passes none of these arguments
    oscale_args <- c("latent_ilink", "latent_ll_oscale", "latent_ppd_oscale",
                     "latent_epred", "latent_y_unqs", "latent_oscale_vars",
                     "latent_kl_oscale")
    user_oscale <- any(oscale_args %in% names(list(...)))
    if (length(dpars_pred)) {
      # the response-scale functions must take the latent predictors of all
      # predicted dpars, so brms needs functions for the whole model
      dpar_funs <- c("latent_ilink", "latent_ll_oscale", "latent_ppd_oscale",
                     "latent_kl_oscale")
      if (user_oscale && !all(dpar_funs %in% names(list(...)))) {
        stop2("Projpred needs all of ", collapse_comma(dpar_funs), " for a ",
              "formula of '", dpars_pred, "' if you pass some of the ",
              "response-scale functions (see ?projpred::extend_family).")
      }
      unsupported <- latent_oscale_unsupported(
        family_name, bterms, data = object$data
      )
      if (!user_oscale && !is.null(unsupported)) {
        stop2("Projpred does not support a formula of '", dpars_pred,
              "' with ", unsupported, ".")
      }
    }
    # the latent projection of projpred does not support observation weights
    mdata <- .extract_model_data(object, resp = resp, extract_y = FALSE)
    # binomial models with one trial per observation and without 'cens' and
    # 'trunc' use the functions of projpred (which ignore 'cens' and 'trunc')
    binom_ad <- c("cens", "trunc")
    binom_ad <- any(ulapply(bterms$adforms[binom_ad], is.formula))
    binom_one <- family_name == "binomial" && !binom_ad &&
      isTRUE(all((object$brms_latent_trials %||% mdata$weights) == 1))
    if (latent_uses_trials(family_name) && !binom_one) {
      # K-fold refits take the numbers of trials from the full fit (see
      # 'cvrefbuilder' below), so that all folds use the same functions
      trials_fit <- object$brms_latent_trials %||% unique(mdata$weights)
      # with observation weights of 1, the binomial functions of projpred
      # would use one trial per observation and ignore 'cens' and 'trunc',
      # so these binomial models need all response-scale functions from brms
      # or from the user
      binom_hint <- paste0(
        "Pass all of 'latent_ilink', 'latent_ll_oscale', and ",
        "'latent_ppd_oscale' via '...' (see ?projpred::extend_family)."
      )
      if (!user_oscale) {
        # standata() requires a 'trials' term for these families
        trials_expr <- get_ad_expr(bterms, "trials", "trials")
        trials_var <- str2formula(
          paste0("I(", trials_expr, ")"),
          env = environment(bterms$adforms$trials)
        )
        unsupported <- latent_oscale_unsupported(
          family_name, bterms, data = object$data
        )
        if (!is.null(unsupported) && family_name == "binomial") {
          stop2("brms has no response-scale functions of the latent ",
                "projection for family 'binomial' with ", unsupported, ". ",
                binom_hint)
        }
      } else if (family_name == "binomial") {
        binom_funs <- c("latent_ilink", "latent_ll_oscale",
                        "latent_ppd_oscale")
        if (!all(binom_funs %in% names(list(...)))) {
          stop2("brms does not add its response-scale functions for family ",
                "'binomial' if you pass some of them. ", binom_hint)
        }
      }
    } else if (!isTRUE(all(mdata$weights == 1))) {
      stop2("Projpred does not support 'weights' or 'trials' other than 1 ",
            "in the latent projection.")
    }
  }

  # only use the raw formula for selection of terms
  formula <- formula$formula
  # LHS should only contain the response variable
  formula[[2]] <- bterms$respform[[2]]

  # keep the user's `dis` (possibly `NULL`) for the K-fold refits, so that
  # each refit computes its default `dis` from its own draws
  dis_user <- dis
  # projpred requires the dispersion parameter if present
  if (is.null(dis) && !latent) {
    if (family$family == "gaussian") {
      dis <- dpar_draws_projpred(object, "sigma", bterms = bterms, resp = resp)
    } else if (family$family == "Gamma") {
      dis <- dpar_draws_projpred(object, "shape", bterms = bterms, resp = resp)
    }
  } else if (is.null(dis) && latent) {
    # the SD of the latent Gaussian distribution, if the family has a dpar
    # for it (see latent_oscale_families())
    dis_dpar <- latent_dis_dpar(family_name, family$link)
    # with 'se(sigma = FALSE)', 'sigma' is fixed at 0
    if (!is.null(dis_dpar) && !no_sigma(bterms)) {
      dis <- dpar_draws_projpred(object, dis_dpar, bterms = bterms,
                                 resp = resp)
    }
  }

  # allows to handle additional arguments implicitly
  extract_model_data <- function(object, newdata = NULL, ...) {
    out <- .extract_model_data(object, newdata = newdata, resp = resp, ...)
    if (!is.null(trials_fit)) {
      # only the response-scale functions use the numbers of trials (see
      # 'trials_fit' above), so projpred gets observation weights of 1
      out$weights <- rep(1, length(out$weights))
    }
    out
  }

  # The default `ref_predfun` from projpred does not set `allow_new_levels`, so
  # use a customized `ref_predfun` which also handles some preparations for the
  # augmented-data projection:
  ref_predfun <- function(fit, newdata = NULL) {
    # Setting a seed is necessary for reproducible sampling of group-level
    # effects for new levels:
    if (exists(".Random.seed", envir = .GlobalEnv)) {
      rng_state_old <- get(".Random.seed", envir = .GlobalEnv)
      on.exit(assign(".Random.seed", rng_state_old, envir = .GlobalEnv))
    }
    set.seed(refprd_seed)
    lprd_args <- nlist(
      object = fit, newdata, resp, allow_new_levels = TRUE,
      sample_new_levels = "gaussian"
    )
    if (is_ordinal(family) && !latent) {
      c(lprd_args) <- list(incl_thres = TRUE)
    }
    out <- do_call(posterior_linpred, lprd_args)
    if (length(dim(out)) == 2) {
      out <- t(out)
    }
    if (length(dpars_pred)) {
      # one matrix of latent predictors per predicted dpar (argument 'dpars'
      # of projpred::init_refmodel()), with the same group-level effects of
      # new levels
      out <- list(mu = out)
      for (dp in dpars_pred) {
        set.seed(refprd_seed)
        lprd_args$dpar <- dp
        out[[dp]] <- t(do_call(posterior_linpred, lprd_args))
      }
    }
    out
  }

  if (utils::packageVersion("projpred") <= "2.0.2" && NROW(object$ranef)) {
    warning2("In projpred versions <= 2.0.2, projpred's K-fold CV results may ",
             "not be reproducible for multilevel brms reference models.")
  }

  # extract a list of K-fold sub-models
  if (is.null(cvfun)) {
    cvfun <- function(folds, ...) {
      kfold(
        object, K = max(folds), save_fits = TRUE, folds = folds,
        seed = kfold_seed, ...
      )$fits[, "fit"]
    }
  } else {
    if (!is.function(cvfun)) {
      stop2("'cvfun' should be a function.")
    }
  }

  if (is.null(cvrefbuilder)) {
    cvrefbuilder <- function(cvfit) {
      # For `brms_seed` in fold `cvfit$projpred_k` (= k) of K, choose a new
      # seed which is based on the original `brms_seed`:
      if (is.null(brms_seed)) {
        brms_seed_k <- NULL
      } else {
        brms_seed_k <- brms_seed + cvfit$projpred_k
      }
      # the numbers of trials of the full fit decide whether brms defines
      # the response-scale functions
      cvfit$brms_latent_trials <- trials_fit
      projpred::get_refmodel(cvfit, resp = resp, dis = dis_user,
                             latent = latent, brms_seed = brms_seed_k,
                             called_from_cvrefbuilder = TRUE, ...)
    }
  } else {
    if (!is.function(cvrefbuilder)) {
      stop2("'cvrefbuilder' should be a function.")
    }
  }

  # prepare data passed to projpred
  if (!is.null(newdata)) {
    warning2("Argument 'newdata' of get_refmodel.brmsfit() is deprecated and ",
             "will be removed in the future.")
  }
  data <- current_data(
    object, newdata, resp = resp, check_response = TRUE,
    allow_new_levels = TRUE
  )
  attr(data, "terms") <- NULL
  args <- nlist(
    object, data, formula, family, dis, ref_predfun,
    cvfun, extract_model_data, cvrefbuilder, latent, ...
  )
  from_cvrefbuilder <- isTRUE(args[["called_from_cvrefbuilder"]])
  if (length(dpars_pred)) {
    args$dpars <- c("mu", dpars_pred)
  }
  if (aug_data) {
    c(args) <- list(
      augdat_link = get(paste0("link_", family$family), mode = "function"),
      augdat_ilink = get(paste0("inv_link_", family$family), mode = "function")
    )
    if (is_ordinal(family)) {
      c(args) <- list(
        augdat_args_link = list(link = family$link),
        augdat_args_ilink = list(link = family$link)
      )
    }
  } else if (latent) {
    if (family$family == "cumulative") {
      args$latent_ilink <- latent_ilink_cumulative(
        object = object, family = family, bterms = bterms, resp = resp
      )
    } else if (!user_oscale) {
      c(args) <- latent_oscale_funs(
        object = object, family = family, family_name = family_name,
        bterms = bterms, resp = resp, trials = trials_fit,
        trials_var = trials_var, warn = !from_cvrefbuilder,
        dpars_pred = dpars_pred
      )
    }
    # TODO: If requested by users, add response-scale support for more families.
    # Ordinal families other than cumulative() need a `latent_ilink` function
    # that gives the category probabilities (projpred has the other functions
    # for categorical responses). Families with a numeric response can be added
    # in latent_oscale_families().
  }
  out <- do_call(projpred::init_refmodel, args)
  # warn only after projpred accepted the model (for example the family)
  if (!latent && !from_cvrefbuilder) {
    warn_projpred_ignored_ad(family_name, bterms, data = object$data)
  }
  out
}

# auxiliary data required in predictions via projpred
# @return a named list with slots 'y', 'weights', and 'offset'
.extract_model_data <- function(object, newdata = NULL, resp = NULL,
                                extract_y = TRUE, wrhs = NULL, orhs = NULL,
                                ...) {
  stopifnot(is.brmsfit(object))
  resp <- validate_resp(resp, object, multiple = FALSE)
  if (utils::packageVersion("projpred") >= "2.8.0") {
    if (!is.null(wrhs)) warn_wrhs_orhs("wrhs")
    if (!is.null(orhs)) warn_wrhs_orhs("orhs")
  }

  # extract the response variable manually instead of from standata
  # so that it passes input checks of validate_newdata later on (#1314)
  formula <- formula(object)
  if (!is.null(resp)) {
    formula <- formula$forms[[resp]]
  }
  bterms <- brmsterms(formula)
  y <- NULL
  if (extract_y) {
    data <- current_data(
      object, newdata, resp = resp, check_response = TRUE,
      allow_new_levels = TRUE, req_vars = all.vars(bterms$respform)
    )
    y <- model.response(model.frame(bterms$respform, data, na.action = na.pass))
    y <- unname(y)
  }

  # extract relevant auxiliary data (offsets and weights (or numbers of trials))
  # call standata to ensure the correct format of the data
  # For this, we use `check_response = FALSE` and only include offsets and
  # weights (or numbers of trials) in `req_vars` because of issue #1457 (note
  # that all.vars(NULL) gives character(0), as desired).
  req_vars <- unlist(lapply(bterms$dpars, function(x) all.vars(x[["offset"]])))
  req_vars <- unique(req_vars)
  c(req_vars) <- all.vars(bterms$adforms$weights)
  c(req_vars) <- all.vars(bterms$adforms$trials)
  args <- nlist(
    object, newdata, resp,
    allow_new_levels = TRUE,
    check_response = FALSE,
    internal = TRUE,
    req_vars = req_vars
  )
  # NOTE: Missing weights don't cause an error here (see #1459)
  sdata <- do_call(standata, args)

  usc_resp <- usc(resp)
  N <- sdata[[paste0("N", usc_resp)]]
  weights <- as.vector(sdata[[paste0("weights", usc_resp)]])
  trials <- as.vector(sdata[[paste0("trials", usc_resp)]])
  if (is_binary(formula)) {
    trials <- rep(1, N)
  }
  if (!is.null(trials)) {
    if (!is.null(weights)) {
      stop2("Projpred cannot handle 'trials' and 'weights' at the same time.")
    }
    weights <- trials
  }
  if (is.null(weights)) {
    weights <- rep(1, N)
  }
  offset <- as.vector(sdata[[paste0("offsets", usc_resp)]])
  if (is.null(offset)) {
    offset <- rep(0, N)
  }
  nlist(y, weights, offset)
}

# Helper function for throwing a warning if argument `wrhs` or `orhs` is
# non-`NULL`.
warn_wrhs_orhs <- function(arg_nm) {
  warning2("Argument `", arg_nm, "` is currently ignored. See section ",
           "'Details' of `?brms:::get_refmodel.brmsfit` for details.")
}

# Construct the inverse-link function required for the latent projection in case
# of the cumulative family.
#
# @param object See argument `object` of get_refmodel.brmsfit(), but here, the
#   `object` as modified inside of get_refmodel.brmsfit() is required.
# @param family The `family` object corresponding to `object` (taking `resp`
#   into account). Could be re-inferred from `object` and `resp`, but for
#   computational efficiency, this is avoided.
# @param bterms The `brmsterms` object corresponding to `object` (or rather
#   `object`'s `formula`, taking `resp` into account). Could be re-inferred from
#   `object` and `resp`, but for computational efficiency, this is avoided.
# @param resp See argument `resp` of get_refmodel.brmsfit(), but here, the
#   `resp` as modified inside of get_refmodel.brmsfit() is required.
#
# @return A function to be supplied to projpred::extend_family()'s argument
#   `latent_ilink`.
latent_ilink_cumulative <- function(object, family, bterms, resp) {
  stopifnot(!is.null(family$cats))
  draws_mat <- as_draws_matrix(object)
  thres_regex <- paste0("^b", usc(combine_prefix(bterms)), "_Intercept\\[")
  thres_draws <- prepare_draws(draws_mat, variable = thres_regex, regex = TRUE)
  if (ncol(thres_draws) > length(family$cats) - 1L) {
    stop2("Currently, projpred does not support group-specific thresholds ",
          "(argument `gr` of resp_thres()).")
  }
  # Note: Currently, `disc` should always be constantly 1 because
  # distributional models are not allowed here.
  disc_regex <- paste0("^", "disc", resp, "$")
  disc_draws <- prepare_draws(draws_mat, variable = disc_regex, regex = TRUE)

  out <- function(lpreds, cl_ref, wdraws_ref = rep(1, length(cl_ref))) {
    thres_agg <- projpred::cl_agg(thres_draws, cl = cl_ref, wdraws = wdraws_ref)
    disc_agg <- projpred::cl_agg(disc_draws, cl = cl_ref, wdraws = wdraws_ref)
    disc_agg <- as.vector(disc_agg)
    lpreds_thres <- apply(thres_agg, 2, function(thres_agg_c) {
      # Notes on dimensionalities (with S_agg = `nrow(lpreds)`):
      # * `disc_agg` is a vector of length S_agg (because `disc` is not
      #   predicted here),
      # * `thres_agg` is S_agg x C_lat (with C_lat = `ncats - 1L` =
      #   `nthres`) and thus `thres_agg_c` is a vector of length S_agg,
      # * `lpreds` is S_agg x N (with N denoting the number of (possibly
      #   new) observations (not necessarily the original number of
      #   observations)).
      disc_agg * (thres_agg_c - lpreds)
    }, simplify = FALSE)
    # Coerce to an S_agg x N x C_lat array:
    lpreds_thres <- do.call(abind, c(lpreds_thres, rev.along = 0))
    # Transform to response space, yielding an S_agg x N x C_cat array:
    return(inv_link_cumulative(lpreds_thres, link = family$link))
  }
  # Free up some memory (keeping `draws_mat` would lead to unnecessary memory
  # usage because `draws_mat` would continue to live in the environment of the
  # returned function):
  rm(draws_mat)
  out
}

# Families for which brms defines the functions required for response-scale
# analyses with the latent projection. The functions call log_lik_<family>(),
# posterior_predict_<family>(), and posterior_epred_<family>() with `mu`
# replaced by the (projected) predictions. A family can be added here if these
# functions use only `mu`, dpars without predictors (at most an intercept, see
# is_intercept_only_dpar()), and the data elements set in latent_oscale_funs()
# (`Y`, `cens`, `lb`, `ub`, and `trials`).
# Element `dis` names a dpar that is the SD of the latent Gaussian distribution
# if the link is the identity (see latent_dis_dpar()).
# Element `trials` is TRUE if the functions use the numbers of trials. projpred
# passes the numbers of trials of each observation (argument
# `latent_oscale_vars` of extend_family()).
latent_oscale_families <- function() {
  list(
    gaussian = list(dis = "sigma"),
    bernoulli = list(),
    poisson = list(),
    negbinomial = list(),
    zero_inflated_poisson = list(),
    zero_inflated_negbinomial = list(),
    hurdle_poisson = list(),
    hurdle_negbinomial = list(),
    weibull = list(),
    lognormal = list(dis = "sigma"),
    # with one trial per observation, projpred defines the functions
    binomial = list(trials = TRUE),
    beta_binomial = list(trials = TRUE),
    zero_inflated_binomial = list(trials = TRUE),
    zero_inflated_beta_binomial = list(trials = TRUE)
  )
}

# The dpar that is the SD of the latent Gaussian distribution. Its draws are the
# default of argument `dis` of get_refmodel.brmsfit(), and the functions of
# latent_oscale_funs() take it from their argument `dis`, so that submodels use
# their projected SD. With other links than the identity, the dpar is not the
# SD of the latent Gaussian distribution, and its draws are aggregated as those
# of other dpars.
# @return The name of the dpar or NULL.
latent_dis_dpar <- function(family_name, link) {
  if (link != "identity") {
    return(NULL)
  }
  latent_oscale_families()[[family_name]]$dis
}

# Does the formula of a dpar have only an intercept (for example 'zi ~ 1')?
# @param bterms_dpar The element of the dpar in `brmsterms()$dpars`.
# @return TRUE or FALSE.
is_intercept_only_dpar <- function(bterms_dpar) {
  if (!is.btl(bterms_dpar)) {
    # a non-linear formula of the dpar
    return(FALSE)
  }
  fe_terms <- terms(bterms_dpar$fe)
  other_types <- setdiff(all_term_types(), "fe")
  has_other <- ulapply(other_types, function(t) {
    length(get_effect(bterms_dpar, target = t)) > 0L
  })
  attr(fe_terms, "intercept") == 1L &&
    !length(attr(fe_terms, "term.labels")) && !any(has_other)
}

# The dpar that the latent projection supports with the same terms as 'mu'
# (argument 'dpars' of projpred::init_refmodel()). The response-scale functions
# of latent_oscale_funs() support it, including the KL divergence of
# latent_kl_count().
# @param family_name The brms name of the family.
# @return The name of the dpar or character(0).
latent_shared_dpar <- function(family_name) {
  switch(family_name,
    zero_inflated_poisson = ,
    zero_inflated_negbinomial = "zi",
    hurdle_poisson = ,
    hurdle_negbinomial = "hu",
    character(0)
  )
}

# Does the formula of a dpar have the same terms as the formula of 'mu', and
# no offset?
# @param bterms_mu,bterms_dpar The elements of 'mu' and of the dpar in
#   `brmsterms()$dpars`.
# @return TRUE or FALSE.
has_shared_terms <- function(bterms_mu, bterms_dpar) {
  if (!is.btl(bterms_mu) || !is.btl(bterms_dpar)) {
    return(FALSE)
  }
  terms_mu <- terms(bterms_mu$formula)
  terms_dpar <- terms(bterms_dpar$formula)
  # each term as the sorted names of its variables, so that the order of the
  # variables of an interaction does not matter
  term_keys <- function(trms) {
    fac <- attr(trms, "factors")
    if (!length(fac)) {
      return(character(0))
    }
    apply(fac, 2, function(col) {
      paste(sort(rownames(fac)[col > 0]), collapse = ":")
    })
  }
  setequal(term_keys(terms_mu), term_keys(terms_dpar)) &&
    attr(terms_mu, "intercept") == attr(terms_dpar, "intercept") &&
    is.null(attr(terms_dpar, "offset"))
}

# The draws of a dpar without a formula or with only an intercept (see
# is_intercept_only_dpar()), on the scale of the dpar.
# @param object A brmsfit object.
# @param dpar The name of the dpar.
# @param bterms The brmsterms object of the response.
# @param resp The name of the response or NULL.
# @return A vector with one value per draw.
dpar_draws_projpred <- function(object, dpar, bterms, resp = NULL) {
  if (dpar %in% names(bterms$dpars)) {
    # the predictions are the same for all observations
    out <- posterior_linpred(object, resp = resp, dpar = dpar,
                             transform = TRUE)
    return(as.vector(out[, 1]))
  }
  variable <- paste0(dpar, usc(resp))
  as.data.frame(object, variable = variable)[[variable]]
}

# Do the response-scale functions of the family use the numbers of trials (see
# latent_oscale_families())?
latent_uses_trials <- function(family_name) {
  isTRUE(latent_oscale_families()[[family_name]]$trials)
}

# Check if brms can define the response-scale functions of the latent
# projection for a family other than categorical and ordinal ones, and for
# binomial models with numbers of trials other than 1 (projpred defines the
# functions for binomial models with one trial per observation).
#
# @param family_name The brms name of the family.
# @param bterms A brmsterms object.
# @param data The data of the model.
#
# @return NULL if brms can define the functions. Otherwise, the reason for the
#   warning of latent_oscale_funs().
latent_oscale_unsupported <- function(family_name, bterms, data) {
  if (!family_name %in% names(latent_oscale_families())) {
    out <- paste0("family '", family_name, "'")
    ad <- c("se", "mi", "cens", "trunc", "rate")
    ad <- ad[ulapply(bterms$adforms[ad], is.formula)]
    if (length(ad)) {
      out <- paste0(out, " with addition argument(s) ", collapse_comma(ad))
    }
    return(out)
  }
  if (is.formula(bterms$adforms$se)) {
    # the functions do not get the standard errors of new observations
    return("addition argument 'se'")
  }
  if (!is.null(get_ad_expr(bterms, "mi", "sdy"))) {
    # the functions do not get the measurement errors of new observations
    return("addition argument 'mi'")
  }
  if (has_interval_cens(bterms)) {
    return("interval censoring")
  }
  if (is.formula(bterms$adforms$rate)) {
    return("addition argument 'rate'")
  }
  bounds <- trunc_bounds(bterms, data = data)
  if (length(unique(bounds$lb)) > 1L || length(unique(bounds$ub)) > 1L) {
    return("truncation bounds that vary between observations")
  }
  if (is.formula(bterms$adforms$trunc)) {
    # the expected values of truncated models need this function (see
    # posterior_epred_trunc())
    epred_trunc_fun <- paste0("posterior_epred_trunc_", family_name)
    epred_trunc_fun <- try(
      get(epred_trunc_fun, asNamespace("brms")), silent = TRUE
    )
    if (is_try_error(epred_trunc_fun)) {
      return(paste0("addition argument 'trunc' in family '", family_name, "'"))
    }
  }
  NULL
}

# Warn if the model has addition terms of the response that the traditional
# projection (`latent = FALSE`) ignores. projpred gets the formula without
# these terms, so the projection and the performance statistics use the model
# without them.
#
# @param family_name The brms name of the family.
# @param bterms A brmsterms object.
# @param data The data of the model. In multivariate models with addition term
#   `subset`, it also has the rows that the response does not use. The checks
#   of `trunc`, `cens`, and `rate` include these rows, so a warning without
#   need is possible.
#
# @return NULL (invisibly).
warn_projpred_ignored_ad <- function(family_name, bterms, data) {
  ad <- character(0)
  if (is.formula(bterms$adforms$se)) {
    # 'se' with 'sigma = FALSE' stopped before
    c(ad) <- "se"
  }
  if (!is.null(get_ad_expr(bterms, "mi", "sdy"))) {
    # measurement error of the response
    c(ad) <- "mi"
  }
  bounds <- trunc_bounds(bterms, data = data)
  if (any(is.finite(c(bounds$lb, bounds$ub)))) {
    c(ad) <- "trunc"
  }
  if (any(get_cens(bterms, data) != 0, na.rm = TRUE)) {
    c(ad) <- "cens"
  }
  if (is.formula(bterms$adforms$rate) &&
      any(get_ad_values(bterms, "rate", "denom", data) != 1, na.rm = TRUE)) {
    c(ad) <- "rate"
  }
  if (!length(ad)) {
    return(invisible(NULL))
  }
  msg <- paste0(
    "Projpred ignores the addition argument(s) ", collapse_comma(ad),
    " of the response if 'latent = FALSE'. The projection and the ",
    "performance statistics use the model without these arguments."
  )
  # the latent projection does not support observation weights
  latent_ok <-
    is.null(latent_oscale_unsupported(family_name, bterms, data = data)) &&
    !is.formula(bterms$adforms$weights)
  if (latent_ok) {
    msg <- paste0(msg, " Use 'latent = TRUE', which supports these arguments.")
  }
  warning2(msg)
  invisible(NULL)
}

# Does the model have addition terms that the response-scale functions of
# projpred do not support (all except 'weights' and 'trials')?
has_latent_oscale_ad <- function(bterms) {
  ad <- c("se", "mi", "cens", "trunc", "rate", "subset", "vreal", "vint")
  any(ulapply(bterms$adforms[ad], is.formula))
}

# The name of the column of `data_oscale` that projpred gives to the variable
# `x` of `latent_oscale_vars` (as deparse1(), which needs R >= 4.0.0).
oscale_var_label <- function(x) {
  paste(deparse(x, width.cutoff = 500L), collapse = " ")
}

# Construct the functions required for response-scale analyses with the latent
# projection for the families in latent_oscale_families().
#
# @param object, family, bterms, resp See latent_ilink_cumulative().
# @param family_name The brms name of the family.
# @param trials The unique numbers of trials of the model (only used for the
#   families with `trials = TRUE` in latent_oscale_families()).
# @param trials_var The formula of the numbers of trials of each observation
#   (see get_refmodel.brmsfit()), or NULL. If not NULL, the functions take the
#   numbers of trials from argument `data_oscale` instead of `trials`.
# @param warn Warn if the model is not supported?
# @param dpars_pred The predicted dpars other than 'mu' (see
#   latent_shared_dpar()). With such a dpar, the functions get a named list
#   of latent predictors of 'mu' and these dpars instead of 'mu' alone.
#
# @return NULL if projpred defines the functions for the family or if the
#   model is not supported. Otherwise, a named list with elements
#   `latent_ilink`, `latent_ll_oscale`, `latent_ppd_oscale`, `latent_epred`,
#   (with `trials_var`) `latent_oscale_vars`, and (with `dpars_pred`)
#   `latent_kl_oscale` to be passed to projpred::extend_family().
latent_oscale_funs <- function(object, family, family_name, bterms, resp,
                               trials = NULL, trials_var = NULL,
                               warn = TRUE, dpars_pred = character(0)) {
  # evaluate the arguments now: the returned functions keep the environment
  # of this call, and an argument that is not evaluated keeps the environment
  # of the caller, which holds the fit
  force(resp)
  force(trials)
  force(trials_var)
  force(dpars_pred)
  warn <- as_one_logical(warn)
  # binomial models with one trial per observation and without 'cens' and
  # 'trunc' (no 'trials' here, see get_refmodel.brmsfit()) use the functions
  # of projpred; so do Poisson and Bernoulli models without addition terms
  # (the functions of projpred are vectorized and faster)
  if ((family_name == "binomial" && is.null(trials)) ||
      is_categorical(family) || is_ordinal(family) ||
      (family_name %in% c("poisson", "bernoulli") &&
       !has_latent_oscale_ad(bterms))) {
    # projpred defines the functions for these families
    return(NULL)
  } else {
    # use the model data instead of prepare_predictions(), so that this check
    # also works for fits without draws ('empty = TRUE')
    unsupported <- latent_oscale_unsupported(
      family_name, bterms, data = object$data
    )
  }
  if (!is.null(unsupported)) {
    if (warn) {
      warning2("The response-scale functions of the latent projection are ",
               "not yet implemented in brms for ", unsupported, ", so the ",
               "response-scale results are NA or not valid. Pass these ",
               "functions via '...' (see ?projpred::extend_family).")
    }
    return(NULL)
  }

  prep <- prepare_predictions(object, resp = resp)
  # Free up some memory (keeping `object` would lead to unnecessary memory
  # usage because `object` would continue to live in the environment of the
  # returned functions, so a saved reference model or one sent to parallel
  # workers would contain the fit twice):
  rm(object)
  dis_dpar <- latent_dis_dpar(family_name, family$link)
  # the dpars that are not predicted (at most an intercept, see
  # get_refmodel.brmsfit()) have draws that are aggregated in the same way as
  # the projected draws; rep_len() is required for fixed dpars of older
  # models, which are single values
  prep$dpars$mu <- NULL
  aux_dpars <- setdiff(names(prep$dpars), c(dis_dpar, dpars_pred))
  aux_draws <- lapply(aux_dpars, function(dp) {
    # a dpar with only an intercept has the same value for all observations,
    # so the draws of the first observation are enough
    draws <- get_dpar(prep, dp, i = 1)
    as.matrix(rep_len(draws, prep$ndraws))
  })
  names(aux_draws) <- aux_dpars
  # the predicted dpars get their (projected) predictions in latent_prep()
  prep$dpars[dpars_pred] <- NULL
  # truncation bounds are the same for all observations (see above)
  lb <- prep$data[["lb"]][1]
  ub <- prep$data[["ub"]][1]
  if (!latent_uses_trials(family_name)) {
    # the functions of other families do not use the number of trials
    trials <- NULL
    trials_var <- NULL
  }
  # the numbers of trials of the observations of a call: from 'data_oscale'
  # (the variable of 'trials_var') or the number of trials of the fit
  trials_lbl <- NULL
  if (!is.null(trials_var)) {
    trials_lbl <- oscale_var_label(trials_var[[2]])
  }
  trials_of <- function(data_oscale) {
    if (is.null(trials_var)) {
      return(trials)
    }
    if (is.null(data_oscale)) {
      # direct calls without 'data_oscale' work if all observations of the
      # fit have the same number of trials
      if (length(trials) == 1L) {
        return(trials)
      }
      stop2("The response-scale functions of brms need the numbers of ",
            "trials of the observations in argument 'data_oscale' (see ",
            "?projpred::extend_family).")
    }
    out <- data_oscale[[trials_lbl]]
    if (is.null(out)) {
      stop2("Argument 'data_oscale' has no column '{trials_lbl}'.")
    }
    out
  }
  prep$data <- list()
  prep$old_order <- NULL
  log_lik_fun <- paste0("log_lik_", prep$family$fun)
  log_lik_fun <- get(log_lik_fun, asNamespace("brms"))
  pp_fun <- paste0("posterior_predict_", prep$family$fun)
  pp_fun <- get(pp_fun, asNamespace("brms"))

  # prepare a brmsprep object for (projected) predictions 'ilpreds' (with
  # 'dpars_pred', the named list of the latent predictors of all predicted
  # dpars, which get their inverse links here)
  latent_prep <- function(ilpreds, dis, cl_ref, wdraws_ref, idxs = NULL,
                          data_oscale = NULL) {
    out <- prep
    if (length(dpars_pred)) {
      for (dp in dpars_pred) {
        link_dp <- family[[paste0("link_", dp)]]
        out$dpars[[dp]] <- inv_link(ilpreds[[dp]], link_dp)
      }
      ilpreds <- inv_link(ilpreds$mu, family$link)
    }
    out$ndraws <- nrow(ilpreds)
    out$nobs <- ncol(ilpreds)
    out$dpars$mu <- ilpreds
    trials_obs <- trials_of(data_oscale)
    # cl_agg() is slow and not needed if each draw is its own cluster
    is_cl <- !identical(as.integer(cl_ref), seq_len(prep$ndraws))
    for (dp in names(aux_draws)) {
      draws <- aux_draws[[dp]]
      if (is_cl) {
        draws <- projpred::cl_agg(draws, cl = cl_ref, wdraws = wdraws_ref)
      }
      if (!is.null(idxs)) {
        draws <- draws[idxs, , drop = FALSE]
      }
      out$dpars[[dp]] <- as.vector(draws)
    }
    if (!is.null(dis_dpar)) {
      out$dpars[[dis_dpar]] <- dis
    }
    if (!is.null(lb)) {
      out$data$lb <- rep(lb, out$nobs)
    }
    if (!is.null(ub)) {
      out$data$ub <- rep(ub, out$nobs)
    }
    if (!is.null(trials_obs)) {
      out$data$trials <- rep_len(trials_obs, out$nobs)
    }
    out
  }

  latent_ilink <- function(lpreds, cl_ref,
                           wdraws_ref = rep(1, length(cl_ref))) {
    if (length(dpars_pred)) {
      # the expected values, which depend on all predicted dpars
      prep_il <- latent_prep(lpreds, dis = NULL, cl_ref = cl_ref,
                             wdraws_ref = wdraws_ref)
      return(posterior_epred_fun(prep_il))
    }
    inv_link(lpreds, family$link)
  }
  # projpred passes 'data_oscale' to the response-scale functions only if the
  # family has 'latent_oscale_vars'
  latent_ll_oscale <- function(ilpreds, dis, y_oscale, wobs = NULL, cens,
                               cl_ref, wdraws_ref = rep(1, length(cl_ref)),
                               data_oscale = NULL) {
    prep_ll <- latent_prep(
      ilpreds, dis, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      data_oscale = data_oscale
    )
    # (with 'dpars_pred', 'ilpreds' is a list, so the default uses 'prep_ll')
    wobs <- wobs %||% rep(1, prep_ll$nobs)
    prep_ll$data$Y <- y_oscale
    if (!is.null(cens)) {
      prep_ll$data$cens <- prepare_cens(cens)
    }
    if (is.null(cens) && is.null(lb) && is.null(ub) &&
        length(latent_shared_dpar(family_name))) {
      # one call for all observations, which gives the values of
      # log_lik_fun() without censoring and truncation (see latent_ll_count()),
      # and 'lb' and 'ub' are NULL here because latent_oscale_unsupported()
      # rejects truncation for these families
      out <- latent_ll_count(family_name, prep_ll)
    } else {
      out <- lapply(seq_len(prep_ll$nobs), log_lik_fun, prep = prep_ll)
      out <- do_call(cbind, out)
    }
    out * rep(wobs, each = nrow(out))
  }
  cens_expr <- get_ad_expr(bterms, "cens", "cens")
  if (!is.null(cens_expr)) {
    # projpred evaluates this formula in the data and passes the result to
    # argument 'cens' of latent_ll_oscale()
    cens_var <- str2formula(
      cens_expr, env = environment(bterms$adforms$cens)
    )
    attr(latent_ll_oscale, "cens_var") <- cens_var
  }
  if (is.formula(bterms$adforms$trunc)) {
    # mark that the log likelihood uses these truncation bounds
    attr(latent_ll_oscale, "trunc_bounds") <- list(lb = lb, ub = ub)
  }
  # predictions do not take censoring into account
  latent_ppd_oscale <- function(ilpreds_resamp, dis_resamp, wobs = NULL,
                                cl_ref, wdraws_ref = rep(1, length(cl_ref)),
                                idxs_prjdraws, data_oscale = NULL) {
    prep_pp <- latent_prep(
      ilpreds_resamp, dis_resamp, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      idxs = idxs_prjdraws, data_oscale = data_oscale
    )
    out <- lapply(seq_len(prep_pp$nobs), pp_fun, prep = prep_pp)
    out <- do_call(cbind, out)
    if (use_int(prep_pp$family)) {
      # as in posterior_predict(): round the invalid draws of truncated
      # discrete families (at the bounds -/+ 1e-10) to the bounds; its warning
      # names argument 'ntrys', which projpred does not pass
      out <- check_discrete_trunc_bounds(
        out, lb = prep_pp$data$lb, ub = prep_pp$data$ub
      )
    }
    out
  }
  posterior_epred_fun <- paste0("posterior_epred_", prep$family$family)
  posterior_epred_fun <- get(posterior_epred_fun, asNamespace("brms"))
  # the same as posterior_epred.brmsprep() for these families
  latent_epred <- function(ilpreds, dis, cl_ref,
                           wdraws_ref = rep(1, length(cl_ref)),
                           data_oscale = NULL) {
    prep_ep <- latent_prep(
      ilpreds, dis, cl_ref = cl_ref, wdraws_ref = wdraws_ref,
      data_oscale = data_oscale
    )
    if (is_trunc(prep_ep)) {
      return(posterior_epred_trunc(prep_ep))
    }
    posterior_epred_fun(prep_ep)
  }
  out <- nlist(latent_ilink, latent_ll_oscale, latent_ppd_oscale, latent_epred)
  # projpred passes the variable of 'trials_var' to the functions
  out$latent_oscale_vars <- trials_var
  if (length(dpars_pred)) {
    # the criterion of the search: for each cluster (or thinned draw) and
    # observation, the weighted mean of the KL divergence from the reference
    # draws of the cluster to the submodel, with the shape of each draw
    link_dpar <- family[[paste0("link_", dpars_pred)]]
    shape_draws <- aux_draws$shape
    out$latent_kl_oscale <- function(lpreds_ref, lpreds_sub, cl_ref,
                                     wdraws_ref = rep(1, length(cl_ref))) {
      used <- which(!is.na(cl_ref))
      cl <- cl_ref[used]
      ref <- latent_kl_parts(
        lpreds_ref$mu[used, , drop = FALSE],
        lpreds_ref[[dpars_pred]][used, , drop = FALSE],
        link = family$link, link_dpar = link_dpar
      )
      # the parts of the submodel for each cluster, then for each draw
      sub <- latent_kl_parts(lpreds_sub$mu, lpreds_sub[[dpars_pred]],
                             link = family$link, link_dpar = link_dpar)
      sub <- lapply(sub, function(x) x[cl, , drop = FALSE])
      kl <- latent_kl_count_parts(
        family_name, ref = ref, sub = sub,
        shape = if (!is.null(shape_draws)) shape_draws[used, 1]
      )
      w <- wdraws_ref[used]
      kl_cl <- rowsum(kl * w, cl, reorder = TRUE) /
        as.vector(rowsum(w, cl, reorder = TRUE))
      unname(kl_cl)
    }
  }
  out
}

# The Kullback-Leibler divergence from a zero-inflated or hurdle count
# distribution to another one with the same shape. The log ratio of the two
# count parts is linear in the response, so the sum over the response values
# needs only the probability of zero and the expected value of the count part.
# The function works on the log scale of the parameters, so that it gives
# finite values also for probabilities of 0 or 1 in double precision where the
# divergence is finite, and Inf where it is infinite. This holds for latent
# predictors of 'mu' between -700 and 700, and for the negative binomial
# families only if 'mu / shape' does not overflow (with a latent predictor of
# 700, the shape must be above about 6e-5). For the zero-inflated families,
# rounding gives values down to about -3e-17 if the latent predictor of 'mu' of
# the second distribution is below about -30.
# @param family_name One of the families of latent_shared_dpar().
# @param eta_ref,zeta_ref The latent predictors of 'mu' and of the
#   zero-inflation (or hurdle) probability of the first distribution
#   (matrices).
# @param eta_sub,zeta_sub The same for the second distribution (matrices of
#   the same dimensions).
# @param link,link_dpar The links of 'mu' and of the probability.
# @param shape The shape of each row for the negative binomial families, or
#   NULL.
# @return A matrix of the divergences.
latent_kl_count <- function(family_name, eta_ref, zeta_ref, eta_sub, zeta_sub,
                            link, link_dpar, shape = NULL) {
  latent_kl_count_parts(
    family_name,
    ref = latent_kl_parts(eta_ref, zeta_ref, link, link_dpar),
    sub = latent_kl_parts(eta_sub, zeta_sub, link, link_dpar),
    shape = shape
  )
}

# The parts of latent_kl_count() that depend only on one distribution.
# @param eta,zeta The latent predictors of 'mu' and of the probability
#   (matrices).
# @param link,link_dpar The links of 'mu' and of the probability.
# @return A list of matrices: the log of the expected value 'lmu' and the
#   expected value 'mu' of the count part, and the logs 'lp' and 'l1p' of the
#   probability and of its complement.
latent_kl_parts <- function(eta, zeta, link, link_dpar) {
  lmu <- if (link == "log") eta else log(inv_link(eta, link))
  if (link_dpar == "logit") {
    lp <- plogis(zeta, log.p = TRUE)
    l1p <- plogis(zeta, lower.tail = FALSE, log.p = TRUE)
  } else {
    p <- inv_link(zeta, link_dpar)
    lp <- log(p)
    l1p <- log1p(-p)
  }
  list(lmu = lmu, mu = exp(lmu), lp = lp, l1p = l1p)
}

# latent_kl_count() from the outputs of latent_kl_parts() for the two
# distributions (with the same dimensions).
latent_kl_count_parts <- function(family_name, ref, sub, shape = NULL) {
  # exp(lx) * (lx - ly) with the value 0 where exp(lx) is 0
  xlogr <- function(lx, ly) {
    out <- exp(lx) * (lx - ly)
    out[lx == -Inf] <- 0
    out
  }
  mu_ref <- ref$mu
  mu_sub <- sub$mu
  if (grepl("negbinomial$", family_name)) {
    # log of the probability of zero of the count part
    lp0_ref <- -shape * log1p(mu_ref / shape)
    lp0_sub <- -shape * log1p(mu_sub / shape)
    # log(mu / (mu + shape)), with a form for each side of 'shape' that has
    # no cancellation
    log_ratio <- function(x) {
      out <- x$lmu - log(shape) - log1p(x$mu / shape)
      large <- x$mu >= shape
      out[large] <- -log1p((shape / x$mu)[large])
      out
    }
    # the coefficient of the response in the log ratio of the count parts
    b <- log_ratio(ref) - log_ratio(sub)
  } else {
    lp0_ref <- -mu_ref
    lp0_sub <- -mu_sub
    b <- ref$lmu - sub$lmu
  }
  a <- lp0_ref - lp0_sub
  q0_ref <- -expm1(lp0_ref)
  if (grepl("^hurdle", family_name)) {
    # the expected value of a positive count (1 in the limit mu -> 0)
    mu_pos <- mu_ref / q0_ref
    mu_pos[!(q0_ref > 0)] <- 1
    count_kl <- a + b * mu_pos - log(q0_ref) + log(-expm1(lp0_sub))
    zero_kl <- xlogr(ref$lp, sub$lp) + xlogr(ref$l1p, sub$l1p)
  } else {
    # the log of the probability of zero
    lse <- function(x, y) pmax(x, y) + log1p(exp(-abs(x - y)))
    lpz_ref <- lse(ref$lp, ref$l1p + lp0_ref)
    lpz_sub <- lse(sub$lp, sub$l1p + lp0_sub)
    count_kl <- q0_ref * (ref$l1p - sub$l1p + a) + b * mu_ref
    zero_kl <- xlogr(lpz_ref, lpz_sub)
  }
  count_part <- exp(ref$l1p) * count_kl
  count_part[ref$l1p == -Inf] <- 0
  zero_kl + count_part
}

# The log likelihood of a family of latent_shared_dpar() for all draws and
# observations of a brmsprep object of latent_oscale_funs(), without
# censoring and truncation: the values of log_lik_<family>() for such models,
# from one call of the density function of the family instead of one call per
# observation.
# @param family_name One of the families of latent_shared_dpar().
# @param prep A brmsprep object with elements 'dpars', 'data$Y', 'ndraws' and
#   'nobs'.
# @return A matrix with one row per draw and one column per observation.
latent_ll_count <- function(family_name, prep) {
  ndraws <- prep$ndraws
  nobs <- prep$nobs
  # the values of each draw and observation, as a vector (a dpar without
  # predictors has one value per draw)
  as_vec <- function(x) {
    # a vector with one value per observation is not supported (it is not
    # different from a vector with one value per draw if 'ndraws' is 'nobs')
    stopifnot(length(x) %in% c(1L, ndraws, ndraws * nobs))
    as.vector(matrix(x, nrow = ndraws, ncol = nobs))
  }
  dpar_p <- latent_shared_dpar(family_name)
  args <- list(x = rep(prep$data$Y, each = ndraws))
  mean_name <- if (grepl("poisson$", family_name)) "lambda" else "mu"
  args[[mean_name]] <- as_vec(prep$dpars$mu)
  if (grepl("negbinomial$", family_name)) {
    args$shape <- as_vec(prep$dpars$shape)
  }
  args[[dpar_p]] <- as_vec(prep$dpars[[dpar_p]])
  args$log <- TRUE
  dens_fun <- get(paste0("d", family_name), asNamespace("brms"))
  matrix(do_call(dens_fun, args), nrow = ndraws, ncol = nobs)
}
