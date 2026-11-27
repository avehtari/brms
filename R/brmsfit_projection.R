#' Convert an object into a \code{brmsfit}
#'
#' Convert an object into a \code{brmsfit}. The method for a \pkg{projpred}
#' \code{projection} object, made with a \code{brmsfit} reference model,
#' converts the projected draws into a \code{brmsfit} of the submodel. The
#' result has class \code{brmsfit_projection}, so that the post-processing
#' methods of \pkg{brms} (\code{summary}, \code{predict},
#' \code{conditional_effects}, \code{pp_check}, \dots) work with the projected
#' draws.
#'
#' @aliases as_brmsfit.projection as_brmsfit.vsel
#'
#' @param x For \code{as_brmsfit}, a \code{projection} object (output of
#'   \code{\link[projpred:project]{projpred::project}}) or a \code{vsel} object
#'   (output of \code{\link[projpred:varsel]{projpred::varsel}} or
#'   \code{\link[projpred:cv_varsel]{projpred::cv_varsel}}), with a
#'   \code{brmsfit} as the reference model fit. For a \code{projection}, use
#'   \code{ndraws} (not \code{nclusters}) in \code{project}. For
#'   \code{is.brmsfit_projection}, an \R object.
#' @param loo Logical. If \code{TRUE} (the default), store a LOO object of
#'   the submodel in the result (as \code{\link{add_criterion}} does).
#' @param nterms Number of predictor terms of the submodel (the first
#'   \code{nterms} terms of the predictor ranking of \code{x}). If \code{NULL}
#'   (the default), \code{\link[projpred:suggest_size]{projpred::suggest_size}}
#'   gives it.
#' @param ndraws Number of projected draws. If \code{NULL} (the default), all
#'   draws of the reference model are projected. Otherwise, the draws are a
#'   thinned subset of the reference model draws. The computation time and
#'   the memory use grow with the number of draws: each draw is one submodel
#'   fit. For multilevel or additive submodels and many observations, a
#'   smaller value (for example 400) is faster.
#' @param latent For the \code{vsel} method, \code{NULL} or a logical value.
#'   If \code{NULL} (the default), the projection onto the submodel uses the
#'   projection approach of the search in \code{x}. If \code{TRUE}, it uses
#'   the latent projection; if \code{FALSE}, the traditional (or, for
#'   \code{categorical} and \code{cumulative}, the augmented-data)
#'   projection. See section Details.
#' @param ... For the \code{vsel} method, further arguments passed to
#'   \code{\link[projpred:project]{projpred::project}}. If they include
#'   \code{predictor_terms}, these terms replace \code{nterms}, and the
#'   stored LOO is the LOO without validated search unless the terms are the
#'   first terms of the predictor ranking (and \code{latent} is the approach
#'   of the search). \code{nclusters} and
#'   \code{refit_prj = FALSE} are not supported. Otherwise unused.
#'
#' @details Each projected draw comes from one draw of the reference model, so
#'   it keeps the chain of that draw. Rhat and ESS of the result describe the
#'   MCMC error of the projected draws. If the chains get different numbers of
#'   projected draws, the last draws of the longer chains are dropped.
#'
#'   If the submodel has all terms of the reference model and \pkg{projpred}
#'   gives the results of the reference model for it (element
#'   \code{full_ref} of the \code{vsel} object, or a \code{projection} that
#'   holds reference model draws), \code{as_brmsfit} returns the reference
#'   model fit with all its draws, with a message. \code{ndraws} has no
#'   effect then. With \code{loo = TRUE}, it adds the \code{"loo"} criterion
#'   (the PSIS-LOO of the reference model) if the fit has none. It does not
#'   add a \code{"kfold"} or \code{"loo_subsample"} criterion for a K-fold
#'   or subsampled \code{vsel} object; use \code{\link{add_criterion}} for
#'   these. This applies only to the projection approach of the search and
#'   to \code{nterms}: with another \code{latent}, or with
#'   \code{predictor_terms} that hold all terms, the method projects, and the
#'   stored LOO is the LOO without validated search.
#'
#'   The method for a \code{vsel} object calls
#'   \code{\link[projpred:project]{projpred::project}} with \code{nterms} and
#'   \code{ndraws}. If \code{x} comes from
#'   \code{\link[projpred:cv_varsel]{projpred::cv_varsel}} with
#'   \code{validate_search = TRUE}, the result stores the pointwise
#'   cross-validated elpd of the submodel size from \pkg{projpred}:
#'   \itemize{
#'   \item LOO-CV with all observations: the \code{"loo"} criterion.
#'   \item LOO-CV with \code{nloo} smaller than the number of observations:
#'   the \code{"loo_subsample"} criterion, a subsampled LOO object of
#'   \pkg{loo} (difference estimator with the fast LOO of \pkg{projpred} as
#'   the approximation). The \code{"loo"} criterion is then the LOO without
#'   validated search. \code{\link{loo_compare}} of \pkg{brms} has no
#'   \code{"loo_subsample"} criterion, so compare the stored objects with
#'   \code{\link[loo:loo_compare]{loo::loo_compare}}, for example
#'   \code{loo::loo_compare(fit$criteria$loo,
#'   fit_prj$criteria$loo_subsample)}. For the same subsample in the
#'   reference model, use \code{add_criterion(fit, "loo_subsample",
#'   observations = fit_prj$criteria$loo_subsample)}.
#'   \item K-fold CV: the \code{"kfold"} criterion. The \code{"loo"}
#'   criterion is then the LOO without validated search.
#'   }
#'   This elpd includes the selection of the predictor terms (the search runs
#'   again in each fold), but not the choice of \code{nterms}. The values come
#'   from the evaluation draws of \code{cv_varsel}. \code{p_loo}
#'   (\code{p_kfold}) is the lpd of the projected draws minus the elpd, so it
#'   mixes two sets of draws and includes the optimism of the selection. For
#'   LOO-CV, the Pareto k diagnostics are those of the PSIS-LOO weights of the
#'   reference model (from all its draws), which \code{cv_varsel} uses. The
#'   LOO object has no MCSE. The subsampled LOO object uses the MCSE of the
#'   LOO without validated search as an approximation; as in
#'   \code{\link[loo:loo_subsample]{loo::loo_subsample}}, its MCSE sums over
#'   the subsampled observations only. \code{update()} of the subsampled LOO
#'   object with more observations is not possible.
#'
#'   For a K-fold comparison with the reference model on the same folds, give
#'   the folds and fits of a \code{\link{kfold}} result of the reference
#'   model to \code{cv_varsel} (no further refits; do not use \code{Ksub}):
#'   \preformatted{
#' folds <- loo::kfold_split_random(K = 5, N = nobs(fit))
#' fit <- add_criterion(fit, "kfold", folds = folds, save_fits = TRUE)
#' cvfits <- structure(fit$criteria$kfold$fits[, "fit"],
#'                     folds = attr(fit$criteria$kfold, "folds"))
#' vs <- projpred::cv_varsel(fit, cv_method = "kfold", cvfits = cvfits)
#' fit_prj <- as_brmsfit(vs, nterms = 2)
#' loo_compare(fit, fit_prj, criterion = "kfold")
#'   }
#'   \code{as_brmsfit} gives a message if the folds or fold labels of
#'   \code{cv_varsel} differ from those of a stored \code{"kfold"} criterion
#'   of the reference model fit given to \code{cv_varsel}, or if
#'   \code{cv_varsel} made its own folds. \code{cv_varsel} must
#'   run with the option
#'   \code{projpred.mlvl_pred_new = FALSE} (the default); if the option is
#'   \code{TRUE} now and the submodel has group-level terms, the result
#'   stores the LOO without validated search. In all other cases, the stored
#'   LOO is the LOO without validated search (see below). For a
#'   \code{projection} object, the stored LOO is always the LOO without
#'   validated search; use the \code{vsel} method for the validated elpd.
#'
#'   The LOO without validated search uses the importance ratios of the
#'   reference model (\eqn{1 / p(y_i | \theta^{ref})}) and the log likelihood
#'   of the projected draws. These are the weights of the \pkg{projpred} LOO
#'   without validated search: the Pareto smoothing uses \code{r_eff = 1}, as
#'   \pkg{projpred} does. The effective sample sizes and the MCSE use the
#'   relative efficiency of the chains. This LOO does not include the
#'   selection of the submodel. If the \code{"loo"} criterion is the
#'   validated elpd, \code{as_brmsfit} does not give the Pareto k warnings of
#'   this LOO. Its Pareto k values (used by \code{loo_predict} and the
#'   LOO-PIT) are in \code{fit$criteria$loo$psis_object$diagnostics}.
#'
#'   For a \code{brmsfit_projection}, \code{loo} returns the stored LOO
#'   object. \code{loo_predict}, \code{loo_epred}, \code{loo_linpred} and the
#'   LOO-PIT use the importance ratios of the LOO without validated search,
#'   also when the stored LOO is the validated one; these do not include the
#'   selection of the submodel. \code{model_weights} with
#'   \code{weights = "loo"} uses the stored LOO. \code{update}, \code{waic},
#'   \code{kfold}, \code{psis}, \code{reloo}, \code{loo_moment_match},
#'   \code{loo_subsample}, \code{loo_R2}, \code{loo_model_weights},
#'   \code{bridge_sampler}, \code{post_prob}, \code{bayes_factor} and the
#'   other \code{model_weights} methods stop with an error, also when the
#'   \code{brmsfit_projection} is a further model in the call. The validated
#'   elpd object does not work in \code{\link[loo:loo_compare]{loo_compare}}
#'   together with a subsampled LOO (\code{"loo_subsample"} criterion) and
#'   not in \code{\link[loo:loo_model_weights]{loo::loo_model_weights}}.
#'
#'   Supported families: \code{gaussian}, \code{bernoulli}, \code{binomial},
#'   \code{poisson}, \code{categorical} and \code{cumulative} with the
#'   traditional or augmented-data projection; \code{gaussian},
#'   \code{bernoulli}, \code{binomial}, \code{poisson}, \code{cumulative},
#'   \code{negbinomial}, \code{weibull} and \code{lognormal} with the latent
#'   projection. Addition terms: \code{trials} and \code{weights}, and
#'   \code{cens} and \code{trunc} with the latent projection (the
#'   traditional projection of \pkg{projpred} ignores the censoring and the
#'   truncation). With \code{cens} and \code{trunc}, \code{log_lik} and the
#'   LOO without validated search use the censoring and the truncation, and
#'   \code{posterior_epred} and \code{posterior_predict} use the truncation,
#'   as for other \code{brmsfit} objects. With \code{cens}, the validated
#'   elpd of a \code{vsel} object is stored only if the response-scale log
#'   likelihood of the latent projection uses the censoring (it has the
#'   attribute \code{cens_var}, see
#'   \code{\link[projpred:extend_family]{projpred::extend_family}}) and
#'   there is no interval censoring. With \code{trunc}, it is stored only if
#'   the response-scale log likelihood uses the truncation: it has the
#'   attribute \code{trunc_bounds}, which \pkg{brms} (not \pkg{projpred})
#'   defines. Only the presence of the attribute counts. Versions of
#'   \pkg{brms} that define the response-scale functions define them, with
#'   this attribute, only if the bounds are the same for all observations.
#'   With a custom \code{cvrefbuilder}, the reference models of the folds
#'   must use the same response-scale functions.
#'   Not supported: multivariate models, other families, other addition
#'   terms, \code{cumulative}
#'   thresholds other than \code{"flexible"}, clustered projected
#'   draws, and \code{te}, \code{ti}, Gaussian-process, \code{mo}, \code{me},
#'   \code{mi} and \code{cs} terms. The submodel uses the default priors and
#'   formula settings of \pkg{brms}.
#'
#'   The latent projection projects the linear predictor of the reference
#'   model onto a Gaussian submodel on the latent scale. It does not minimize
#'   the Kullback-Leibler divergence of the predictive distributions on the
#'   response scale. The \pkg{brms} submodel has the family of the reference
#'   model and the projected regression coefficients and group-level
#'   parameters. The other parameters come from the projected dispersion
#'   \code{dis} or from the reference draws, as in the response-scale
#'   functions of the latent projection:
#'   \itemize{
#'   \item \code{cumulative}: each threshold is the threshold of the
#'   reference draw minus the projected intercept.
#'   \item \code{negbinomial} and \code{weibull}: \code{shape} is the
#'   \code{shape} of the reference draw.
#'   \item \code{gaussian} and \code{lognormal} (identity link only):
#'   \code{sigma} is the projected \code{dis}. For this, give the
#'   \code{sigma} draws of the reference model as argument \code{dis} of
#'   \code{\link[projpred:get_refmodel]{projpred::get_refmodel}}. The
#'   \code{vsel} method with \code{latent = TRUE} after a search with the
#'   traditional projection does this.
#'   }
#'   For a latent \code{vsel} object, the validated elpd is the elpd on the
#'   response scale. If \pkg{projpred} has no response-scale log likelihood
#'   for the family (see the argument \code{latent_ll_oscale} of
#'   \code{\link[projpred:extend_family]{projpred::extend_family}}), the
#'   stored LOO is the LOO without validated search. \code{latent = FALSE}
#'   is possible only for the families with a traditional or augmented-data
#'   projection.
#'
#'   If \code{latent} of the \code{vsel} method differs from the projection
#'   approach of the search, the method calls
#'   \code{\link[projpred:get_refmodel]{projpred::get_refmodel}} with
#'   \code{latent} and the default values of the other arguments. Then it
#'   projects onto the first \code{nterms} terms of the predictor ranking
#'   (or onto \code{predictor_terms}). The stored LOO is then the LOO without
#'   validated search, because the validated elpd of \code{x} is the elpd of
#'   the other projection approach. For other arguments of
#'   \code{get_refmodel}, call \code{get_refmodel} and
#'   \code{\link[projpred:project]{projpred::project}} and use the
#'   \code{projection} method.
#'
#'   Smooth terms (\code{s} and \code{t2}) need a \pkg{projpred} version
#'   that gives the projected draws of smooth terms in the basis of
#'   \pkg{brms}. The submodel uses the stored bases of the reference model
#'   fit. The SDs of the smooth terms (\code{sds_*}) are point estimates
#'   from the smoothing parameters of each projected draw (see
#'   \code{\link[projpred:as.matrix.projection]{as.matrix}} of
#'   \pkg{projpred}); they can be \code{NA}, for example if the submodel
#'   reproduces the reference model exactly. Then \code{summary} shows
#'   \code{NA} for these SDs; the predictions do not use them. A smooth term
#'   that overlaps another one (for example \code{t2(x, z)} next to
#'   \code{s(x)}) is not supported. User-specified \code{knots} are not
#'   supported, because \pkg{projpred} fits the submodels with the default
#'   knots.
#'
#' @return An object of class \code{c("brmsfit_projection", "brmsfit")}, or,
#'   for the submodel with all terms of the reference model (see Details),
#'   the reference model fit.
#'   \code{summary} and \code{print} of it name the projection approach of
#'   the submodel (latent, traditional or augmented-data).
#'
#' @examples
#' \dontrun{
#' fit <- brm(count ~ zAge + zBase * Trt + (1 | patient),
#'            data = epilepsy, family = poisson())
#' vs <- projpred::varsel(fit)
#' prj <- projpred::project(vs, nterms = 2, ndraws = 400)
#' fit_prj <- as_brmsfit(prj)
#' summary(fit_prj)
#' loo(fit_prj)
#' }
#'
#' @export
as_brmsfit <- function(x, ...) {
  UseMethod("as_brmsfit")
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.projection <- function(x, loo = TRUE, ...) {
  require_package("projpred", version = "3.0.0")
  projection_to_brmsfit(x, loo = as_one_logical(loo))
}

#' @rdname as_brmsfit
#' @export
as_brmsfit.vsel <- function(x, nterms = NULL, ndraws = NULL, loo = TRUE,
                            latent = NULL, ...) {
  require_package("projpred", version = "3.0.0")
  loo <- as_one_logical(loo)
  dots <- list(...)
  if (!is.null(dots[["nclusters"]])) {
    stop2("Argument 'nclusters' is not supported; use 'ndraws'.")
  }
  if (isFALSE(dots[["refit_prj"]])) {
    stop2("'refit_prj = FALSE' is not supported (it reuses the clustered ",
          "draws of the search).")
  }
  latent_search <- isTRUE(x$refmodel$family$for_latent)
  latent <- if (is.null(latent)) latent_search else as_one_logical(latent)
  if (latent == latent_search) {
    if (is.brmsfit(x$refmodel$fit)) {
      check_projection_ad(formula(x$refmodel$fit), latent)
    }
    if (isTRUE(x$full_ref) && is.null(dots[["predictor_terms"]])) {
      # projpred gives the results of the reference model for the submodel
      # with all terms of the reference model (projpred::project() would
      # return thinned reference model draws for it)
      if (!is.brmsfit(x$refmodel$fit)) {
        stop2("The reference model fit must be a 'brmsfit'.")
      }
      if (is.null(nterms)) {
        nterms <- projpred::suggest_size(x, warnings = FALSE)
        if (length(nterms) != 1L || is.na(nterms)) {
          stop2("projpred::suggest_size() gave no submodel size; ",
                "give 'nterms'.")
        }
      }
      if (length(nterms) == 1L &&
          isTRUE(nterms == length(x$predictor_ranking))) {
        return(full_ref_fit(x$refmodel$fit, add_loo = loo))
      }
    }
    # all draws of the reference model by default
    ndraws <- ndraws %||% length(x$refmodel$wdraws_ref)
    prj <- projpred::project(x, nterms = nterms, ndraws = ndraws, ...)
    if (!inherits(prj, "projection")) {
      stop2("Use a single value of 'nterms'.")
    }
    return(projection_to_brmsfit(prj, loo = loo, vsel = x))
  }
  prj <- project_other_approach(x, latent, nterms = nterms, ndraws = ndraws,
                                ...)
  out <- projection_to_brmsfit(prj, loo = loo)
  if (loo) {
    family_name <- family(x$refmodel$fit)$family
    message_nonvalidated(paste0(
      "the search used the ", projection_approach(!latent, family_name),
      " projection, but the submodel uses the ",
      projection_approach(latent, family_name), " projection"
    ))
  }
  out
}

# stop if the reference model has cens() or trunc() and the projection is
# not latent
check_projection_ad <- function(bform, latent) {
  ad <- c("cens", "trunc")
  ad <- ad[ulapply(brmsterms(bform)$adforms[ad], is.formula)]
  if (!latent && length(ad)) {
    what <- c(cens = "censoring", trunc = "truncation")[ad]
    stop2("Addition argument", str_if(length(ad) > 1L, "s"), " ",
          collapse_comma(ad), str_if(length(ad) > 1L, " are", " is"),
          " supported only with the latent projection (the traditional ",
          "projection of projpred ignores ",
          paste("the", what, collapse = " and "), ").")
  }
  invisible(NULL)
}

# stop if as_brmsfit() does not support the family of the reference model
# with the projection approach
# @param family the family of the reference model fit
# @param latent is the projection the latent projection?
# @param hint_latent name 'latent = TRUE' in the error if as_brmsfit()
#   supports the family only with the latent projection?
check_projection_family <- function(family, latent, hint_latent = FALSE) {
  if (latent) {
    families <- projection_families_latent()
  } else {
    families <- projection_families()
  }
  if (!family$family %in% families) {
    if (hint_latent && !latent &&
        family$family %in% projection_families_latent()) {
      stop2("For family '", family$family, "', as_brmsfit() supports only ",
            "the latent projection; use 'latent = TRUE'.")
    }
    stop2("Family '", family$family, "' is not supported",
          str_if(latent, " with the latent projection"), ".")
  }
  if (latent && family$family %in% c("gaussian", "lognormal") &&
      family$link != "identity") {
    stop2("The latent projection of family '", family$family, "' is ",
          "supported only with the identity link.")
  }
  invisible(NULL)
}

# the reference model fit 'fit' as the result of as_brmsfit() for the
# submodel with all terms of the reference model, for which projpred gives the
# results of the reference model
# @param add_loo add the "loo" criterion if the fit has none?
full_ref_fit <- function(fit, add_loo = TRUE) {
  message("The submodel has all terms of the reference model, so ",
          "as_brmsfit() returns the reference model fit (all its draws)",
          str_if(add_loo, "; its 'loo' criterion is the PSIS-LOO of this fit"),
          ".")
  if (add_loo && is.null(fit$criteria$loo)) {
    # not add_criterion(), which saves a fit that has a 'file'
    fit$criteria$loo <- loo.brmsfit(fit)
  }
  fit
}

# NULL if the validated elpd of 'vsel' can be used for a model with trunc(),
# otherwise the reason for the LOO without validated search: the
# response-scale log likelihood uses the truncation only if it has the
# attribute 'trunc_bounds' (the brms functions set it)
trunc_validated_reason <- function(vsel) {
  fit <- vsel$refmodel$fit
  if (!is.formula(brmsterms(formula(fit))$adforms$trunc)) {
    return(NULL)
  }
  ll_fun <- vsel$refmodel$family$latent_ll_oscale
  if (is.null(attr(ll_fun, "trunc_bounds"))) {
    return(paste0("the response-scale log likelihood does not show that it ",
                  "uses the truncation (no attribute 'trunc_bounds')"))
  }
  NULL
}

# NULL if the validated elpd of 'vsel' can be used for a model with cens(),
# otherwise the reason for the LOO without validated search: projpred's
# response-scale log likelihood uses the censoring only if it has the
# attribute 'cens_var', and the brms functions skip interval censoring
cens_validated_reason <- function(vsel) {
  fit <- vsel$refmodel$fit
  if (!is.formula(brmsterms(formula(fit))$adforms$cens)) {
    return(NULL)
  }
  ll_fun <- vsel$refmodel$family$latent_ll_oscale
  if (is.null(attr(ll_fun, "cens_var"))) {
    return(paste0("the response-scale log likelihood of projpred ignores ",
                  "the censoring"))
  }
  if (any(standata(fit)$cens == 2)) {
    return(paste0("the response-scale log likelihood of projpred does not ",
                  "support interval censoring"))
  }
  NULL
}

# name of the projection approach of projpred
projection_approach <- function(latent, family_name) {
  if (latent) {
    "latent"
  } else if (family_name %in% c("categorical", "cumulative")) {
    "augmented-data"
  } else {
    "traditional"
  }
}

# projection of the brms reference model of 'vsel' with the other approach
# (latent or not) than the search of 'vsel'
# @param latent use the latent projection?
# @param nterms number of terms (the first terms of the predictor ranking)
#   or NULL for projpred::suggest_size()
# @param ... arguments of projpred::project(), possibly 'predictor_terms'
project_other_approach <- function(vsel, latent, nterms, ndraws, ...) {
  fit <- vsel$refmodel$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  family <- family(fit)
  check_projection_family(family, latent, hint_latent = TRUE)
  check_projection_ad(formula(fit), latent)
  dots <- list(...)
  terms <- dots[["predictor_terms"]]
  dots[["predictor_terms"]] <- NULL
  if (is.null(terms)) {
    if (is.null(nterms)) {
      nterms <- projpred::suggest_size(vsel)
      if (length(nterms) != 1L || is.na(nterms)) {
        stop2("projpred::suggest_size() gave no submodel size; ",
              "give 'nterms'.")
      }
    }
    rk <- vsel$predictor_ranking
    if (length(nterms) != 1L || is.na(nterms) || nterms < 0 ||
        nterms > length(rk)) {
      stop2("Use a single value of 'nterms' between 0 and ", length(rk),
            " (the length of the predictor ranking).")
    }
    terms <- rk[seq_len(nterms)]
  }
  refm_args <- list(fit, latent = latent)
  if (latent && family$family %in% c("gaussian", "lognormal")) {
    # the latent submodel needs the projected dispersion as 'sigma'
    refm_args$dis <- as.vector(as.matrix(fit, variable = "sigma"))
  }
  refm <- do_call(projpred::get_refmodel, refm_args)
  # all draws of the reference model by default
  ndraws <- ndraws %||% ndraws(fit)
  args <- c(list(refm, predictor_terms = terms, ndraws = ndraws), dots)
  do_call(projpred::project, args)
}

# convert a projection into a brmsfit_projection
# @param prj a projpred projection object
# @param loo store a LOO object?
# @param vsel the vsel object of the projection or NULL
projection_to_brmsfit <- function(prj, loo = TRUE, vsel = NULL) {
  refm <- prj$refmodel
  fit <- refm$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  if (inherits(prj$outdmin, "projpred_ref_draws")) {
    # thinned reference model draws for the submodel with all terms of the
    # reference model (see projpred::project())
    return(full_ref_fit(fit, add_loo = loo))
  }
  bform <- formula(fit)
  if (is.mvbrmsformula(bform)) {
    stop2("Multivariate models are not supported.")
  }
  family <- family(fit)
  latent <- isTRUE(refm$family$for_latent)
  check_projection_family(family, latent)
  if (family$family == "cumulative" &&
      !identical(family$threshold, "flexible")) {
    stop2("Only flexible thresholds are supported (argument 'threshold' ",
          "of cumulative()).")
  }
  # clustering can give constant weights (one cluster, clusters of equal
  # size), so check also that each projected draw comes from one reference
  # draw
  cl_ref_used <- prj$cl_ref[!is.na(prj$cl_ref)]
  if (!isTRUE(prj$const_wdraws_prj) || isTRUE(prj$clust_used) ||
      anyDuplicated(cl_ref_used) > 0) {
    stop2("The projected draws come from clustering. ",
          "Use projpred::project() with 'ndraws' instead of 'nclusters'.")
  }
  ad_nms <- names(brmsterms(bform)$adforms)
  check_projection_ad(bform, latent)
  ad_bad <- setdiff(ad_nms, c("trials", "weights", "cens", "trunc"))
  if (length(ad_bad)) {
    stop2("Addition arguments other than 'trials', 'weights', 'cens' and ",
          "'trunc' are not supported: ", collapse_comma(ad_bad), ".")
  }
  pred_terms <- prj$predictor_terms
  special_regex <- "(^|[^[:alnum:]_.])(te|ti|gp|mo|me|mi|cs)\\("
  if (any(grepl(special_regex, pred_terms))) {
    stop2("te(), ti(), Gaussian-process, mo(), me(), mi() and cs() terms ",
          "are not supported.")
  }
  fml_sub <- projection_formula(bform$formula, pred_terms, family$family)
  fit_sub <- brm(
    fml_sub, data = fit$data, family = family, data2 = fit$data2,
    empty = TRUE, silent = 2, refresh = 0
  )
  # the name of the data of the reference model, not 'fit$data'
  attr(fit_sub$data, "data_name") <- get_data_name(fit$data)
  fit_sub <- projection_copy_sm_basis(fit_sub, fit)
  ch <- projection_chains(prj, fit)
  draws <- as.matrix(prj, nm_scheme = "brms")[ch$keep, , drop = FALSE]
  colnames(draws) <- rename_projection_b(colnames(draws))
  if (latent) {
    draws <- projection_latent_draws(draws, fit, family, ch$ref_ids)
  }
  # correlations of singular fits can exceed [-1, 1] by rounding errors
  is_cor <- grepl("^cor_", colnames(draws))
  draws[, is_cor] <- pmin(pmax(draws[, is_cor], -1), 1)
  expected <- projection_par_names(fit_sub)
  projection_check_sm_draws(colnames(draws), expected)
  missing_nms <- setdiff(expected, colnames(draws))
  unused_nms <- setdiff(colnames(draws), expected)
  if (length(missing_nms) || length(unused_nms)) {
    stop2("The projected draws do not match the parameters of the brms ",
          "submodel. Missing: ", collapse_comma(missing_nms),
          ". Not used: ", collapse_comma(unused_nms), ".")
  }
  fit_sub$fit <- stanfit_from_draws(
    draws[, expected, drop = FALSE], chain = ch$chain
  )
  fit_sub$algorithm <- "fixed_param"
  fit_sub$projpred <- list(
    approach = projection_approach(latent, family$family),
    predictor_terms = pred_terms,
    draw_ids_prj = ch$keep, draw_ids_ref = ch$ref_ids
  )
  class(fit_sub) <- c("brmsfit_projection", class(fit_sub))
  if (loo) {
    # keep the Pareto k warnings of the LOO without validated search; give
    # them only if the 'loo' criterion is this LOO
    warns <- list()
    loo_is <- withCallingHandlers(
      projection_loo(fit_sub, fit, ch$ref_ids, ch$chain),
      warning = function(w) {
        if (grepl("Pareto k", conditionMessage(w), fixed = TRUE)) {
          warns[[length(warns) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      }
    )
    fit_sub$criteria$loo <- loo_is
    val <- validated_info(vsel, pred_terms)
    loo_validated <- FALSE
    if (!is.null(val)) {
      loo_val <- projection_loo_validated(fit_sub, fit, vsel, val, loo_is)
      if (!is.null(loo_val)) {
        fit_sub$criteria[[val$criterion]] <- loo_val
        loo_validated <- val$criterion == "loo"
        if (val$criterion != "loo") {
          cmp <- if (val$criterion == "kfold") {
            "loo_compare(..., criterion = \"kfold\")"
          } else {
            "loo::loo_compare() on the stored objects"
          }
          message("The 'loo' criterion does not include the selection of ",
                  "the submodel. The validated elpd is the '",
                  val$criterion, "' criterion; compare it with ", cmp, ".")
        }
      }
    }
    if (!loo_validated) {
      for (w in warns) {
        warning(w)
      }
    }
  }
  fit_sub
}

# message that the stored LOO is the LOO without validated search
message_nonvalidated <- function(reason) {
  message("The stored LOO does not include the selection of the submodel (",
          reason, ").")
  invisible(NULL)
}

# submodel size and criterion name if 'vsel' has validated cross-validation
# results for the submodel, otherwise NULL (with a message that says why)
# @return a list with elements 'nterms' (size), 'criterion' ("loo",
#   "loo_subsample" or "kfold") and 'idx' (observations with validated
#   results)
validated_info <- function(vsel, pred_terms) {
  if (is.null(vsel)) {
    return(NULL)
  }
  nterms <- length(pred_terms)
  if (is.null(vsel$cv_method)) {
    return(message_nonvalidated("varsel() results"))
  }
  if (!isTRUE(vsel$validate_search)) {
    return(message_nonvalidated("no validated search results"))
  }
  reason <- cens_validated_reason(vsel)
  if (is.null(reason)) {
    reason <- trunc_validated_reason(vsel)
  }
  if (!is.null(reason)) {
    return(message_nonvalidated(reason))
  }
  if (!setequal(pred_terms, vsel$predictor_ranking[seq_len(nterms)])) {
    return(message_nonvalidated(
      "the predictor terms are not the first terms of the predictor ranking"
    ))
  }
  if (any(grepl("|", pred_terms, fixed = TRUE)) &&
      isTRUE(getOption("projpred.mlvl_pred_new", FALSE))) {
    return(message_nonvalidated(
      "option projpred.mlvl_pred_new = TRUE with group-level terms"
    ))
  }
  if (nterms + 1 > length(vsel$summaries$sub)) {
    return(message_nonvalidated(
      "no cross-validation results for this submodel size"
    ))
  }
  if (isTRUE(vsel$full_ref) && nterms == length(vsel$predictor_ranking)) {
    # projpred gives the results of the reference model for this size, not
    # those of the projection
    return(message_nonvalidated(paste(
      "the cross-validation results of the submodel with all terms are",
      "those of the reference model"
    )))
  }
  n <- vsel$nobs_train
  if (identical(vsel$cv_method, "kfold")) {
    criterion <- "kfold"
    idx <- seq_len(n)
  } else if (!is.null(vsel$nloo) && vsel$nloo < n) {
    criterion <- "loo_subsample"
    idx <- sort(vsel$loo_inds)
    if (length(idx) != vsel$nloo || !all(idx %in% seq_len(n))) {
      return(message_nonvalidated("no valid indices of the subsampled LOO"))
    }
  } else {
    criterion <- "loo"
    idx <- seq_len(n)
  }
  list(nterms = nterms, criterion = criterion, idx = idx)
}

# Pareto k values of the PSIS-LOO weights of the reference model for the
# observations 'idx', from all its draws (as in projpred::cv_varsel()), or
# NULL (with a message) if they cannot be computed
reference_pareto_k <- function(fit_ref, idx) {
  n <- nobs(fit_ref)
  out <- tryCatch({
    if (length(idx) < n) {
      ll <- log_lik(fit_ref, newdata = fit_ref$data[idx, , drop = FALSE])
    } else {
      ll <- log_lik(fit_ref)
    }
    psis_ref <- SW(loo::psis(-ll, r_eff = 1))
    pareto_k <- loo::pareto_k_values(psis_ref)
    attr(pareto_k, "ndraws") <- dim(psis_ref)[1]
    pareto_k
  }, error = function(e) {
    message("No Pareto k values of the reference model: ",
            conditionMessage(e))
    NULL
  })
  out
}

# LOO, subsampled LOO or K-fold object with the validated pointwise elpd of
# a submodel from a projpred vsel object, or NULL (with a message)
# @param val output of validated_info()
# @param loo_is the LOO object without validated search; its importance
#   sampling object is kept for loo_predict() and the LOO-PIT
projection_loo_validated <- function(fit_sub, fit_ref, vsel, val, loo_is) {
  nterms <- val$nterms
  idx <- val$idx
  n <- nobs(fit_sub)
  # for the latent projection, the elpd on the response scale
  latent <- isTRUE(vsel$refmodel$family$for_latent)
  sub_lppd <- function(summ) {
    if (latent) summ$oscale$lppd else summ$lppd
  }
  elpd_all <- sub_lppd(vsel$summaries$sub[[nterms + 1]])
  if (latent && !is.null(elpd_all) && all(is.na(elpd_all))) {
    return(message_nonvalidated(paste0(
      "projpred has no response-scale log likelihood of the latent ",
      "projection for family '", family(fit_sub)$family, "'"
    )))
  }
  if (length(elpd_all) != n || anyNA(elpd_all[idx])) {
    return(message_nonvalidated(paste0(
      "the projpred results do not have the validated elpd values of the ",
      length(idx), " observations"
    )))
  }
  elpd <- elpd_all[idx]
  ll <- log_lik(fit_sub)
  lpd <- apply(ll, 2, log_mean_exp)[idx]
  if (val$criterion == "kfold") {
    return(projection_kfold_validated(elpd, lpd, vsel, fit_ref, loo_is, nterms,
                                      ndraws_prj = nrow(ll)))
  }
  if (val$criterion == "loo_subsample") {
    approx <- sub_lppd(vsel$summaries_fast$sub[[nterms + 1]])
    if (length(approx) != n || anyNA(approx)) {
      return(message_nonvalidated(
        "no fast LOO results for all observations of the subsampled LOO"
      ))
    }
    mcse <- loo_is$pointwise[idx, "mcse_elpd_loo"]
    if (anyNA(mcse)) {
      return(message_nonvalidated(
        "no MCSE values for all observations of the subsampled LOO"
      ))
    }
    pareto_k <- reference_pareto_k(fit_ref, idx)
    if (is.null(pareto_k)) {
      return(message_nonvalidated(
        "no Pareto k values for the subsampled LOO"
      ))
    }
    pointwise <- cbind(
      elpd_loo = elpd, mcse_elpd_loo = mcse, p_loo = lpd - elpd,
      looic = -2 * elpd, influence_pareto_k = pareto_k, idx = idx,
      m_i = 1, elpd_loo_approx = approx[idx]
    )
    est_nms <- list(c("elpd_loo", "p_loo", "looic"),
                    c("Estimate", "SE", "subsampling SE"))
    out <- list(
      estimates = matrix(0, 3, 3, dimnames = est_nms),
      pointwise = pointwise,
      # n_eff of the reference weights is not available
      diagnostics = list(pareto_k = as.vector(pareto_k))
    )
    out["psis_object"] <- list(NULL)
    out$loo_subsampling <- list(
      elpd_loo_approx = approx, loo_approximation = "psis",
      loo_approximation_draws = NULL, estimator = "diff_srs",
      data_dim = as.integer(c(n, NA)), ndraws = NA_integer_
    )
    class(out) <- c("psis_loo_ss", "psis_loo", "importance_sampling_loo",
                    "loo")
    attr(out, "dims") <- c(attr(pareto_k, "ndraws"), length(idx))
    attr(out, "yhash") <- attr(loo_is, "yhash")
    # TODO: replace the loo internals with an exported loo function
    out <- loo:::loo_subsample_estimation_diff_srs(out)
    return(loo:::assert_psis_loo_ss(out))
  }
  pareto_k <- reference_pareto_k(fit_ref, idx)
  pointwise <- cbind(
    elpd_loo = elpd, mcse_elpd_loo = NA_real_, p_loo = lpd - elpd,
    looic = -2 * elpd
  )
  out <- list(
    estimates = projection_estimates(pointwise),
    pointwise = pointwise,
    psis_object = loo_is$psis_object
  )
  if (!is.null(pareto_k)) {
    out$diagnostics <- list(pareto_k = as.vector(pareto_k))
  }
  class(out) <- c("projpred_loo", "loo")
  ndraws_k <- if (is.null(pareto_k)) nrow(ll) else attr(pareto_k, "ndraws")
  attr(out, "dims") <- c(ndraws_k, n)
  attr(out, "ndraws_prj") <- nrow(ll)
  attr(out, "cv_method") <- vsel$cv_method
  attr(out, "nterms") <- nterms
  attr(out, "yhash") <- attr(loo_is, "yhash")
  out
}

# estimates of a pointwise matrix (without the MCSE column)
projection_estimates <- function(pointwise) {
  cols <- grep("^mcse_", colnames(pointwise), invert = TRUE, value = TRUE)
  t(apply(pointwise[, cols, drop = FALSE], 2, function(v) {
    c(Estimate = sum(v), SE = sqrt(length(v) * stats::var(v)))
  }))
}

# K-fold object with the validated pointwise elpd; the folds come from
# 'vsel$cvfits' if the user gave them to projpred::cv_varsel()
projection_kfold_validated <- function(elpd, lpd, vsel, fit_ref, loo_is, nterms,
                                       ndraws_prj) {
  pointwise <- cbind(
    elpd_kfold = elpd, mcse_elpd_kfold = NA_real_, p_kfold = lpd - elpd,
    kfoldic = -2 * elpd
  )
  out <- list(estimates = projection_estimates(pointwise),
              pointwise = pointwise)
  class(out) <- c("projpred_loo", "kfold", "loo")
  folds <- attr(vsel$cvfits, "folds")
  folds_ref <- attr(fit_ref$criteria$kfold, "folds")
  if (is.null(folds)) {
    message("projpred::cv_varsel() made its own folds (no 'cvfits'), so ",
            "a kfold() result of the reference model uses other folds.")
  } else if (!is.null(folds_ref) &&
             !identical(as.integer(folds), as.integer(folds_ref))) {
    message("The folds or fold labels of projpred::cv_varsel() differ ",
            "from those of the stored 'kfold' criterion of the reference ",
            "model fit given to projpred::cv_varsel().")
  }
  attr(out, "K") <- vsel$K
  attr(out, "folds") <- folds
  attr(out, "dims") <- c(ndraws_prj, length(elpd))
  attr(out, "ndraws_prj") <- ndraws_prj
  attr(out, "cv_method") <- vsel$cv_method
  attr(out, "nterms") <- nterms
  attr(out, "yhash") <- attr(loo_is, "yhash")
  out
}

#' @export
print.projpred_loo <- function(x, digits = 1, ...) {
  is_kfold <- inherits(x, "kfold")
  cv <- if (is_kfold) paste0(attr(x, "K"), "-fold CV") else "LOO-CV"
  sfx <- if (is_kfold) "kfold" else "loo"
  cat(paste0(
    "\nCross-validated elpd from projpred (", cv, " with validated search, ",
    "submodel size ", attr(x, "nterms"), ").\n",
    nrow(x$pointwise), " observations; the lpd in p_", sfx, " uses the ",
    attr(x, "ndraws_prj"), " projected draws.\n",
    "The elpd includes the selection of the predictor terms.\n\n"
  ))
  print(round(x$estimates, digits))
  pareto_k <- x$diagnostics$pareto_k
  if (length(pareto_k)) {
    S <- attr(x, "dims")[1]
    k_threshold <- min(posterior::ps_khat_threshold(S), 0.7)
    cat(paste0(
      "\n", sum(pareto_k > k_threshold), " Pareto k values of the reference ",
      "PSIS-LOO weights (", S, " draws) are > ", round(k_threshold, 2), ".\n"
    ))
  }
  invisible(x)
}

#' @rdname as_brmsfit
#' @export
is.brmsfit_projection <- function(x) {
  inherits(x, "brmsfit_projection")
}

# families supported by as_brmsfit.projection() with the traditional or the
# augmented-data projection
projection_families <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "categorical",
    "cumulative")
}

# families supported by as_brmsfit.projection() with the latent projection
projection_families_latent <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "cumulative",
    "negbinomial", "weibull", "lognormal")
}

# draws of the brms submodel from the draws of a latent projection
# The latent Gaussian submodel has the linear predictor of brms. The other
# parameters come from the projected 'dis' or from the reference draws, as in
# the response-scale functions of the latent projection.
# @param draws projected draws (one row per kept projected draw)
# @param fit the reference model fit
# @param family the family of 'fit'
# @param ref_ids the reference draw of each row of 'draws'
projection_latent_draws <- function(draws, fit, family, ref_ids) {
  family_name <- family$family
  nms <- colnames(draws)
  sigma <- if ("sigma" %in% nms) draws[, "sigma"]
  # 'sigma' is the projected 'dis' (for the logit link, projpred uses 1.6)
  draws <- draws[, nms != "sigma", drop = FALSE]
  if (family_name %in% c("gaussian", "lognormal")) {
    # with the identity link, 'sigma' is the SD of the latent Gaussian
    if (is.null(sigma) || anyNA(sigma)) {
      stop2("The latent projection of family '", family_name, "' needs the ",
            "projected dispersion. Give the 'sigma' draws of the reference ",
            "model as argument 'dis' of projpred::get_refmodel().")
    }
    draws <- cbind(draws, sigma = sigma)
  } else if (family_name %in% c("negbinomial", "weibull")) {
    if (!"shape" %in% variables(fit)) {
      stop2("The reference model has no 'shape' draws (for example, a ",
            "fixed 'shape'); this is not supported.")
    }
    shape <- as.matrix(fit, variable = "shape")[ref_ids, 1]
    draws <- cbind(draws, shape = unname(shape))
  } else if (family_name == "cumulative") {
    # P(y <= k) = F(thres_k - eta) with eta = b_Intercept + X b of the
    # latent submodel
    if (!"b_Intercept" %in% nms) {
      stop2("The latent projection has no intercept.")
    }
    thres <- as.matrix(fit, variable = "^b_Intercept\\[", regex = TRUE)
    thres <- thres[ref_ids, , drop = FALSE] - draws[, "b_Intercept"]
    draws <- cbind(
      draws[, colnames(draws) != "b_Intercept", drop = FALSE], thres
    )
  }
  draws
}

# formula of the submodel of a projection
# @param fml_ref formula of the reference model
# @param pred_terms predictor terms of the projection
# @param family_name name of the family
projection_formula <- function(fml_ref, pred_terms, family_name) {
  lhs <- deparse0(fml_ref[[2]])
  # merge the group terms of one grouping factor as projpred does, for
  # example '(1 | g) + (x1 | g)' into '(x1 | g)'
  # TODO: replace the projpred internals with an exported projpred function
  rhs_flat <- projpred:::flatten_formula(
    projpred:::make_formula(c("1", pred_terms)),
    duplicates = FALSE
  )
  rhs <- deparse0(rhs_flat[[length(rhs_flat)]])
  if (family_name == "categorical") {
    # one ID per grouping factor, so that brms correlates the group-level
    # effects of all categories (as projpred does)
    rhs <- gsub(
      "\\(([^|()]+)\\|\\s*([[:alnum:]_.]+)\\s*\\)", "(\\1|p_\\2| \\2)", rhs
    )
  }
  rhs <- paste(c(rhs, offset_terms(fml_ref)), collapse = " + ")
  as.formula(paste(lhs, "~", rhs), env = environment(fml_ref))
}

# offset terms of a formula as character strings, e.g. "offset(log(t))"
offset_terms <- function(formula) {
  tt <- terms(formula)
  idx <- attr(tt, "offset")
  if (is.null(idx)) {
    return(character(0))
  }
  vars <- attr(tt, "variables")
  ulapply(idx, function(i) deparse0(vars[[i + 1]]))
}

# give the smooth terms of the submodel the stored bases of the reference
# model fit, so that 'Xs' and 'Zs' are those of the reference model also if
# the fit was made on another machine (mgcv smooths use a machine-specific
# SVD) or with other defaults (older brms versions)
projection_copy_sm_basis <- function(fit_sub, fit) {
  sm_sub <- fit_sub$basis$dpars$mu$sm
  if (!length(sm_sub)) {
    return(fit_sub)
  }
  sm_ref <- fit$basis$dpars$mu$sm
  idx <- match(rename(names(sm_sub)), rename(names(sm_ref)))
  if (anyNA(idx)) {
    stop2("The reference model fit has no stored basis for the smooth ",
          "term(s) ", collapse_comma(names(sm_sub)[is.na(idx)]), ".")
  }
  fit_sub$basis$dpars$mu$sm <- setNames(sm_ref[idx], names(sm_sub))
  fit_sub
}

# stop with a clear message if the projected draws do not have the
# parameters of the smooth terms of the submodel
# @param nms the names of the projected draws
# @param expected the output of projection_par_names()
projection_check_sm_draws <- function(nms, expected) {
  sm_expected <- grep("^(bs|sds|s)_", expected, value = TRUE)
  if (!length(sm_expected)) {
    return(invisible(NULL))
  }
  if (!any(grepl("^(bs|s)_", nms))) {
    stop2("projpred gave the projected draws of the smooth terms in the ",
          "mgcv basis, not in the basis of brms (see the warnings of ",
          "projpred). This happens with projpred versions that do not give ",
          "the brms basis, and if projpred cannot match the basis of the ",
          "reference model fit (for example with user-specified knots).")
  }
  missing_nms <- setdiff(sm_expected, nms)
  if (length(missing_nms)) {
    stop2("projpred gave no projected draws for the smooth term ",
          "parameter(s) ", collapse_comma(missing_nms), " (see the ",
          "warnings of projpred). For example, projpred gives no SDs for a ",
          "smooth term that overlaps another one (t2(x, z) next to s(x)).")
  }
  invisible(NULL)
}

# parameter names that the post-processing of 'fit' needs
# built as in rename_pars()
projection_par_names <- function(fit) {
  sdata <- standata(fit)
  out <- character(0)
  # population-level effects: one design matrix per linear predictor
  x_nms <- grep("^X(_[[:alnum:]]+)?$", names(sdata), value = TRUE)
  for (x_nm in x_nms) {
    sfx <- sub("^X_?", "", x_nm)
    pfx <- if (nzchar(sfx)) paste0("b_", sfx, "_") else "b_"
    out <- c(out, paste0(pfx, colnames(sdata[[x_nm]])))
  }
  if (!is.null(sdata$nthres)) {
    out <- c(out, paste0("b_Intercept[", seq_len(sdata$nthres), "]"))
  }
  # smooth terms of 'mu', as in rename_sm()
  smf <- frame_sm(brmsterms(formula(fit))$dpars$mu, fit$data)
  if (has_rows(smf)) {
    if (length(colnames(sdata$Xs))) {
      out <- c(out, paste0("bs_", colnames(sdata$Xs)))
    }
    for (i in seq_rows(smf)) {
      lab_k <- paste0(smf$label[i], "_", seq_len(smf$nbases[i]))
      out <- c(out, paste0("sds_", lab_k))
      for (k in seq_len(smf$nbases[i])) {
        n_k <- NCOL(sdata[[paste0("Zs_", i, "_", k)]])
        out <- c(out, paste0("s_", lab_k[k], "[", seq_len(n_k), "]"))
      }
    }
  }
  # group-level effects
  re <- fit$ranef
  if (NROW(re)) {
    for (id in unique(re$id)) {
      r <- re[re$id == id, , drop = FALSE]
      g <- r$group[1]
      rnames <- get_rnames(r)
      out <- c(out, paste0("sd_", g, "__", as.vector(rnames)))
      if (nrow(r) > 1L && isTRUE(r$cor[1])) {
        out <- c(out, get_cornames(
          rnames, paste0("cor_", g), brackets = FALSE
        ))
      }
    }
    for (i in seq_len(nrow(re))) {
      r <- re[i, , drop = FALSE]
      p <- usc(combine_prefix(r))
      lvls <- gsub("[ \t\r\n]", ".", attr(re, "levels")[[r$group]])
      out <- c(out, paste0(
        "r_", r$group, usc(p), make_index_names(lvls, r$coef, dim = 2)
      ))
    }
  }
  aux <- switch(family(fit)$family,
    gaussian = , lognormal = "sigma",
    negbinomial = , weibull = "shape",
    NULL
  )
  c(out, aux)
}

# rename population-level columns from model.matrix() names to brms names
# for example "I(x^2)" becomes "IxE2"
rename_projection_b <- function(nms) {
  is_b <- grepl("^b_", nms) & !grepl("^b_Intercept\\[", nms)
  nms[is_b] <- paste0("b_", rename(sub("^b_", "", nms[is_b])))
  nms
}

# reference draw and chain of each projected draw, and the projected
# draws to keep so that all chains have the same number of draws
# @return a list with elements 'keep' (indices of projected draws, chain by
#   chain), 'ref_ids' (reference draw of each kept draw) and 'chain' (chain
#   of each kept draw)
projection_chains <- function(prj, fit) {
  cl_ref <- prj$cl_ref
  n_prj <- prj$nprjdraws
  if (is.null(cl_ref) || is.null(n_prj)) {
    stop2("The projection has no 'cl_ref' or 'nprjdraws' element.")
  }
  s_used <- which(!is.na(cl_ref))
  ref_of_prj <- integer(n_prj)
  ref_of_prj[cl_ref[s_used]] <- s_used
  n_ref <- ndraws(fit)
  n_chains <- nchains(fit)
  if (length(cl_ref) != n_ref || n_ref %% n_chains != 0) {
    stop2("The reference model draws (", length(cl_ref), ") are not the ",
          "draws of the brms fit (", n_ref, " in ", n_chains, " chains).")
  }
  chain_of_prj <- (ref_of_prj - 1L) %/% (n_ref / n_chains) + 1L
  counts <- tabulate(chain_of_prj, nbins = n_chains)
  n_keep <- min(counts)
  if (n_keep < 2L) {
    message("A chain has fewer than 2 projected draws; the result has ",
            "one chain.")
    return(list(
      keep = seq_len(n_prj), ref_ids = ref_of_prj, chain = rep(1L, n_prj)
    ))
  }
  keep <- ulapply(seq_len(n_chains), function(i) {
    idx <- which(chain_of_prj == i)
    idx[order(ref_of_prj[idx])][seq_len(n_keep)]
  })
  if (length(keep) < n_prj) {
    message("Dropped ", n_prj - length(keep), " projected draw(s) so that ",
            "each of the ", n_chains, " chains has ", n_keep, " draws.")
  }
  list(keep = keep, ref_ids = ref_of_prj[keep], chain = chain_of_prj[keep])
}

# stanfit object that holds the draws of a matrix
# @param draws S x Q matrix; column names are the parameter names,
#   rows are ordered chain by chain
# @param chain chain of each row; all chains have the same number of rows
stanfit_from_draws <- function(draws, chain = rep(1L, nrow(draws)),
                               model_name = "projection") {
  rstan_ns <- asNamespace("rstan")
  nms <- colnames(draws)
  chains <- sort(unique(chain))
  n_iter <- sum(chain == chains[1])
  samples <- lapply(seq_along(chains), function(i) {
    d <- draws[chain == chains[i], , drop = FALSE]
    smp <- as.data.frame(unclass(d), optional = TRUE)
    names(smp) <- nms
    rownames(smp) <- NULL
    attr(smp, "sampler_params") <-
      as.data.frame(matrix(nrow = n_iter, ncol = 0))
    attr(smp, "adaptation_info") <- character(0)
    attr(smp, "args") <- list(sampler_t = "Fixed_param", chain_id = i)
    attr(smp, "mean_pars") <- colMeans(d)
    attr(smp, "mean_lp__") <- NA_real_
    smp
  })
  n_chains <- length(chains)
  dims <- setNames(rep(list(integer(0)), length(nms)), nms)
  sim <- list(
    samples = samples, iter = n_iter, thin = 1L, warmup = 0L,
    chains = n_chains, n_save = rep(n_iter, n_chains),
    warmup2 = rep(0L, n_chains),
    permutation = lapply(seq_len(n_chains), function(i) seq_len(n_iter)),
    pars_oi = nms, dims_oi = dims, fnames_oi = nms, n_flatnames = length(nms)
  )
  stan_args <- lapply(seq_len(n_chains), function(i) list(
    chain_id = i, iter = n_iter, warmup = 0L, thin = 1L,
    method = "sampling", algorithm = "Fixed_param", save_warmup = FALSE
  ))
  null_dso <- methods::new(
    methods::getClass("cxxdso", where = rstan_ns),
    sig = list(character(0)), dso_saved = FALSE,
    dso_filename = character(0), modulename = character(0),
    system = R.version$system, cxxflags = character(0),
    .CXXDSOMISC = new.env(parent = emptyenv())
  )
  null_sm <- methods::new(
    methods::getClass("stanmodel", where = rstan_ns),
    model_name = model_name, model_code = character(0), model_cpp = list(),
    dso = null_dso
  )
  methods::new(
    methods::getClass("stanfit", where = rstan_ns),
    model_name = model_name, model_pars = nms, par_dims = dims, mode = 0L,
    sim = sim, inits = list(), stan_args = stan_args, stanmodel = null_sm,
    date = format(Sys.time(), "%a %b %d %X %Y"),
    .MISC = new.env(parent = emptyenv())
  )
}

# PSIS-LOO of the submodel with the importance ratios of the reference model
projection_loo <- function(fit_sub, fit_ref, ref_ids, chain) {
  ll_sub <- log_lik(fit_sub)
  ll_ref <- log_lik(fit_ref, draw_ids = ref_ids)
  r_eff <- loo::relative_eff(exp(ll_ref), chain_id = chain)
  # relative_eff() gives NA for a constant column; use 1, as loo::psis() does
  if (anyNA(r_eff)) {
    message("r_eff is NA for ", sum(is.na(r_eff)), " observation(s); ",
            "using r_eff = 1 for them.")
    r_eff[is.na(r_eff)] <- 1
  }
  # as projpred: standard importance sampling if loo::psis() would not
  # smooth (too few draws for the tail)
  n_draws <- nrow(ll_ref)
  tail_len <- ceiling(min(0.2 * n_draws, 3 * sqrt(n_draws)))
  if (tail_len < 5) {
    message("Using standard importance sampling (SIS) due to a small ",
            "number of draws.")
    is_method <- "sis"
    is_fun <- loo::sis
  } else {
    is_method <- "psis"
    is_fun <- loo::psis
  }
  # the tail length of the Pareto smoothing uses r_eff = 1 (as projpred);
  # the effective sample sizes and the MCSE use the r_eff of the chains
  # TODO: replace the loo internals with an exported loo function
  psis_ref <- is_fun(-ll_ref, r_eff = 1)
  attr(psis_ref, "r_eff") <- r_eff
  psis_ref$diagnostics$r_eff <- r_eff
  psis_ref$diagnostics$n_eff <- loo:::psis_n_eff(
    weights(psis_ref, normalize = TRUE, log = FALSE), r_eff
  )
  pointwise <- loo:::pointwise_loo_calcs(ll_sub, psis_ref)
  # the stored importance-sampling object lets loo_predict(), loo_epred()
  # and the LOO-PIT use the reference ratios
  out <- loo:::importance_sampling_loo_object(
    pointwise = pointwise, diagnostics = psis_ref$diagnostics,
    dims = dim(psis_ref), is_method = is_method, is_object = psis_ref
  )
  attr(out, "yhash") <- hash_response(fit_sub)
  out
}

# stop because a function is not available for a brmsfit_projection
# @param what the function that is not available
# @param call the call to show in the error message; if NULL, the call of
#   the function that calls stop_projection()
stop_projection <- function(what, call = NULL) {
  if (is.null(call)) {
    call <- rlang::caller_call()
  }
  stop2(what, " is not available for a 'brmsfit_projection' ",
        "(a fit with projected draws).", call = call)
}

# stop if 'x' is a brmsfit_projection
stop_if_projection <- function(x, what) {
  if (is.brmsfit_projection(x)) {
    stop_projection(what, call = rlang::caller_call())
  }
  invisible(x)
}

# loo() returns the stored LOO object, with its importance-sampling object,
# so that loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT (which
# call loo(save_psis = TRUE)) use the reference ratios
#' @export
loo.brmsfit_projection <- function(x, ..., save_psis = FALSE,
                                   moment_match = FALSE, reloo = FALSE,
                                   newdata = NULL, resp = NULL) {
  dots <- list(...)
  if (any(ulapply(dots, is.brmsfit))) {
    stop2("loo() of a 'brmsfit_projection' takes one model; use ",
          "loo_compare() for several models.")
  }
  if (isTRUE(moment_match) || isTRUE(reloo)) {
    stop_projection("loo() with moment matching or reloo")
  }
  if (!is.null(newdata)) {
    stop_projection("loo() with 'newdata'")
  }
  # pp_check() passes 'draw_ids = NULL' for the LOO-PIT
  if (!is.null(dots[["ndraws"]]) || !is.null(dots[["draw_ids"]])) {
    stop_projection(
      "loo() with 'ndraws' or 'draw_ids' (the stored LOO uses all draws)"
    )
  }
  out <- x$criteria$loo
  if (is.null(out)) {
    stop2("No stored LOO; use as_brmsfit(loo = TRUE).")
  }
  if (isTRUE(save_psis) && is.null(out$psis_object)) {
    stop2("The stored LOO uses standard importance sampling (few draws), ",
          "so loo_predict(), loo_epred(), loo_linpred() and the LOO-PIT ",
          "are not available. Use more projected draws.")
  }
  out
}

# add_criterion(): the stored criteria and "bayes_R2" (valid for projected
# draws); other criteria stop
#' @export
add_criterion.brmsfit_projection <- function(x, criterion, ...) {
  bad <- setdiff(criterion, c(names(x$criteria), "bayes_R2", "R2"))
  if (length(bad)) {
    stop_projection(paste0("add_criterion() with ", collapse_comma(bad)))
  }
  overwrite <- list(...)[["overwrite"]]
  recompute <- setdiff(criterion, c("bayes_R2", "R2"))
  if (isTRUE(overwrite) && length(recompute)) {
    stop_projection(paste0(
      "add_criterion() with 'overwrite = TRUE' for ",
      collapse_comma(recompute)
    ))
  }
  NextMethod()
}

#' @export
update.brmsfit_projection <- function(object, ...) {
  stop_projection("update()")
}

#' @export
waic.brmsfit_projection <- function(x, ...) {
  stop_projection("waic()")
}

#' @export
kfold.brmsfit_projection <- function(x, ...) {
  stop_projection("kfold()")
}

#' @export
psis.brmsfit_projection <- function(log_ratios, ...) {
  stop_projection("psis()")
}

#' @export
loo_model_weights.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_model_weights()")
}

#' @export
loo_moment_match.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_moment_match()")
}

#' @export
loo_subsample.brmsfit_projection <- function(x, ...) {
  stop_projection("loo_subsample()")
}

#' @export
loo_R2.brmsfit_projection <- function(object, ...) {
  stop_projection("loo_R2()")
}

# model_weights() with weights = "loo" uses the stored LOO objects
#' @export
model_weights.brmsfit_projection <- function(x, ..., weights = "stacking",
                                             model_names = NULL) {
  method <- validate_weights_method(weights)
  if (method != "loo") {
    stop_projection(paste0("model_weights() with weights = '", method, "'"))
  }
  # the names of the models in the call of the user
  if (is.null(model_names)) {
    model_names <- names(split_dots(x, ...)$models)
  }
  model_weights.brmsfit(x, ..., weights = weights, model_names = model_names)
}

#' @export
reloo.brmsfit_projection <- function(x, ...) {
  stop_projection("reloo()")
}
