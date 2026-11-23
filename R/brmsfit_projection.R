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
#' @aliases as_brmsfit.projection
#'
#' @param x For \code{as_brmsfit}, a \code{projection} object (output of
#'   \code{\link[projpred:project]{projpred::project}}) with a \code{brmsfit}
#'   as the reference model fit. Use \code{ndraws} (not \code{nclusters}) in
#'   \code{project}. For \code{is.brmsfit_projection}, an \R object.
#' @param loo Logical. If \code{TRUE} (the default), store a PSIS-LOO object of
#'   the submodel in the result (as \code{\link{add_criterion}} does).
#' @param ... Further arguments passed to methods; currently unused.
#'
#' @details Each projected draw comes from one draw of the reference model, so
#'   it keeps the chain of that draw. Rhat and ESS of the result describe the
#'   MCMC error of the projected draws. If the chains get different numbers of
#'   projected draws, the last draws of the longer chains are dropped.
#'
#'   The stored LOO uses the importance ratios of the reference model
#'   (\eqn{1 / p(y_i | \theta^{ref})}) and the log likelihood of the projected
#'   draws. These are the weights of the \pkg{projpred} LOO without validated
#'   search: the Pareto smoothing uses \code{r_eff = 1}, as \pkg{projpred}
#'   does. The effective sample sizes and the MCSE use the relative
#'   efficiency of the chains. The LOO does not include the selection of the
#'   submodel.
#'
#'   For a \code{brmsfit_projection}, \code{loo} returns the stored LOO object
#'   (also for \code{loo_predict}, \code{loo_epred}, \code{loo_linpred} and the
#'   LOO-PIT). \code{update}, \code{waic}, \code{kfold}, \code{psis},
#'   \code{reloo}, \code{loo_moment_match}, \code{loo_subsample},
#'   \code{loo_R2}, \code{model_weights} and \code{loo_model_weights} stop
#'   with an error, also when the \code{brmsfit_projection} is a further model
#'   in the call.
#'
#'   Not supported: multivariate models, families other than
#'   \code{gaussian}, \code{bernoulli}, \code{binomial}, \code{poisson},
#'   \code{categorical} and \code{cumulative}, addition terms other than
#'   \code{trials} and \code{weights}, the latent projection, clustered
#'   projected draws, and smooth, Gaussian-process, \code{mo}, \code{me},
#'   \code{mi} and \code{cs} terms. The submodel uses the default priors and
#'   formula settings of \pkg{brms}.
#'
#' @return An object of class \code{c("brmsfit_projection", "brmsfit")}.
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
  prj <- x
  loo <- as_one_logical(loo)
  refm <- prj$refmodel
  fit <- refm$fit
  if (!is.brmsfit(fit)) {
    stop2("The reference model fit must be a 'brmsfit'.")
  }
  bform <- formula(fit)
  if (is.mvbrmsformula(bform)) {
    stop2("Multivariate models are not supported.")
  }
  fam <- family(fit)
  if (!fam$family %in% projection_families()) {
    stop2("Family '", fam$family, "' is not supported.")
  }
  if (isTRUE(refm$family$for_latent)) {
    stop2("The latent projection is not supported.")
  }
  # Clustering can give constant weights (one cluster, clusters of equal
  # size), so check also that each projected draw comes from one reference
  # draw.
  cl_ref_used <- prj$cl_ref[!is.na(prj$cl_ref)]
  if (!isTRUE(prj$const_wdraws_prj) || isTRUE(prj$clust_used) ||
      anyDuplicated(cl_ref_used) > 0) {
    stop2("The projected draws come from clustering. ",
          "Use projpred::project() with 'ndraws' instead of 'nclusters'.")
  }
  ad_nms <- names(brmsterms(bform)$adforms)
  ad_bad <- setdiff(ad_nms, c("trials", "weights"))
  if (length(ad_bad)) {
    stop2("Addition terms other than trials() and weights() are not ",
          "supported: ", collapse_comma(ad_bad), ".")
  }
  pred_terms <- prj$predictor_terms
  special_regex <- "(^|[^[:alnum:]_.])(s|t2|te|ti|gp|mo|me|mi|cs)\\("
  if (any(grepl(special_regex, pred_terms))) {
    stop2("Smooth, Gaussian-process, mo(), me(), mi() and cs() terms are ",
          "not supported.")
  }
  fml_sub <- projection_formula(bform$formula, pred_terms, fam$family)
  fit_sub <- brm(
    fml_sub, data = fit$data, family = fam, data2 = fit$data2,
    empty = TRUE, silent = 2, refresh = 0
  )
  draws <- as.matrix(prj, nm_scheme = "brms")
  colnames(draws) <- rename_projection_b(colnames(draws))
  # Correlations of singular fits can exceed [-1, 1] by rounding errors.
  is_cor <- grepl("^cor_", colnames(draws))
  draws[, is_cor] <- pmin(pmax(draws[, is_cor], -1), 1)
  expected <- projection_par_names(fit_sub)
  missing_nms <- setdiff(expected, colnames(draws))
  unused_nms <- setdiff(colnames(draws), expected)
  if (length(missing_nms) || length(unused_nms)) {
    stop2("The projected draws do not match the parameters of the brms ",
          "submodel. Missing: ", collapse_comma(missing_nms),
          ". Not used: ", collapse_comma(unused_nms), ".")
  }
  ch <- projection_chains(prj, fit)
  fit_sub$fit <- stanfit_from_draws(
    draws[ch$keep, expected, drop = FALSE], chain = ch$chain
  )
  fit_sub$algorithm <- "fixed_param"
  fit_sub$projpred <- list(
    predictor_terms = pred_terms,
    draw_ids_prj = ch$keep, draw_ids_ref = ch$ref_ids
  )
  class(fit_sub) <- c("brmsfit_projection", class(fit_sub))
  if (loo) {
    fit_sub$criteria$loo <- projection_loo(fit_sub, fit, ch$ref_ids, ch$chain)
  }
  fit_sub
}

#' @rdname as_brmsfit
#' @export
is.brmsfit_projection <- function(x) {
  inherits(x, "brmsfit_projection")
}

# families supported by as_brmsfit.projection()
projection_families <- function() {
  c("gaussian", "bernoulli", "binomial", "poisson", "categorical",
    "cumulative")
}

# formula of the submodel of a projection
# @param fml_ref formula of the reference model
# @param pred_terms predictor terms of the projection
# @param family name of the family
projection_formula <- function(fml_ref, pred_terms, family) {
  lhs <- deparse0(fml_ref[[2]])
  # Merge the group terms of one grouping factor as projpred does, for
  # example '(1 | g) + (x1 | g)' into '(x1 | g)'.
  # TODO: replace the projpred internals with an exported projpred function.
  rhs_flat <- projpred:::flatten_formula(
    projpred:::make_formula(c("1", pred_terms)),
    duplicates = FALSE
  )
  rhs <- deparse0(rhs_flat[[length(rhs_flat)]])
  if (family == "categorical") {
    # One ID per grouping factor, so that brms correlates the group-level
    # effects of all categories (as projpred does).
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
  if (family(fit)$family == "gaussian") {
    out <- c(out, "sigma")
  }
  out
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
  keep <- ulapply(seq_len(n_chains), function(k) {
    idx <- which(chain_of_prj == k)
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
  samples <- lapply(seq_along(chains), function(k) {
    d <- draws[chain == chains[k], , drop = FALSE]
    smp <- as.data.frame(unclass(d), optional = TRUE)
    names(smp) <- nms
    rownames(smp) <- NULL
    attr(smp, "sampler_params") <-
      as.data.frame(matrix(nrow = n_iter, ncol = 0))
    attr(smp, "adaptation_info") <- character(0)
    attr(smp, "args") <- list(sampler_t = "Fixed_param", chain_id = k)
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
    permutation = lapply(seq_len(n_chains), function(k) seq_len(n_iter)),
    pars_oi = nms, dims_oi = dims, fnames_oi = nms, n_flatnames = length(nms)
  )
  stan_args <- lapply(seq_len(n_chains), function(k) list(
    chain_id = k, iter = n_iter, warmup = 0L, thin = 1L,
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
  is_method <- if (tail_len < 5) "sis" else "psis"
  if (is_method == "sis") {
    message("Using standard importance sampling (SIS) due to a small ",
            "number of draws.")
  }
  is_fun <- get(is_method, asNamespace("loo"))
  # The tail length of the Pareto smoothing uses r_eff = 1 (as projpred).
  # The effective sample sizes and the MCSE use the r_eff of the chains.
  # TODO: replace the loo internals with an exported loo function.
  psis_ref <- is_fun(-ll_ref, r_eff = 1)
  attr(psis_ref, "r_eff") <- r_eff
  psis_ref$diagnostics$r_eff <- r_eff
  psis_ref$diagnostics$n_eff <- loo:::psis_n_eff(
    weights(psis_ref, normalize = TRUE, log = FALSE), r_eff
  )
  pointwise <- loo:::pointwise_loo_calcs(ll_sub, psis_ref)
  # The stored importance-sampling object lets loo_predict(), loo_epred()
  # and the LOO-PIT use the reference ratios.
  out <- loo:::importance_sampling_loo_object(
    pointwise = pointwise, diagnostics = psis_ref$diagnostics,
    dims = dim(psis_ref), is_method = is_method, is_object = psis_ref
  )
  attr(out, "yhash") <- hash_response(fit_sub)
  out
}

# stop because a function is not available for a brmsfit_projection
# @param what the function that is not available
# @param call the call to show in the error message
stop_projection <- function(what, call = rlang::caller_call()) {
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

#' @export
model_weights.brmsfit_projection <- function(x, ...) {
  stop_projection("model_weights()")
}

#' @export
reloo.brmsfit_projection <- function(x, ...) {
  stop_projection("reloo()")
}
