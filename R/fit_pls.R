# Port of SSD.fit_pls, SSD.fit_multipls and _regression_gradients in
# ssdiff/ssd.py, and of ssdiff/backends/pls.py (with the fields of PLSResult
# and MultiPLSResult in ssdiff/results). Change them together.

#' Fit a PLS gradient
#'
#' Fits a partial least squares regression (PLS1) of a numeric outcome on the
#' text's document vectors, both standardized, and turns its coefficients
#' into a semantic gradient (`beta`): the direction in embedding space along
#' which the outcome grows. A higher alignment means a higher outcome.
#'
#' With `k = "auto"`, plskit's `pls1_find_k_optimal()` (selector `"r2_se"`,
#' five-fold cross-validation) picks the number of components, and the
#' p-value is plskit's confirmatory test at k = 1, independent of that
#' choice. With a whole number `k`, the model has `k` components and the test
#' runs at `k`. The test is plskit's `test_method = "auto"` (Lenartowicz and
#' Plisiecki, 2026), which runs `split_exact` or `split_nb`, chosen from the
#' vectors alone; `test$name` says which ran.
#'
#' @section Covariates:
#' With a formula such as `score ~ age + gender`, the formula's fixed effects
#' go to plskit as `covariates`: plskit standardizes the outcome and the
#' document vectors, takes the covariates out of both, and runs PLS on what is
#' left. The tests permute under the covariates (Freedman-Lane), so they hold
#' their size when the covariates use many degrees of freedom; the test and the
#' diagnostic chain that picks `k` are `split_exact`. `beta` is in SD units of
#' the outcome itself. `r2` is that of the outcome with the covariates taken
#' out, and the residuals the fit reports have the covariates taken out. The
#' covariates' own coefficients are not reported:
#' use [fit_regression()] for them, and for random effects, which `fit_pls()`
#' does not take.
#'
#' @section Several gradients:
#' With `ssd_gradients = N > 1`, the result also holds `N` parts of
#' this fit's `beta`, `units[["dim-1"]]` ... `units[["dim-N"]]`, which sum to
#' it. `plskit::profiles()` cuts `beta` along the document principal
#' components into `N` blocks with about equal shares of the squared
#' coefficients, and, with `gradients = "profiles"`, rotates the parts by
#' varimax on the document scores and orders them by size in standardized
#' space, largest first. Each keeps
#' the sign the model gives it, so its `score_corr` can be negative. `N` does
#' not depend on `k`, except with `gradients = "components"` or
#' `"components_raw"`, which split `beta` along the fit's `k` PLS weights.
#' The standard fit does not change.
#'
#' @param s A text from [ssd()], with document vectors.
#' @param y The numeric outcome: values, one per document, a column name of
#'   `data`, or a formula whose left side names the outcome column and whose
#'   right side holds fixed covariates. Documents with a missing outcome drop
#'   out.
#' @param data A data frame with one row per document, or `NULL`.
#' @param k The number of PLS components, or `"auto"`.
#' @param k_max The largest k that `k = "auto"` tries, capped at `n - 1` and
#'   the vector dimension.
#' @param ssd_gradients The number of gradients, from 1 to `min(n - 1, D)`.
#' @param gradients How the `N` parts are made, with `ssd_gradients > 1`:
#'   `"profiles"` ([plskit::profiles()]) rotates them by varimax on the
#'   document scores and orders them by size, largest first; `"factors"`
#'   ([plskit::factors()]) keeps the plain split into consecutive blocks
#'   along the document principal components, unrotated, in block order, with
#'   `fit_info$rotate` and `pls_info$rotate` `NA`. `"components"` and
#'   `"components_raw"` split `beta` along the fit's `k` PLS weights instead,
#'   so `ssd_gradients` must equal `k`: part i is `beta` projected on weight
#'   i. `"components"` first rotates the weights by varimax against the
#'   vocabulary (`rotate` `"words"`) and orders the parts by size;
#'   `"components_raw"` keeps the unrotated weights, in PLS order. All four
#'   sum to `beta`.
#' @param n_splits Random splits of the split-half tests; `NULL` uses
#'   plskit's default. `fit_info$n_splits` is the count the test used.
#' @param random_state Seed of plskit's random splits, a whole number from 0
#'   to 2^53 - 1.
#' @param test `FALSE` skips the confirmatory test; `pvalue` is then `NA`.
#' @param verbose `TRUE` shows the steps.
#' @return An object of class `c("ssd_pls", "ssd_result")`, a list with:
#'   \describe{
#'   \item{`stats`}{a one-row data frame: `backend` (`"PLS"`), `r2`,
#'     `pvalue`, `n_raw`, `n_kept`, `n_dropped`, `y_mean`, `y_std`,
#'     `beta_norm`, `delta`, `iqr_effect`, `y_corr_pred`;}
#'   \item{`fit_info`}{a one-row data frame of the fit's settings, the number
#'     of components (`n_components`) and the k of the test (`p_at_k`)
#'     included;}
#'   \item{`test`}{a one-row data frame: `name` (the method plskit ran),
#'     `pvalue`, `split_r2`, `n_splits`, `random_state`;}
#'   \item{`beta`, `gradient`}{the gradient, on the standardized-outcome
#'     scale, and its unit vector;}
#'   \item{`y`, `alignment_scores`, `y_hat`, `residuals`}{the outcome of the
#'     rows used, their cosine with the gradient, the predicted outcome and
#'     the residual (with the covariates taken out, given a formula);}
#'   \item{`outcome_name`}{the outcome's name;}
#'   \item{`component_scores`, `component_weights`}{the PLS scores T and
#'     weights W;}
#'   \item{`find_k`}{plskit's k-selection result for `k = "auto"`, else
#'     `NULL`;}
#'   \item{`pls_info`, `units`}{with `ssd_gradients > 1`: the rotation's
#'     diagnostics (`ssd_gradients`, `rotate`, `kaiser_normalized`, `sweeps`,
#'     `V_converged`, `random_state`; `order` and `signs` hold `NULL`), and
#'     one unit per gradient, keyed `"dim-1"`, ..., each with `beta`,
#'     `gradient` and `stats` (`cov_share`, `score_corr`); else `NULL`;}
#'   \item{`texts`}{the text the fit used, with its tokens, settings, pack,
#'     and the vectors (`x`) and rows (`keep`) of the documents used;}
#'   \item{`fit_args`}{the formula (as a string) and the other arguments.}
#'   }
#' @examples
#' \dontrun{
#' s <- ssd(df$essay, lexicon = c("work", "job"))
#' r <- fit_pls(s, "score", data = df)
#' r <- fit_pls(s, score ~ age + gender, data = df, k = 2)
#' r <- fit_pls(s, df$score, ssd_gradients = 3)
#' r$units[["dim-1"]]$stats
#' }
#' @export
fit_pls <- function(s, y, data = NULL, k = "auto", k_max = 5, ssd_gradients = 1, gradients = "profiles", n_splits = NULL, random_state = 2137,
                    test = TRUE, verbose = FALSE) {
  need_pkg("plskit", "fit_pls()")
  if (!identical(k, "auto") && !.is_whole(k)) stop(sprintf("k must be a whole number or \"auto\", got %s", deparse1(k)),
                                                    call. = FALSE)
  if (!identical(k, "auto") && k < 1) stop(sprintf("k must be >= 1, got %s", deparse1(k)), call. = FALSE)
  .check_count(k_max, "k_max")
  if (!is.null(n_splits)) .check_count(n_splits, "n_splits")
  .check_flag(test, "test")
  .check_flag(verbose, "verbose")
  .rng(random_state)                                   # checks the seed
  if (inherits(y, "formula") && length(.text_names(y))) {
    stop("fit_pls() takes covariates only in its formula, no ssd() term; the text is the SSD itself.", call. = FALSE)
  }
  rows <- .outcome_rows(s, y, data, "pls")
  formula <- rows$formula
  fit_args <- c(list(formula = if (is.null(formula)) NULL else deparse1(formula)),
                mget(c("k", "k_max", "ssd_gradients", "gradients", "n_splits", "random_state", "test")))
  n_kept <- rows$n_kept
  D <- ncol(rows$x)
  g_max <- min(n_kept - 1L, D)
  if (!.is_whole(ssd_gradients) || ssd_gradients < 1 || ssd_gradients > g_max) {
    stop(sprintf("ssd_gradients must be a whole number in [1, %d] (min(n - 1, D) = min(%d, %d)); got %s",
                 g_max, n_kept - 1L, D, deparse1(ssd_gradients)), call. = FALSE)
  }
  if (!is.character(gradients) || length(gradients) != 1L ||
      !gradients %in% c("profiles", "factors", "components", "components_raw")) {
    stop(sprintf("gradients must be 'profiles', 'factors', 'components' or 'components_raw'; got %s",
                 deparse1(gradients)), call. = FALSE)
  }
  y_std <- .sd_pop(rows$y)
  if (y_std <= 1e-12) {
    stop(sprintf("fit_pls() requires y with nonzero variance (std=%s). PLS1 is undefined when y is constant.",
                 sprintf("%.3g", y_std)), call. = FALSE)
  }

  y_st <- .standardize(rows$y)
  ys <- drop(y_st$x)
  y_mean <- y_st$mean[[1L]]
  y_scale <- y_st$scale[[1L]]
  x_st <- .standardize(rows$x)
  xs <- x_st$x
  x_mean <- x_st$mean
  # plskit takes the covariates out itself (Freedman-Lane in its tests): it
  # standardizes first, then takes the residual on [1, Z]. xt and yt are that
  # same residual, for the parts computed after the fit.
  Z <- if (is.null(formula)) NULL else .pls_covariates(formula, rows$data)
  xt <- xs
  yt <- ys
  if (!is.null(Z)) {
    r <- unname(qr.resid(qr(cbind(1, Z)), cbind(ys, xs)))
    yt <- r[, 1L]
    xt <- r[, -1L, drop = FALSE]
    if (.sd_pop(yt) <= 1e-8) {
      stop("The formula's covariates explain y fully, so no variance is left for the text.", call. = FALSE)
    }
  }
  split_args <- if (is.null(n_splits)) list() else list(n_splits = as.integer(n_splits))

  find_k <- NULL
  test_name <- NA_character_
  pvalue <- NA_real_
  n_splits_used <- NA_integer_
  confirm <- function(at) {
    r <- plskit::pls1_confirmatory_test(xs, ys, at, test_method = "auto", args = if (length(split_args)) split_args,
                                        pre_standardized = TRUE, seed = random_state,
                                        covariates = Z)
    test_name <<- r$test_method
    pvalue <<- as.numeric(r$pvalue)
    n_splits_used <<- as.integer(r$n_splits)
  }
  if (identical(k, "auto")) {
    eff_k_max <- max(min(as.integer(k_max), n_kept - 1L, D), 1L)
    if (verbose) message(sprintf("[fit_pls] auto-selecting k via find_k_optimal (selector=r2_se, k_max=%d)", eff_k_max))
    diagnostic <- if (is.null(Z)) "split_nb" else "split_exact"   # split_nb refuses covariates
    find_k <- plskit::pls1_find_k_optimal(xs, ys, eff_k_max, selector = "r2_se", diagnostic = diagnostic,
                                          args = c(list(n_folds = 5L), split_args),
                                          pre_standardized = TRUE, seed = random_state,
                                          covariates = Z)
    k_star <- as.integer(find_k$k_star)
    if (k_star < 1L) {
      stop("fit_pls(k = \"auto\"): plskit found no component (k_star = 0); y shows no signal in X.", call. = FALSE)
    }
    if (verbose) {
      message(sprintf("[fit_pls] k_star = %d", k_star))
      if (k_star > 1L) {
        p <- find_k$pvalues[seq_len(k_star)]
        message(sprintf("[fit_pls] diagnostic chain (%s, k=1..%d): %s", find_k$diagnostic, k_star,
                        paste(sprintf("%.3g", p), collapse = ", ")))
        message(sprintf("        path-max: %.3g  [same-sample]", max(p, na.rm = TRUE)))
      }
    }
    n_comp <- k_star
    p_at_k <- 1L
  } else {
    n_comp <- as.integer(min(k, n_kept - 1L, D))
    p_at_k <- n_comp
  }
  if (ssd_gradients > 1L && gradients %in% c("components", "components_raw") && ssd_gradients != n_comp) {
    stop(sprintf("gradients='%s' needs ssd_gradients equal to the fit's k=%d; got ssd_gradients=%s",
                 gradients, n_comp, deparse1(ssd_gradients)), call. = FALSE)
  }
  if (test) {
    if (verbose) message(sprintf("[fit_pls] running k=%d confirmatory test (test_method='auto')", p_at_k))
    confirm(p_at_k)
    if (verbose) message(sprintf("[fit_pls] p-value (k=%d, %s) = %.6g", p_at_k, test_name, pvalue))
  }

  m <- plskit::pls1_fit(xs, ys, k = n_comp, pre_standardized = TRUE, seed = random_state, covariates = Z)
  y_pred <- drop(xt %*% m$coef)
  ss_tot <- sum((yt - mean(yt))^2)
  r2 <- if (ss_tot > 0) 1 - sum((yt - y_pred)^2) / ss_tot else 0
  # coef is on the scale of xs; xt is not rescaled, so beta keeps this rule.
  beta <- m$coef / x_st$scale

  grad <- NULL
  if (ssd_gradients > 1 && gradients %in% c("profiles", "factors")) {
    # plskit::profiles() refuses a model fitted with covariates; coef on xt
    # gives profiles that basis, and factors the same parts as
    # factors(m, xs, covariates = Z).
    src <- if (is.null(Z)) m else m$coef
    grad <- .gradient_units(.split_beta(src, xt, ssd_gradients, gradients), xt, yt, x_st$scale, random_state)
  } else if (ssd_gradients > 1) {
    L <- if (gradients == "components") .word_target(.embeddings_from_ref(s$pack), m$W, x_mean, x_st$scale)
    grad <- .gradient_units(.split_components(m$W, m$coef, L), xt, yt, x_st$scale, random_state, rotate = "words")
  }

  y_hat <- y_mean + y_scale * drop(sweep(rows$x, 2L, x_mean) %*% beta)
  unit <- .regression_unit(beta, rows$x, rows$y, drop(rows$x %*% beta), y_scale)
  tested <- !is.na(test_name)
  structure(list(
    stats = data.frame(backend = "PLS", r2 = r2, pvalue = pvalue, n_raw = rows$n_raw, n_kept = n_kept,
                       n_dropped = rows$n_dropped, y_mean = mean(rows$y), y_std = y_std, unit$stats,
                       stringsAsFactors = FALSE),
    fit_info = data.frame(
      n_components = n_comp, p_at_k = p_at_k, n_splits = n_splits_used, random_state = random_state,
      k_min = NA_integer_, k_max = NA_integer_, k_step = NA_integer_, best_k = NA_integer_,
      pca_k_source = NA_character_, formula = if (is.null(formula)) NA_character_ else deparse1(formula),
      family = NA_character_, ssd_gradients = as.integer(ssd_gradients),
      rotate = if (is.null(grad)) NA_character_ else grad$pls_info$rotate,
      outcome = rows$outcome_name,
      stringsAsFactors = FALSE),
    test = data.frame(name = test_name, pvalue = pvalue, split_r2 = NA_real_,
                      n_splits = n_splits_used,
                      random_state = if (tested) random_state else NA_real_, stringsAsFactors = FALSE),
    beta = unit$beta,
    gradient = unit$gradient,
    y = rows$y,
    alignment_scores = unit$alignment_scores,
    y_hat = y_hat,
    residuals = if (is.null(formula)) rows$y - y_hat else (yt - y_pred) * y_scale,
    outcome_name = rows$outcome_name,
    component_scores = m$T,
    component_weights = m$W,
    find_k = find_k,
    pls_info = grad$pls_info,
    units = grad$units,
    texts = list(.result_text(s, rows$keep, rows$x, rows$n_no_vector)),
    fit_args = fit_args
  ), class = c("ssd_pls", "ssd_result"))
}

#' Fit PLS gradients for several outcomes
#'
#' Fits PLS3 (PLS correlation): the singular value decomposition of the
#' cross-covariance of the standardized document vectors and the
#' standardized outcomes. Dimension i pairs a direction in embedding space
#' (`U[, i]`) with outcome loadings (`V[, i]`). Each dimension is a unit,
#' `units[["dim-1"]]`, ..., with its own gradient.
#'
#' Significance is plskit's PLS3 test of the first dimension, with
#' `test_method = "auto"` (`split_exact` or `split_nb`, chosen from the
#' vectors alone): one p-value for the fit, the same for every `rotate`.
#' Dimensions have no p-value of their own.
#'
#' @section Rotation:
#' One orthogonal `R` is applied to both sides (`U_rot = U %*% R`, `V_rot = V
#' %*% R`):
#' - `NULL`: the dimensions of the decomposition as they are.
#' - `"words"`: varimax towards the projection of the 50,000 most frequent
#'   words of the pack onto `U`.
#' - `"outcomes"`: varimax towards the outcome loadings `V`, or towards one
#'   row per group of `outcome_groups`. With `ssd_gradients` equal to the
#'   number of outcomes and no groups, `R = t(V)`: each dimension loads 1 on
#'   one outcome.
#'
#' The rotated modes order the dimensions by their squared cross-covariance.
#' Every mode signs each dimension so that its largest outcome loading is
#' positive.
#'
#' @param s A text from [ssd()], with document vectors.
#' @param y The outcomes, numeric: a matrix or data frame with one row per
#'   document and at least two columns, or column names of `data`. A row with
#'   a missing value in any outcome drops the document.
#' @param data A data frame with one row per document, or `NULL`.
#' @param ssd_gradients The number of dimensions, from 1 to `min(q, n - 1,
#'   D)` for `q` outcomes. `NULL` means `q`, or with `outcome_groups` the
#'   number of rotation target rows.
#' @param rotate `NULL`, `"words"` or `"outcomes"`.
#' @param outcome_groups With `rotate = "outcomes"` only: a named list of
#'   character vectors of outcome names. Each group becomes one rotation
#'   target row, the mean of its outcomes' loadings; outcomes in no group keep
#'   their own row. `ssd_gradients` must not exceed the number of rows.
#' @param n_splits Random splits of the test; `NULL` uses plskit's default.
#' @param n_perm Permutations of the test; unused when `split_nb` runs.
#' @param random_state Seed of the test, a whole number from 0 to 2^53 - 1.
#' @param verbose `TRUE` shows the steps.
#' @return An object of class `c("ssd_multipls", "ssd_result")`, a list
#'   with:
#'   \describe{
#'   \item{`stats`}{a one-row data frame: `n`, `q`, `ssd_gradients`,
#'     `rotate`, `cov_explained` (the share of the squared cross-covariance
#'     the dimensions hold), `pvalue`;}
#'   \item{`pls_info`}{the rotation's diagnostics: `ssd_gradients`, `rotate`,
#'     `order`, `signs`, `kaiser_normalized`, `sweeps`, `V_converged`,
#'     `random_state`;}
#'   \item{`test`}{a one-row data frame: `name` (the method plskit ran),
#'     `pvalue`, `statistic`, `n_splits`, `n_perm`, `random_state`;}
#'   \item{`y`, `outcome_names`, `outcome_groups`}{the outcomes of the rows
#'     used, their names, and the groups;}
#'   \item{`U`, `V`, `singular_values`, `U_rot`, `V_rot`, `R`, `x_scores`,
#'     `y_scores`}{the decomposition, its rotation, and the scores of the
#'     standardized vectors and outcomes on the rotated dimensions;}
#'   \item{`units`}{one per dimension, keyed `"dim-1"`, ..., each with
#'     `beta` (`U_rot[, i]` in the scale of the document vectors), `gradient`
#'     and `stats` (`cov_share`, `score_corr`);}
#'   \item{`texts`}{the text the fit used, with its tokens, settings, pack,
#'     and the vectors (`x`) and rows (`keep`) of the documents used;}
#'   \item{`fit_args`}{the fit's arguments.}
#'   }
#' @examples
#' \dontrun{
#' s <- ssd(df$essay, lexicon = c("work", "job"))
#' r <- fit_multipls(s, c("valence", "arousal"), data = df)
#' r <- fit_multipls(s, c("v1", "v2", "a1"), data = df, rotate = "outcomes",
#'                   outcome_groups = list(valence = c("v1", "v2")))
#' r$units[["dim-1"]]$stats
#' }
#' @export
fit_multipls <- function(s, y, data = NULL, ssd_gradients = NULL, rotate = NULL, outcome_groups = NULL, n_splits = NULL,
                         n_perm = 1000, random_state = 2137, verbose = FALSE) {
  need_pkg("plskit", "fit_multipls()")
  fit_args <- mget(setdiff(names(formals()), c("s", "y", "data", "verbose")))
  if (!is.null(n_splits)) .check_count(n_splits, "n_splits")
  .check_count(n_perm, "n_perm")
  .check_flag(verbose, "verbose")
  .rng(random_state)                                   # checks the seed
  rows <- .outcome_rows(s, y, data, "multipls")
  out_names <- rows$outcome_names
  n_kept <- rows$n_kept
  D <- ncol(rows$x)
  q <- ncol(rows$y)

  constant <- out_names[apply(rows$y, 2L, .sd_pop) <= 1e-12]
  if (length(constant)) {
    stop(sprintf("fit_multipls() requires outcomes with nonzero variance; constant: %s.", .quoted(constant)),
         call. = FALSE)
  }
  if (!(is.null(rotate) || (is.character(rotate) && length(rotate) == 1L && rotate %in% c("words", "outcomes")))) {
    stop(sprintf("rotate must be NULL, 'words' or 'outcomes'; got %s", .shown(rotate)), call. = FALSE)
  }

  grouped <- character(0)                              # outcome -> its group
  if (!is.null(outcome_groups)) {
    if (!identical(rotate, "outcomes")) {
      stop(sprintf("outcome_groups requires rotate='outcomes'; got rotate=%s", .shown(rotate)), call. = FALSE)
    }
    if (!is.list(outcome_groups) || (length(outcome_groups) && (is.null(names(outcome_groups)) ||
        any(!nzchar(names(outcome_groups))) || anyDuplicated(names(outcome_groups)))) ||
        !all(vapply(outcome_groups, function(m) is.null(m) || is.character(m), TRUE))) {
      stop("outcome_groups must be a list of character vectors with unique names", call. = FALSE)
    }
    for (g in names(outcome_groups)) {
      members <- outcome_groups[[g]]
      if (!length(members)) stop(sprintf("outcome_groups[['%s']] is empty.", g), call. = FALSE)
      for (name in members) {
        if (!name %in% out_names) {
          stop(sprintf("outcome_groups[['%s']]: unknown outcome '%s'; outcomes are %s.", g, name, .quoted(out_names)),
               call. = FALSE)
        }
        if (name %in% names(grouped)) {
          stop(sprintf("outcome '%s' is in two groups: '%s' and '%s'.", name, grouped[[name]], g), call. = FALSE)
        }
        grouped[[name]] <- g
      }
    }
  }

  # One rotation target row per group plus one per ungrouped outcome.
  n_rows <- if (length(outcome_groups)) length(outcome_groups) + q - length(grouped) else q
  default_note <- if (is.null(ssd_gradients)) " (the default: one per outcome, or per group with outcome_groups)" else ""
  if (is.null(ssd_gradients)) ssd_gradients <- n_rows
  k_max <- min(q, n_kept - 1L, D)
  if (!.is_whole(ssd_gradients) || ssd_gradients < 1 || ssd_gradients > k_max) {
    stop(sprintf("ssd_gradients must be a whole number in [1, %d] (min(q, n - 1, D) = min(%d, %d, %d)); got %s%s",
                 k_max, q, n_kept - 1L, D, deparse1(ssd_gradients), default_note), call. = FALSE)
  }
  k <- as.integer(ssd_gradients)
  if (k > n_rows) {
    stop(sprintf(paste0("rotate='outcomes' needs ssd_gradients <= the number of rotation target rows (%d: one per ",
                        "group plus one per ungrouped outcome); got ssd_gradients=%d"), n_rows, k), call. = FALSE)
  }

  x_st <- .standardize(rows$x)
  xs <- x_st$x
  ys <- unname(.standardize(rows$y)$x)
  m <- tryCatch(
    plskit::pls3_fit(xs, ys, k = k, pre_standardized_X = TRUE, pre_standardized_Y = TRUE),
    plskit_error = function(e) stop(sprintf("plskit::pls3_fit rejected ssd_gradients=%d: %s", k, conditionMessage(e)),
                                    call. = FALSE))
  if (m$k_used < k) {
    stop(sprintf(paste0("plskit::pls3_fit kept k_used=%d components of ssd_gradients=%d%s; the rest fall below its ",
                        "truncation floor (e.g. collinear outcomes). Refit with ssd_gradients <= %d."),
                 m$k_used, k, default_note, m$k_used), call. = FALSE)
  }
  U <- m$U
  V <- m$V
  sigma <- m$singular_values

  # rotate = "outcomes" without groups leaves L = NULL: .pls3_rotate() targets V itself.
  L <- NULL
  if (identical(rotate, "words")) {
    L <- .word_target(.embeddings_from_ref(s$pack), U, x_st$mean, x_st$scale)
  } else if (identical(rotate, "outcomes") && !is.null(outcome_groups)) {
    L <- rbind(do.call(rbind, lapply(outcome_groups, function(m) colMeans(V[match(m, out_names), , drop = FALSE]))),
               V[!out_names %in% names(grouped), , drop = FALSE])
  }
  rot <- .pls3_rotate(U, V, sigma, rotate, L)
  cov_explained <- sum(sigma^2) / sum(crossprod(xs, ys)^2)

  if (verbose) {
    message(sprintf("[fit_multipls] running LV1 test (test_method='auto', n_perm=%d)", as.integer(n_perm)))
  }
  r <- plskit::pls3_confirmatory_test(xs, ys, 1L, test_method = "auto",
                                      args = c(list(n_perm = as.integer(n_perm)),
                                               if (!is.null(n_splits)) list(n_splits = as.integer(n_splits))),
                                      seed = random_state)

  x_scores <- xs %*% rot$U_rot
  y_scores <- ys %*% rot$V_rot
  sigma2 <- sigma^2
  units <- lapply(seq_len(k), function(i) {
    beta <- rot$U_rot[, i] / x_st$scale
    list(beta = beta, gradient = .unit_vector(beta),
         stats = data.frame(cov_share = sum(rot$R[, i]^2 * sigma2) / sum(sigma2),
                            score_corr = stats::cor(x_scores[, i], y_scores[, i])))
  })
  names(units) <- paste0("dim-", seq_len(k))
  structure(list(
    stats = data.frame(n = n_kept, q = q, ssd_gradients = k, rotate = if (is.null(rotate)) NA_character_ else rotate,
                       cov_explained = cov_explained, pvalue = as.numeric(r$pvalue), stringsAsFactors = FALSE),
    pls_info = .pls_info(k, rotate, rot, random_state),
    test = data.frame(name = r$test_method, pvalue = as.numeric(r$pvalue), statistic = as.numeric(r$statistic),
                      n_splits = as.integer(r$n_splits), n_perm = if (is.null(r$n_perm)) NA_integer_ else as.integer(r$n_perm),
                      random_state = random_state, stringsAsFactors = FALSE),
    y = rows$y,
    outcome_names = out_names,
    outcome_groups = outcome_groups,
    U = U,
    V = V,
    singular_values = sigma,
    U_rot = rot$U_rot,
    V_rot = rot$V_rot,
    R = rot$R,
    x_scores = x_scores,
    y_scores = y_scores,
    units = units,
    texts = list(.result_text(s, rows$keep, rows$x, rows$n_no_vector)),
    fit_args = fit_args
  ), class = c("ssd_multipls", "ssd_result"))
}

# ---------------------------------------------------------------------------
# Helpers of the fits
# ---------------------------------------------------------------------------

# The formula's fixed-effects design without its intercept column, or NULL
# when nothing is left. plskit adds its own intercept. `data` holds the kept rows.
.pls_covariates <- function(formula, data) {
  rhs <- formula[[3L]]
  if (.has_bar(rhs)) {
    stop("fit_pls() takes fixed covariates only, but the formula has random effects. Use fit_regression() for random effects.",
         call. = FALSE)
  }
  unknown <- setdiff(all.vars(rhs), names(data))
  if (length(unknown)) {
    stop(sprintf("fit_pls(): the formula uses %s, which data does not have.", .quoted(unknown)), call. = FALSE)
  }
  .check_nobs(formula, data)
  X <- stats::model.matrix(stats::as.formula(call("~", rhs), env = environment(formula)), data)
  Z <- unname(X[, colnames(X) != "(Intercept)", drop = FALSE])
  if (ncol(Z)) Z
}

# ---------------------------------------------------------------------------
# Rotation (ssdiff/backends/pls.py)
# ---------------------------------------------------------------------------

.NO_ROTATION_META <- list(sweeps = 0L, V_converged = 0, kaiser_normalized = FALSE)

# The varimax target of rotate = "words": the leading 50,000 rows of the
# pack, centred and scaled as the document vectors were, projected onto W
# (D x k). Python computes it in float32, R in double.
.word_target <- function(emb, W, x_mean, x_scale) {
  M <- W / x_scale
  L <- emb$vectors[seq_len(min(.RAM_TOP_N, nrow(emb$vectors))), , drop = FALSE] %*% M
  sweep(L, 2L, drop(x_mean %*% M))
}

# Orthogonal R (k x k) from plskit's varimax of W against the target L, and
# its diagnostics.
.varimax <- function(W, L) {
  spec <- plskit::rotate(W, method = "varimax", L = L)$spec
  list(R = spec$R, meta = list(sweeps = as.integer(spec$sweeps), V_converged = spec$V_converged,
                               kaiser_normalized = spec$args$kaiser_normalize))
}

# A PLS3 pair (U, V) rotated by one orthogonal R (pls3_rotate). c[i], the
# squared cross-covariance of dimension i, orders the rotated modes; every
# mode signs each column so that its largest |V_rot| entry is positive.
# rotate = "outcomes" with L = NULL targets V, and takes R = t(V) when V is square.
.pls3_rotate <- function(U, V, sigma, rotate, L = NULL) {
  k <- ncol(U)
  v <- if (is.null(rotate)) {
    list(R = diag(k), meta = .NO_ROTATION_META)
  } else if (rotate == "outcomes" && is.null(L) && nrow(V) == k) {
    list(R = t(V), meta = .NO_ROTATION_META)
  } else {
    .varimax(U, if (is.null(L)) V else L)
  }
  R <- v$R
  c2 <- colSums(R^2 * sigma^2)
  ord <- if (is.null(rotate)) seq_len(k) else order(-c2, method = "radix")
  U_rot <- (U %*% R)[, ord, drop = FALSE]
  V_rot <- (V %*% R)[, ord, drop = FALSE]
  R <- R[, ord, drop = FALSE]
  idx <- apply(abs(V_rot), 2L, which.max)
  signs <- ifelse(V_rot[cbind(idx, seq_len(k))] < 0, -1, 1)
  list(U_rot = sweep(U_rot, 2L, signs, "*"), V_rot = sweep(V_rot, 2L, signs, "*"), R = sweep(R, 2L, signs, "*"),
       c = c2[ord], order = ord, signs = signs, meta = v$meta)
}

# The rotation diagnostics as a one-row data frame; `order` (1-based) and
# `signs` are list columns.
.pls_info <- function(n, rotate, rot, random_state) {
  data.frame(ssd_gradients = as.integer(n), rotate = if (is.null(rotate)) NA_character_ else rotate,
             order = I(list(rot$order)), signs = I(list(rot$signs)),
             kaiser_normalized = rot$meta$kaiser_normalized, sweeps = rot$meta$sweeps,
             V_converged = rot$meta$V_converged, random_state = random_state, stringsAsFactors = FALSE)
}

# The n parts of a fit's standardized coefficient, as a plskit FactorsResult
# (split_beta). "factors" is plskit::factors(): n consecutive blocks along the
# PCA basis of x with about equal shares of the squared coefficients, in block
# order. "profiles" is plskit::profiles(): the same parts rotated by varimax on
# the scores x W, largest first. x is standardized.
.split_beta <- function(model_or_coef, x, n, gradients) {
  if (gradients == "profiles") {
    plskit::profiles(model_or_coef, x, as.integer(n), pre_standardized = TRUE)$factors
  } else {
    plskit::factors(model_or_coef, x, as.integer(n), pre_standardized = TRUE)
  }
}

# coef split along the k PLS1 weight columns W (D x k), shaped like a plskit
# FactorsResult (split_components). Part i is F_i = w_i (w_i' coef); PLS1
# weights are orthonormal and coef lies in their span, so the parts sum to
# coef, and a rotation W R with R orthogonal keeps both. With a varimax target
# L (.word_target()) the columns are rotated against it and ordered by size,
# largest first; without one they keep the PLS order. The sign of w_i does
# not matter: F_i' coef = (w_i' coef)^2 >= 0.
.split_components <- function(W, coef, L = NULL) {
  spec <- NULL
  if (!is.null(L)) {
    rot <- plskit::rotate(W, method = "varimax", L = L)
    W <- rot$W_rot
    spec <- rot$spec
  }
  proj <- drop(crossprod(W, coef))
  if (!is.null(spec)) {
    ord <- order(-abs(proj), method = "radix")
    W <- W[, ord, drop = FALSE]
    proj <- proj[ord]
  }
  list(F = sweep(W, 2L, proj, "*"), W = W, coef = coef, size = abs(proj), rotation_spec = spec)
}

# The gradient units "dim-1" ... of a plskit FactorsResult, and their
# pls_info (gradient_dims). The columns of f$F sum to f$coef and all are
# divided by x_scale, so the units' betas sum to f$coef / x_scale, the fit's
# beta. A rotated f has them ordered by f$size, in standardized space, largest
# first; an unrotated one is in block order. Each keeps the model's sign.
# cov_share[i] is (f$W[, i]' xs' ys)^2 over its sum. `rotate` names the
# varimax target of a rotated f.
.gradient_units <- function(f, xs, ys, x_scale, random_state, rotate = "docs") {
  # .unit_vector() turns a zero beta into zeros, which would otherwise pass silently.
  if (any(f$size <= 1e-12 * sqrt(sum(f$coef^2)))) {
    stop("ssd_gradients: a gradient is zero. Use a smaller ssd_gradients.", call. = FALSE)
  }
  c2 <- drop(crossprod(f$W, crossprod(xs, ys)))^2
  units <- lapply(seq_len(ncol(f$F)), function(i) {
    beta <- f$F[, i] / x_scale
    list(beta = beta, gradient = .unit_vector(beta),
         stats = data.frame(cov_share = c2[i] / sum(c2), score_corr = stats::cor(drop(xs %*% f$F[, i]), ys)))
  })
  names(units) <- paste0("dim-", seq_along(units))
  spec <- f$rotation_spec
  if (is.null(spec)) rotate <- NULL
  meta <- if (is.null(spec)) .NO_ROTATION_META else
    list(sweeps = as.integer(spec$sweeps), V_converged = spec$V_converged, kaiser_normalized = spec$args$kaiser_normalize)
  list(units = units, pls_info = .pls_info(ncol(f$F), rotate, list(meta = meta), random_state))
}

# ---------------------------------------------------------------------------
# fit_regression(ssd_gradients > 1)
# ---------------------------------------------------------------------------

# Stops unless the gradients can be built: plskit loads, and the formula has
# one text with one plain ssd() term.
.check_regression_gradients <- function(several, labels, text_names, full) {
  need_pkg("plskit", "fit_regression(ssd_gradients > 1)")
  ph <- .placeholder(text_names[1L])
  if (several || !identical(.text_labels(labels, ph), ph)) {
    stop(sprintf(paste0("fit_regression(ssd_gradients > 1) needs the text as one plain ssd() term, but the formula ",
                        "is '%s'. A moderated term's beta is a slope difference, which corr(score, y) does not ",
                        "describe."), deparse1(full)), call. = FALSE)
  }
}

# The n parts of one text term's beta, from its fitted component weights `w`
# (K). .split_beta() cuts the K components (p$components, orthonormal rows in
# standardized space) into n consecutive blocks with about equal shares of the
# squared coefficients. plskit takes its basis from X, so X is xs reduced to
# the K components, whose PCA basis is those components in order. With
# "profiles" the parts are rotated on X W, which equals xs W because every
# column of W lies in the span of the components. `p` is fit_regression's part
# of the text, `ys` the standardized y.
.regression_gradients <- function(p, w, ys, n, gradients) {
  K <- length(w)
  if (n > K) {
    stop(sprintf("ssd_gradients=%d is more than the K=%d PCA components of the fit; use ssd_gradients <= K.", n, K),
         call. = FALSE)
  }
  xs <- .standardize(p$x)$x
  Xk <- xs %*% crossprod(p$components)
  f <- .split_beta(drop(crossprod(p$components, w)), Xk, n, gradients)
  .gradient_units(f, xs, ys, p$x_scale, NA)
}
