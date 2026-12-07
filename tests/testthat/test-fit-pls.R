# fit_pls(): covariates, guards, the test switch and several gradients
# (spec 03 "fit_pls()").

# The golden text (240 documents, D = 16) and its data columns.
pls_text <- function() {
  d <- golden_texts()
  list(s = ssd(d$text, load_wordpack(test_pack()), lexicon = d$lexicon),
       data = data.frame(y = d$y, cov = d$cov, group = d$group, stringsAsFactors = FALSE))
}

FIT <- list(k = 2, n_splits = 10, random_state = 0)
fit <- function(...) do.call(fit_pls, c(list(...), FIT))

test_that("the covariates are the formula's design without its intercept", with_empty_cache({
  p <- pls_text()
  expect_equal(.pls_covariates(y ~ cov + group, p$data),
               unname(stats::model.matrix(~ cov + group, p$data)[, -1L, drop = FALSE]))
  expect_null(.pls_covariates(y ~ 1, p$data))
}))

test_that("a formula hands plskit the covariates; residuals have them taken out", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  r <- fit(p$s, y ~ cov + group, data = p$data)
  Z <- .pls_covariates(y ~ cov + group, p$data)
  xs <- .standardize(p$s$x)
  ys <- drop(.standardize(p$data$y)$x)
  m <- plskit::pls1_fit(xs$x, ys, k = 2L, pre_standardized = TRUE, seed = 0, covariates = Z)
  pv <- plskit::pls1_confirmatory_test(xs$x, ys, 2L, args = list(n_splits = 10L), pre_standardized = TRUE,
                                       seed = 0, covariates = Z)$pvalue
  expect_equal(r$beta, m$coef / xs$scale, tolerance = 1e-12)
  expect_equal(r$stats$pvalue, pv)
  expect_identical(r$fit_info$formula, "y ~ cov + group")
  expect_identical(r$fit_args$formula, "y ~ cov + group")
  expect_lt(max(abs(stats::cor(r$residuals, Z))), 1e-8)
  # The raw y is described, the adjusted y fitted.
  expect_equal(r$stats$y_mean, mean(p$data$y))
  expect_equal(r$y, p$data$y)
}))

test_that("values, a column name and a formula ~ 1 give the same fit", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  a <- fit(p$s, p$data$y)
  b <- fit(p$s, "y", data = p$data)
  f <- fit(p$s, y ~ 1, data = p$data)
  expect_identical(a$beta, b$beta)
  expect_equal(f$beta, a$beta, tolerance = 1e-10)
  expect_identical(c(a$outcome_name, b$outcome_name), c("y", "y"))
}))

test_that("formula, k, ssd_gradients and constant y raise with Python's messages", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  expect_error(fit_pls(p$s, y ~ cov + ssd(), data = p$data), "no ssd() term", fixed = TRUE)
  expect_error(fit_pls(p$s, y ~ cov + (1 | group), data = p$data),
               "fit_pls() takes fixed covariates only, but the formula has random effects", fixed = TRUE)
  p$data$y2 <- 2 * p$data$y + 1
  expect_error(fit_pls(p$s, y ~ y2, data = p$data),
               "The formula's covariates explain y fully, so no variance is left for the text.", fixed = TRUE)
  expect_error(fit_pls(p$s, rep(3, 240)),
               "fit_pls() requires y with nonzero variance (std=0). PLS1 is undefined when y is constant.", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, k = 0), "k must be >= 1, got 0", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, k = "two"), "k must be a whole number or \"auto\", got \"two\"", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, ssd_gradients = 0),
               "ssd_gradients must be a whole number in [1, 16] (min(n - 1, D) = min(239, 16)); got 0", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, gradients = "rotated"),
               "gradients must be 'profiles', 'factors', 'components' or 'components_raw'", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, k = 2, ssd_gradients = 3, gradients = "components"),
               "gradients='components' needs ssd_gradients equal to the fit's k=2; got ssd_gradients=3", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, ssd_gradients = 17), "[1, 16]", fixed = TRUE)
  expect_error(fit_pls(p$s, p$data$y, ssd_gradients = 2.5), "[1, 16]", fixed = TRUE)
}))

test_that("k = 'auto' with no component found raises", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  fake <- function(...) list(k_star = 0L)
  expect_error(with_mocked_bindings(fit_pls(p$s, p$data$y), pls1_find_k_optimal = fake, .package = "plskit"),
               "plskit found no component (k_star = 0)", fixed = TRUE)
}))

test_that("test = FALSE gives an NA p-value and the same fit", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  a <- fit(p$s, p$data$y)
  b <- fit(p$s, p$data$y, test = FALSE)
  expect_true(is.na(b$stats$pvalue))
  expect_true(all(is.na(unlist(b$test))))
  expect_false(is.na(a$stats$pvalue))
  expect_identical(a$test$pvalue, a$stats$pvalue)
  expect_identical(b$beta, a$beta)
  expect_null(a$find_k)
}))

test_that("ssd_gradients = 3 leaves the standard fit and adds three parts of beta from plskit::profiles()", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  one <- fit(p$s, p$data$y)
  three <- fit(p$s, p$data$y, ssd_gradients = 3)
  expect_null(one$units)
  expect_null(one$pls_info)
  expect_identical(three$beta, one$beta)
  expect_identical(three$stats, one$stats)
  expect_identical(three$fit_info$n_components, one$fit_info$n_components)
  expect_identical(c(three$fit_info$ssd_gradients, three$fit_info$rotate), c("3", "docs"))
  expect_identical(names(three$units), c("dim-1", "dim-2", "dim-3"))

  st <- .standardize(p$s$x)
  ys <- drop(.standardize(p$data$y)$x)
  m <- plskit::pls1_fit(st$x, ys, k = as.integer(three$fit_info$n_components), pre_standardized = TRUE, seed = 0)
  f <- plskit::profiles(m, st$x, 3L)$factors
  B <- sapply(three$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), f$F, tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - three$beta)), 1e-10 * sqrt(sum(three$beta^2)))
  expect_equal(sum(vapply(three$units, function(u) u$stats$cov_share, 0)), 1)
  expect_identical(three$pls_info$ssd_gradients, 3L)
  expect_null(three$pls_info$order[[1]])
}))

test_that("gradients = \"factors\" gives plskit::factors() unrotated", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  res <- fit(p$s, p$data$y, ssd_gradients = 3, gradients = "factors")
  expect_true(is.na(res$fit_info$rotate))
  expect_true(is.na(res$pls_info$rotate))
  expect_identical(res$fit_args$gradients, "factors")
  st <- .standardize(p$s$x)
  ys <- drop(.standardize(p$data$y)$x)
  m <- plskit::pls1_fit(st$x, ys, k = as.integer(res$fit_info$n_components), pre_standardized = TRUE, seed = 0)
  f <- plskit::factors(m, st$x, 3L)
  B <- sapply(res$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), f$F, tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - res$beta)), 1e-10 * sqrt(sum(res$beta^2)))
}))

test_that("gradients = \"components_raw\" projects beta on each PLS weight, in PLS order", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  res <- fit_pls(p$s, p$data$y, k = 3, ssd_gradients = 3, gradients = "components_raw", n_splits = 10,
                 random_state = 0, test = FALSE)
  expect_true(is.na(res$fit_info$rotate))
  st <- .standardize(p$s$x)
  ys <- drop(.standardize(p$data$y)$x)
  m <- plskit::pls1_fit(st$x, ys, k = 3L, pre_standardized = TRUE, seed = 0)
  B <- sapply(res$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), sweep(m$W, 2L, drop(crossprod(m$W, m$coef)), "*"), tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - res$beta)), 1e-10 * sqrt(sum(res$beta^2)))
}))

test_that("gradients = \"components\" projects beta on the word-rotated PLS weights, largest first", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  res <- fit_pls(p$s, p$data$y, k = 3, ssd_gradients = 3, gradients = "components", n_splits = 10,
                 random_state = 0, test = FALSE)
  expect_identical(c(res$fit_info$rotate, res$pls_info$rotate), c("words", "words"))
  st <- .standardize(p$s$x)
  ys <- drop(.standardize(p$data$y)$x)
  m <- plskit::pls1_fit(st$x, ys, k = 3L, pre_standardized = TRUE, seed = 0)
  L <- .word_target(.embeddings_from_ref(p$s$pack), m$W, st$mean, st$scale)
  W_rot <- plskit::rotate(m$W, method = "varimax", L = L)$W_rot
  proj <- drop(crossprod(W_rot, m$coef))
  ord <- order(-abs(proj))
  B <- sapply(res$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), sweep(W_rot[, ord], 2L, proj[ord], "*"), tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - res$beta)), 1e-10 * sqrt(sum(res$beta^2)))
}))

test_that("rotate is no longer an argument", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  expect_error(fit(p$s, p$data$y, rotate = "words"), "unused argument", fixed = TRUE)
}))

test_that("a formula with ssd_gradients keeps the standard fit; profiles and factors sum to beta", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  plain <- fit(p$s, y ~ cov, data = p$data)
  for (g in c("profiles", "factors")) {
    res <- fit(p$s, y ~ cov, data = p$data, ssd_gradients = 3, gradients = g)
    expect_identical(res$beta, plain$beta)
    expect_identical(res$stats$pvalue, plain$stats$pvalue)
    expect_identical(names(res$units), c("dim-1", "dim-2", "dim-3"))
    B <- sapply(res$units, function(u) u$beta)
    expect_lte(max(abs(rowSums(B) - res$beta)), 1e-10 * sqrt(sum(res$beta^2)))
  }
}))

test_that("fit_args holds Python's keys", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  r <- fit_pls(p$s, "y", data = p$data, k = 1, n_splits = 5)
  expect_identical(names(r$fit_args),
                   c("formula", "k", "k_max", "ssd_gradients", "gradients", "n_splits", "random_state", "test"))
  expect_null(r$fit_args$formula)
  expect_s3_class(r, c("ssd_pls", "ssd_result"))
  expect_identical(r$texts[[1]]$keep, p$s$keep)
}))

test_that("gradients = 'components' with ssd_gradients = 1 fits and has no units", with_empty_cache({
  skip_if_not_installed("plskit")
  p <- pls_text()
  res <- fit(p$s, "y", data = p$data, ssd_gradients = 1, gradients = "components")
  expect_null(res$units)
}))
