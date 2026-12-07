# fit_regression(ssd_gradients = N): N rotated parts of the model's own beta
# (spec 03 "Gradients (ssd_gradients)"), after Python's
# test_fit_regression_gradients.py.

test_that("ssd_gradients = 1 is the standard fit", with_empty_cache({
  r <- regression_text()
  one <- fit_regression(r$s, "y", data = r$data, fixed_k = 10)
  expect_null(one$units)
  expect_null(one$pls_info)
  expect_identical(one$fit_info$ssd_gradients, 1L)
  expect_true(is.na(one$fit_info$rotate))
  expect_identical(one$fit_args$ssd_gradients, 1)
}))

test_that("ssd_gradients = 3 keeps the standard fit; the units match plskit and sum to beta",
          with_empty_cache({
  skip_if_not_installed("plskit")
  r <- regression_text()
  one <- fit_regression(r$s, "y", data = r$data, fixed_k = 10)
  three <- fit_regression(r$s, "y", data = r$data, fixed_k = 10, ssd_gradients = 3)
  expect_identical(three$beta, one$beta)
  expect_identical(three$stats, one$stats)
  expect_identical(three$test, one$test)
  expect_identical(three$y_hat, one$y_hat)
  expect_identical(c(three$fit_info$ssd_gradients, three$fit_info$rotate), c("3", "docs"))
  expect_identical(names(three$units), c("dim-1", "dim-2", "dim-3"))
  expect_identical(three$pls_info$ssd_gradients, 3L)
  expect_true(is.na(three$pls_info$random_state))

  comps <- three$texts[[1]]$pca_components
  st <- .standardize(three$texts[[1]]$x)
  f <- plskit::factors(drop(crossprod(comps, three$pca_weights)), st$x %*% crossprod(comps), 3L,
                       pre_standardized = TRUE)
  f <- plskit::rotate(f, L = st$x %*% f$W)
  B <- sapply(three$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), f$F, tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - three$beta)), 1e-10 * sqrt(sum(three$beta^2)))
}))

test_that("gradients = \"factors\" gives plskit::factors() unrotated", with_empty_cache({
  skip_if_not_installed("plskit")
  r <- regression_text()
  res <- fit_regression(r$s, "y", data = r$data, fixed_k = 6, ssd_gradients = 3, gradients = "factors")
  expect_true(is.na(res$fit_info$rotate))
  expect_true(is.na(res$pls_info$rotate))
  expect_identical(res$fit_args$gradients, "factors")
  comps <- res$texts[[1]]$pca_components
  st <- .standardize(res$texts[[1]]$x)
  f <- plskit::factors(drop(crossprod(comps, res$pca_weights)), st$x %*% crossprod(comps), 3L,
                       pre_standardized = TRUE)
  B <- sapply(res$units, function(u) u$beta)
  expect_equal(unname(B * st$scale), f$F, tolerance = 1e-10)
  expect_lte(max(abs(rowSums(B) - res$beta)), 1e-10 * sqrt(sum(res$beta^2)))
}))

test_that("gradients with a formula or binomial() leave the standard fit", with_empty_cache({
  skip_if_not_installed("plskit")
  r <- regression_text()
  for (a in list(list(y ~ cov), list(yb ~ cov, family = binomial()))) {
    plain <- do.call(fit_regression, c(list(r$s), a, list(data = r$data, fixed_k = 6)))
    res <- do.call(fit_regression, c(list(r$s), a, list(data = r$data, fixed_k = 6, ssd_gradients = 2)))
    expect_identical(names(res$units), c("dim-1", "dim-2"))
    expect_identical(res$stats$pvalue, plain$stats$pvalue)
    expect_identical(res$beta, plain$beta)
  }
}))

test_that("ssd_gradients guards raise with Python's messages", with_empty_cache({
  skip_if_not_installed("plskit")
  r <- regression_text()
  expect_error(fit_regression(r$s, "y", data = r$data, fixed_k = 4, ssd_gradients = 5),
               "ssd_gradients=5 is more than the K=4 PCA components of the fit; use ssd_gradients <= K.", fixed = TRUE)
  expect_error(fit_regression(r$s, "y", data = r$data, fixed_k = 4, ssd_gradients = 0), "whole number >= 1",
               fixed = TRUE)
  expect_error(fit_regression(r$s, "y", data = r$data, fixed_k = 4, ssd_gradients = 1.5), "whole number >= 1",
               fixed = TRUE)
  for (f in list(y ~ group * ssd(), y ~ cov:ssd())) {
    expect_error(fit_regression(r$s, f, data = r$data, fixed_k = 4, ssd_gradients = 2),
                 "needs the text as one plain ssd() term", fixed = TRUE)
  }
  expect_error(fit_regression(list(a = r$s, b = r$s), y ~ ssd(a) + ssd(b), data = r$data, fixed_k = 4,
                              ssd_gradients = 2),
               "needs the text as one plain ssd() term, but the formula is 'y ~ ssd(a) + ssd(b)'", fixed = TRUE)
  expect_error(fit_regression(r$s, "y", data = r$data, fixed_k = 4, ssd_gradients = 2, gradients = "rotated"),
               "gradients must be 'profiles' or 'factors'", fixed = TRUE)
}))

test_that("a zero block is plskit's error", {
  skip_if_not_installed("plskit")
  set.seed(0)
  x <- matrix(rnorm(120), 30, 4)
  p <- list(components = t(svd(.standardize(x)$x)$v[, 1:3]), x = x, x_scale = .standardize(x)$scale)
  ys <- drop(.standardize(rnorm(30))$x)
  expect_error(.regression_gradients(p, c(1, 0, 0), ys, 3, "profiles"), class = "plskit_error")
})

test_that("the split follows the K components", with_empty_cache({
  skip_if_not_installed("plskit")
  r <- regression_text()
  for (a in list(c(3L, 3L), c(6L, 3L), c(6L, 6L), c(9L, 2L))) {
    K <- a[1L]
    n <- a[2L]
    res <- fit_regression(r$s, "y", data = r$data, fixed_k = K)
    comps <- res$texts[[1]]$pca_components
    xs <- .standardize(res$texts[[1]]$x)$x
    w <- res$pca_weights
    f <- plskit::factors(drop(crossprod(comps, w)), xs %*% crossprod(comps), n, pre_standardized = TRUE)
    b <- comps %*% f$F
    block <- max.col(abs(b), ties.method = "first")
    expect_true(all(diff(block) >= 0) && block[K] == n)
    expect_equal(rowSums(abs(b)), abs(w), tolerance = 1e-10)
    expect_equal(b[cbind(seq_len(K), block)], w, tolerance = 1e-10)
  }
}))

test_that("a cut on the K-th component splits below the embedding dimension", {
  skip_if_not_installed("plskit")
  set.seed(0)
  x <- matrix(rnorm(120), 30, 4)
  st <- .standardize(x)
  p <- list(components = t(svd(st$x)$v[, 1:3]), x = x, x_scale = st$scale)
  ys <- drop(.standardize(rnorm(30))$x)
  out <- .regression_gradients(p, c(1, 1, 3), ys, 2, "profiles")
  B <- sapply(out$units, function(u) u$beta)
  expect_equal(unname(rowSums(B * st$scale)), drop(crossprod(p$components, c(1, 1, 3))), tolerance = 1e-10)
})

test_that("a component beyond the rank is plskit's error", {
  skip_if_not_installed("plskit")
  set.seed(0)
  x <- matrix(rnorm(60), 30, 2) %*% matrix(rnorm(8), 2, 4)
  st <- .standardize(x)
  # Rank 2: plskit takes at most rank + 1 parts, the + 1 for beta's part outside the row space.
  p <- list(components = t(svd(st$x)$v), x = x, x_scale = st$scale)
  ys <- drop(.standardize(rnorm(30))$x)
  e <- expect_error(.regression_gradients(p, rep(1, 4), ys, 4, "profiles"), class = "plskit_error")
  expect_identical(e$code, "invalid_argument")
})
