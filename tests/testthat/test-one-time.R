point_sample <- function(n = 600L) {
  set.seed(317)
  W <- rnorm(n)
  A1 <- rbinom(n, 1, plogis(-.6 + W))
  Y <- rbinom(n, 1, plogis(.1 + .6*A1 - W))
  data.frame(W, A1, Y)
}

test_that("complete data IPSI matches the single-visit influence function on both sides of 1", {
  d <- point_sample()
  ds <- c(.25, 1, 4)
  f <- ipsi_odds(d, "W", deltas = ds, learner = learner_glm, one_time = TRUE)
  g <- fitted(glm(A1 ~ W, d, family = binomial()))
  q <- glm(Y ~ W + A1, d, family = binomial())
  m <- function(a) predict(q, transform(d, A1 = a), type = "response")
  for (j in seq_along(ds)) {
    den <- 1 - g + ds[j]*g
    score <- (1 + (ds[j]-1)*d$A1) * (d$Y - fitted(q))/den +
      ds[j]*(d$A1-g)*(m(1)-m(0))/den^2 + (ds[j]*g*m(1) + (1-g)*m(0))/den
    expect_equal(f$summary$psi[j], mean(score))
    expect_equal(f$summary$se_diff[j], sd(score - d$Y)/sqrt(nrow(d)))
    expect_lte(f$summary$max_r[j], max(ds[j], 1/ds[j]))
  }
  expect_equal(f$summary$treated[2], mean(d$A1))
  expect_equal(f$summary$psi[2], mean(d$Y))
  expect_equal(f$summary$diff_natural[2], 0)
  expect_equal(f$summary$se_diff[2], 0)
  expect_true(is.na(f$summary$tau[2]))
  skip <- ipsi_odds(d, "W", elig1 = rep(FALSE, nrow(d)), learner = learner_glm, one_time = TRUE)
  expect_equal(skip$summary$diff_natural, rep(0, 3))
  expect_true(all(is.na(skip$summary$tau)))
})

test_that("support does not depend on Y, and missing visits are not artificial zeroes", {
  d <- point_sample()
  d$C2 <- rbinom(nrow(d), 1, .8)
  d$Y[d$C2 == 0] <- NA
  down <- function(a, h, delta) a * (1 - delta)
  for (order in c("before", "after")) {
    if (order == "before") x <- transform(d, A1 = ifelse(C2 == 0, NA, A1)) else x <- d
    for (binary in c(FALSE, TRUE)) {
      run <- function(z, only) {
        if (binary) ipsi_odds(z, "W", deltas = c(.5, 1, 2), learner = learner_glm, cv = 3,
                              one_time = TRUE, censoring = order, support_only = only)
        else mtp_shift(z, "W", shift = down, deltas = c(.2, 0), learner = learner_glm, cv = 3,
                       one_time = TRUE, censoring = order, support_only = only)
      }
      f <- run(x, FALSE)
      so <- run(x[, c("W", "A1", "C2")], TRUE)
      expect_false("psi" %in% names(so$summary))
      expect_equal(f$summary[, names(so$summary)], so$summary)
      expect_identical(so$folds, f$folds)
      expect_equal(f$summary$diff_natural[2], 0)
      expect_equal(f$summary$se_diff[2], 0)
      expect_equal(f$summary$mean_r[2], 1)
      expect_equal(f$by_delta[[2]]$weight[d$C2 == 0], rep(0, sum(d$C2 == 0)))
      expect_true(all(is.finite(f$summary$psi)))
      expect_equal(f$summary$se_diff[1], sd(f$by_delta[[1]]$ic-f$by_delta[[2]]$ic)/sqrt(nrow(d)))
    }
  }
})

test_that("stacked data, outcome model and nested MTP regression exclude the held-out fold", {
  d <- point_sample()
  d$A1 <- rexp(nrow(d))
  d$C2 <- rbinom(nrow(d), 1, .85)
  d$id <- seq_len(nrow(d))
  folds <- make_folds(d, 3)
  lrn <- function(X, Y, newdata, label) {
    k <- as.integer(sub(".*_f", "", label))
    expect_false(any(folds[X$id] == k))
    lapply(newdata, function(z) rep(mean(Y), nrow(z)))
  }
  f <- mtp_shift(d, c("id", "W"), shift = function(a, h, delta) a*exp(-delta),
                 one_time = TRUE, folds = folds, learner = lrn, censoring = "before")
  expect_equal(f$summary$shifted, c(0, 1, 1))
  expect_equal(f$summary$mean_r, rep(1, 3))
})

test_that("known MTP and complete-case natural mean on the original outcome scale", {
  d <- point_sample()
  d$A1 <- runif(nrow(d))
  d$Y <- .1 + .6*d$A1
  lrn <- function(X, Y, newdata, label) {
    lapply(newdata, function(z) if (label == "Q") .1 + .6*z$A1 else rep(.5, nrow(z)))
  }
  f <- mtp_shift(d, "W", shift = function(a, h, delta) a*(1-delta), deltas = c(0, .4),
                 one_time = TRUE, learner = lrn)
  s <- rescale_summary(f$summary, c(-5, 15))
  expect_equal(s$psi[1], -5+20*mean(d$Y))
  expect_equal(s$diff_natural[2], -20*.6*.4*mean(d$A1))
  expect_equal(s$se_diff[2], 20*.6*.4*sd(d$A1)/sqrt(nrow(d)))
  expect_equal(s$max_weight[1], 1)
})

test_that("invalid inputs cannot silently change the target", {
  d <- point_sample()
  run <- function(x, ...) ipsi_odds(x, "W", one_time = TRUE, learner = learner_glm, ...)
  expect_error(run(d, deltas = c(0, 1)))
  expect_error(run(d, deltas = c(1, 1)))
  expect_error(run(d, deltas = 2))
  expect_error(run(d, L2 = "W"))
  expect_error(run(transform(d, C2 = 0)))
  expect_error(run(transform(d, A1 = 2)))
  expect_error(run(transform(d, Y = -1)))
  expect_error(run(d, cv = 0))
  expect_error(run(d, folds = rep(2L, nrow(d))))
  expect_error(mtp_shift(d, "W", shift = function(a, h, delta) a+1, one_time = TRUE), "identity")
  expect_error(mtp_shift(d, "W", shift = function(a, h, delta) 0, one_time = TRUE), "Invalid shift")
})

test_that("a baseline exposure with missing Y has a fixed-exposure score and IPCW residual", {
  d <- point_sample()
  d$C2 <- rbinom(nrow(d), 1, plogis(1 - d$A1))
  d$Y[d$C2 == 0] <- NA
  fit <- ipsi_odds(d, "W", deltas = c(1, .5), one_time = TRUE, learner = learner_glm,
                   censoring = "after")
  mu <- glm(Y ~ W + A1, d, family = binomial())
  p <- fitted(glm(C2 ~ W + A1, d, family = binomial()))
  g <- fitted(glm(A1 ~ W, d, family = binomial()))
  m <- predict(mu, d, type = "response")
  m0 <- predict(mu, transform(d, A1 = 0), type = "response")
  m1 <- predict(mu, transform(d, A1 = 1), type = "response")
  err <- ifelse(d$C2 == 1, (d$Y-m)/p, 0)
  den <- 1-.5*g
  score <- m0 + (m1-m0)*(.5*g/den + .5*(d$A1-g)/den^2) + (1-.5*d$A1)/den*err
  expect_equal(fit$summary$psi, c(mean(m+err), mean(score)))
  expect_equal(fit$summary$se_diff[2], sd(score-m-err)/sqrt(nrow(d)))
})
