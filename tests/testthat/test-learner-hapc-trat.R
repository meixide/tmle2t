## learner_hapc_trat now calls hapc::cv.hapc.treat(); it must give exactly what the 1.0.1
## implementation (inside tmle2t, using hapc internals) gave.

test_that("learner_hapc_trat = version 1.0.1 (bit for bit)", {
  skip_if_not_installed("hapc", "2.7.1.9000")
  skip_if_not_installed("glmnet")
  skip_if_not(exists(".hapc_kernel_basis", asNamespace("hapc")), "hapc internals not available")
  e <- new.env(parent = asNamespace("tmle2t"))
  sys.source(test_path("fixtures", "learner_hapc_trat_v1.R"), envir = e)
  set.seed(7); n <- 400
  X <- data.frame(ldl = rnorm(n, 140, 20), edad = runif(n, 40, 55), sexo = rbinom(n, 1, .5),
                  A1 = rbinom(n, 1, .05))
  Y <- rbinom(n, 1, plogis(-1 + .02 * (X$ldl - 140) + .8 * X$A1 + .3 * X$sexo))
  nu <- list(transform(X, A1 = 1), transform(X, A1 = 0))
  for (lin in list(NULL, "ldl")) {
    reset_fit_log()
    a <- e$learner_hapc_trat_v1(X, Y, nu, lineal = lin, etiqueta = "v1")
    b <- learner_hapc_trat(X, Y, nu, lineal = lin, etiqueta = "nuevo")
    expect_identical(a, b)
    c <- learner_hapc_treat(X, Y, nu, linear = lin, label = "en")
    expect_identical(a, c)
    lg <- fit_log()
    expect_identical(lg$lambda[1], lg$lambda[2])
    expect_identical(lg$position[1], lg$position[2])
    expect_identical(lg$pen_treat[2], 0)
  }
})
