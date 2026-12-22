clock_panel <- function(n = 450L) {
  set.seed(1011)
  b <- data.frame(id = seq_len(n), visita = 1L, age = runif(n, 40, 55),
                  group = rbinom(n, 1, .5), AgeAccelGrim = rnorm(n, 0, 3),
                  DunedinPAC = rnorm(n, 1, .1))
  b$plaque <- rbinom(n, 1, plogis(-.6 + .6*b$group + .08*(b$age-48)))
  f <- transform(b, visita = 3L, AgeAccelGrim = .7*AgeAccelGrim + plaque + rnorm(n),
                 DunedinPAC = .5 + .5*DunedinPAC + .02*plaque + rnorm(n, 0, .05))
  f[c("age", "group", "plaque")] <- NA
  f$AgeAccelGrim[seq(1, n, by = 7L)] <- NA_real_
  rbind(b, f)
}

test_that("the long-data wrapper matches the paired IPSI interval in clock units", {
  x <- clock_panel()
  b <- x[x$visita == 1, ]
  f <- x[x$visita == 3, ]
  w <- c("age", "group")
  for (clock in c("AgeAccelGrim", "DunedinPAC")) {
    y <- f[[clock]]
    lim <- range(y, na.rm = TRUE)
    d <- data.frame(b[w], baseline = b[[clock]], A1 = b$plaque,
                    C2 = as.integer(!is.na(y)), Y = (y - lim[1])/diff(lim))
    folds <- make_folds(d, 5L, 41L, interaction(d$C2, d$A1 == 0L, drop = TRUE))
    fit <- ipsi_odds(d, W = c(w, "baseline"), one_time = TRUE, censoring = "after",
                     learner = learner_glm, deltas = c(.8, 1), folds = folds)
    diff_mean <- diff(lim) * (fit$summary$psi[1] - fit$summary$psi[2])
    paired <- fit$by_delta[[1]]$ic - fit$by_delta[[2]]$ic
    width <- qnorm(.975) * diff(lim) * sd(paired)/sqrt(nrow(b))
    result <- placa_reloj(x, tolower(clock), "plaque", w)
    expect_named(result, c("estimate", "lower95", "upper95"))
    expect_equal(nrow(result), 1L)
    expect_equal(unname(unlist(result)), diff_mean + c(0, -width, width))
    expect_equal(placa_reloj(x, clock, "plaque", c(w, clock)), result)
  }
})

test_that("visit linkage ignores row order, unused visits and missing follow-up scans", {
  x <- clock_panel()
  run <- function(z, ...) placa_reloj(z, "ageaccelgrim", "plaque", c("age", "group"), ...)
  ref <- run(x)
  extra <- transform(x, visita = visita + 1L, plaque = 2L, AgeAccelGrim = -999)
  z <- rbind(x, extra)
  z <- z[!is.na(z$AgeAccelGrim), ]
  z$visita <- factor(paste0("V", z$visita))
  z$plaque <- factor(z$plaque)
  names(z)[1:2] <- c("SEQN", "visit")
  expect_equal(run(z[sample(nrow(z)), ]), ref)
  names(z)[1:2] <- c("person", "time")
  expect_equal(run(z, id = "person", visita = "time"), ref)
  expect_equal(unname(unlist(run(x, delta = 1))), rep(0, 3))
  expect_message(run(x, diagnostico = TRUE), "ESS")
  expect_equal(run(transform(x, AgeAccelGrim = 5 + 2*AgeAccelGrim)), 2 * ref)
  x$AgeAccelGrim[x$visita == 1 & x$id <= 20] <- NA
  expect_equal(suppressMessages(run(x)), run(x[x$id > 20, ]))
})

test_that("clock names and input errors are handled explicitly", {
  d <- clock_panel()
  f <- function(x, Y = "Dunedinpac", W = "age", ...) placa_reloj(x, Y, "plaque", W, ...)
  ref <- f(d)
  names(d)[names(d) == "DunedinPAC"] <- "DunedinPACE"
  expect_message(out <- f(d), "DunedinPACE")
  expect_equal(out, ref)
  expect_error(f(d, "DNAmGrimAge"), "Usa Y")
  expect_error(f(d, delta = 0), "delta")
  expect_error(f(d, delta = c(1, 2)), "delta")
  expect_error(f(rbind(d, d[1, ]), "AgeAccelGrim"), "identificadores")
  expect_error(f(d, "AgeAccelGrim", W = "plaque"), "Separa")
  expect_error(f(transform(d, plaque = 2), "AgeAccelGrim"), "Codifica")
  expect_error(f(transform(d, plaque = 0), "AgeAccelGrim"), "Pocos")
  expect_error(f(d[d$visita == 1, ], "AgeAccelGrim"), "V1 y V3")
  expect_error(f(transform(d, AgeAccelGrim = 0), "AgeAccelGrim"), "constante")
})
