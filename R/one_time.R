## Single decision. C2 may precede the exposure (both observations at follow-up)
## or follow it (exposure known at entry). No artificial intermediate visit.
.point_data <- function(data, W, deltas, ref, learner, cv, folds, seed, c_min,
                        censoring, support_only, features = NULL) {
  stopifnot(is.data.frame(data), nrow(data) >= 2L, is.character(W), length(W) > 0L,
            !anyDuplicated(W), !any(W %in% c("A1", "C2", "Y")), all(c(W, "A1") %in% names(data)),
            is.numeric(deltas), all(is.finite(deltas)), !anyDuplicated(deltas), ref %in% deltas,
            length(c_min) == 1L, c_min > 0, c_min <= 1, is.logical(support_only),
            length(support_only) == 1L, !is.na(support_only))
  n <- nrow(data)
  ids <- seq_len(n)
  w <- as.data.frame(data[, W, drop = FALSE])
  if (anyNA(w) || any(!is.finite(data.matrix(w)))) stop("W must be complete and finite")
  c2 <- if ("C2" %in% names(data)) data[["C2"]] else rep(1L, n)
  stopifnot(is.numeric(c2) || is.logical(c2), all(c2 %in% 0:1), sum(c2) >= 2L)
  obs <- which(c2 == 1)
  before <- censoring == "before"
  at <- if (before) obs else ids
  a <- data[["A1"]][at]
  stopifnot(is.numeric(a) || is.logical(a), all(is.finite(a)))
  y <- NULL
  if (!support_only) {
    y <- data[["Y"]][obs]
    if (length(y) != length(obs) || !is.numeric(y) && !is.logical(y) ||
        any(!is.finite(y)) || any(y < 0 | y > 1))
      stop("Provide Y in [0,1] for C2 = 1 or use support_only = TRUE")
  }
  if (is.null(folds)) {
    stopifnot(length(cv) == 1L, is.finite(cv), cv >= 1L, cv <= n, cv == as.integer(cv))
    strata <- interaction(c2, data[["A1"]] %in% 1 & ids %in% at, drop = TRUE)
    folds <- make_folds(data, cv, seed, strata)
  }
  stopifnot(is.numeric(folds), length(folds) == n, all(is.finite(folds)),
            all(folds %in% ids), length(unique(folds)) == max(folds))
  if (max(folds) > 1L && length(unique(folds[obs])) < 2L)
    stop("Each training sample needs observed records")
  fit <- .ajustador(learner, folds, prep = features)
  pred <- function(models, id) {
    p <- .oof(models, folds, id)
    if (any(!is.finite(p) | p < 0 | p > 1)) stop("Invalid learner predictions")
    p
  }
  h <- w[at, , drop = FALSE]
  h$A1 <- as.numeric(a)
  xc <- if (before) w else h
  pi <- if (length(obs) == n) rep(1, n) else
    pred(fit(xc, as.numeric(c2), list(xc), "C2", ids, ids)[[1]], ids)
  list(w = w, h = h, y = as.numeric(y), ids = ids, obs = obs, at = at,
       rows = match(obs, at), before = before, folds = folds, fit = fit, pred = pred,
       ipcw = as.numeric(c2) / pmax(c_min, pi), min_c = min(pi), trunc_c = mean(pi < c_min))
}

.point_summary <- function(x, results, deltas, ref, support_only) {
  names(results) <- paste0("delta", deltas)
  nat <- results[[match(ref, deltas)]]
  z <- stats::qnorm(.975)
  se <- function(v) stats::sd(v) / sqrt(length(v))
  tab <- do.call(rbind, lapply(seq_along(deltas), function(j) {
    r <- results[[j]]
    s <- data.frame(delta = deltas[j], max_weight = max(r$weight),
                    n_eff = sum(r$weight)^2 / sum(r$weight^2), min_c = x$min_c,
                    trunc_c = x$trunc_c, mean_r = mean(r$ratio), max_r = max(r$ratio))
    if (!is.null(r$probability)) {
      s$probability <- r$probability
      s$prob_change <- r$probability - nat$probability
    } else {
      s$shifted <- r$shifted
      s$mean_shift <- r$mean_shift
    }
    if (support_only) return(s)
    dif <- r$psi - nat$psi
    sdif <- se(r$ic - nat$ic)
    s <- cbind(s, psi = r$psi, se = se(r$ic), plugin = r$plugin,
               lower95 = r$psi - z * se(r$ic), upper95 = r$psi + z * se(r$ic),
               diff_natural = dif, se_diff = sdif, diff_lower95 = dif - z * sdif,
               diff_upper95 = dif + z * sdif)
    if (!is.null(r$treated)) {
      dt <- r$treated - nat$treated
      tau <- st <- NA_real_
      if (abs(dt) > sqrt(.Machine$double.eps)) {
        tau <- dif / dt
        st <- se((r$ic - nat$ic - tau * (r$ic_treated - nat$ic_treated)) / dt)
      }
      s <- cbind(s, treated = r$treated, diff_treated = dt,
                 se_diff_treated = se(r$ic_treated - nat$ic_treated),
                 tau = tau, se_tau = st, tau_lower95 = tau - z * st, tau_upper95 = tau + z * st)
    }
    s
  }))
  list(summary = tab, by_delta = results, folds = x$folds)
}

.point_ipsi <- function(x, deltas, eligible, per_treated, support_only) {
  n <- length(x$ids)
  if (is.null(eligible)) eligible <- rep(TRUE, n)
  stopifnot(is.numeric(eligible) || is.logical(eligible), length(eligible) == n,
            all(eligible %in% 0:1), all(deltas > 0),
            all(x$h$A1 %in% 0:1))
  fit <- x$fit
  g <- x$pred(fit(x$w[x$at, , drop = FALSE], x$h$A1, list(x$w), "A1", x$at, x$ids)[[1]], x$ids)
  a <- numeric(n)
  a[x$at] <- x$h$A1
  # The exposure score is observed for everyone only under post-exposure censoring.
  inv_a <- if (x$before) x$ipcw else rep(1, n)
  if (!support_only) {
    q <- fit(x$h[x$rows, , drop = FALSE], x$y,
             list(transform(x$w, A1 = 0), transform(x$w, A1 = 1)), "Q", x$obs, x$ids)
    m0 <- x$pred(q[[1]], x$ids)
    m1 <- x$pred(q[[2]], x$ids)
    resid <- numeric(n)
    resid[x$obs] <- x$y - (m0 + a * (m1 - m0))[x$obs]
  }
  results <- lapply(deltas, function(delta) {
    d <- ifelse(eligible, delta, 1)
    den <- (1 - g) + d * g
    prob <- d * g / den
    ratio <- ifelse(a == 1, d, 1) / den
    r <- list(probability = mean(prob), ratio = ratio[x$at], weight = ratio * x$ipcw)
    if (support_only) return(r)
    # Influence of the unknown propensity through the policy q_delta(g).
    score <- inv_a * (d / den) * ((a - g) / den)
    plugin <- m0 + prob * (m1 - m0)
    phi <- plugin + score * (m1 - m0) + r$weight * resid
    if (per_treated) {
      r$treated <- mean(prob + score)
      r$ic_treated <- prob + score - r$treated
    }
    c(r, list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(plugin)))
  })
  .point_summary(x, results, deltas, 1, support_only)
}

.point_mtp <- function(x, deltas, shift, support_only) {
  fit <- x$fit
  h <- x$h
  shifted <- lapply(deltas, function(delta) {
    a <- shift(h$A1, h, delta)
    if (!is.numeric(a) || length(a) != nrow(h) || any(!is.finite(a)) ||
        (delta == 0 && any(a != h$A1))) stop("Invalid shift or non-identity at delta = 0")
    out <- h
    out$A1 <- a
    out
  })
  if (!support_only) {
    q <- fit(h[x$rows, , drop = FALSE], x$y, shifted, "Q", x$obs, x$at)
    m <- x$pred(q[[match(0, deltas)]], x$at)
    resid <- numeric(length(x$ids))
    resid[x$obs] <- x$y - m[x$rows]
  }
  results <- lapply(seq_along(deltas), function(j) {
    delta <- deltas[j]
    change <- shifted[[j]]$A1 - h$A1
    ratio <- rep(1, nrow(h))
    if (any(change != 0)) {
      classifier <- fit(rbind(h, shifted[[j]]), rep(0:1, each = nrow(h)), list(h),
                        paste0("r_d", delta), rep(x$at, 2), x$at, delta)
      p <- x$pred(classifier[[1]], x$at)
      p <- pmax(1e-6, pmin(1 - 1e-6, p))
      ratio <- p / (1 - p)
    }
    weight <- x$ipcw
    weight[x$at] <- weight[x$at] * ratio
    r <- list(shifted = mean(change != 0), mean_shift = mean(change), ratio = ratio, weight = weight)
    if (support_only) return(r)
    md <- x$pred(q[[j]], x$at)
    if (x$before && length(x$obs) < length(x$ids)) {
      # Integrate over missing A. Column k of Q^d and its regression both exclude fold k.
      nested <- fit(x$w[x$obs, , drop = FALSE], q[[j]], list(x$w),
                    paste0("QW_d", delta), x$obs, x$ids)
      plug <- x$pred(nested[[1]], x$ids)
      phi <- plug + weight * resid
      phi[x$obs] <- phi[x$obs] + x$ipcw[x$obs] * (md - plug[x$obs])
    } else {
      plug <- md
      phi <- md + weight * resid
    }
    c(r, list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(plug)))
  })
  .point_summary(x, results, deltas, 0, support_only)
}
