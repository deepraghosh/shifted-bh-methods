# Two-sided regression variable selection in the Stanford HIVDB PI data.

fast_BH <- function(pvalue, alpha) {
  d <- length(pvalue)
  zero <- which(pvalue == 0)

  if (length(zero) > 0) {
    nz <- setdiff(seq_len(d), zero)
    sorted <- sort(pvalue[nz])
    n0 <- length(zero)

    ok <- which(sorted <= ((seq_along(sorted) + n0) * alpha / d))
    if (!length(ok)) return(zero)

    cutoff <- sorted[max(ok)]
    return(which(pvalue <= cutoff))
  }

  sorted <- sort(pvalue)
  ok <- which(sorted <= seq_len(d) * alpha / d)
  if (!length(ok)) return(NULL)

  cutoff <- sorted[max(ok)]
  which(pvalue <= cutoff)
}

fast_BY <- function(pvalue, alpha) {
  d <- length(pvalue)

  c_by <- log(d) - digamma(1) + 1 / (2 * d)
  cutoff_scale <- alpha / (c_by * d)

  o <- order(pvalue)
  sorted <- pvalue[o]

  pass <- sorted <= seq_len(d) * cutoff_scale
  r <- max(which(pass), 0)

  if (r == 0) {
    return(NULL)
  }

  threshold <- sorted[r]
  which(pvalue <= threshold)
}

fast_BH2 <- function(pvalue, a1) {
  d <- length(pvalue)

  zero <- which(pvalue == 0)
  n0 <- length(zero)

  if (n0 > 0) {
    nonzero <- pvalue[-zero]
    sorted <- sort(nonzero)

    crit <- (seq_along(sorted) + n0) * a1
    ok <- which(sorted <= crit)

    if (!length(ok)) {
      return(zero)
    }

    cutoff <- sorted[max(ok)]
    return(which(pvalue <= cutoff))
  }

  sorted <- sort(pvalue)

  crit <- seq_len(d) * a1
  ok <- which(sorted <= crit)

  if (!length(ok)) {
    return(NULL)
  }

  cutoff <- sorted[max(ok)]
  which(pvalue <= cutoff)
}

### =====================================
#### Necessary functions for calculating pvalues and thresholds ####
### =====================================

prepare_VS <- function(X) {
  n <- nrow(X)
  p <- ncol(X)
  S <- crossprod(X)

  # Faster than inv(S) for positive definite S
  invS <- chol2inv(chol(S))

  list(
    X = X,
    n = n,
    p = p,
    df = n - p,
    S = S,
    invS = invS,
    a_ii = diag(invS),
    diagS = diag(S)
  )
}

VS_GSBH_fast <- function(X, y, tau, cache = NULL) {
  if (is.null(cache)) cache <- prepare_VS(X)

  n <- cache$n
  p <- cache$p
  df <- cache$df
  S <- cache$S
  invS <- cache$invS
  a_ii <- cache$a_ii

  Xty <- crossprod(cache$X, y)
  beta_hat <- invS %*% Xty

  sigma_hat <- as.numeric(
    (sum(y^2) - crossprod(beta_hat, S %*% beta_hat)) / df
  )

  T2 <- as.numeric(beta_hat)^2 / (a_ii * sigma_hat)
  w1 <- 1 / a_ii

  list(
    P  = pf(T2,      df1 = 1, df2 = df, lower.tail = FALSE),
    P1 = pf(T2 / w1, df1 = 1, df2 = df, lower.tail = FALSE),
    P2 = pf(T2 / tau, df1 = 1, df2 = df, lower.tail = FALSE)
  )
}

a1_SBH1_VS_fast <- function(alpha, X, cache = NULL, tol = 1e-6) {
  if (is.null(cache)) cache <- prepare_VS(X)

  p <- cache$p
  df <- cache$df
  wi <- 1 / cache$a_ii
  tau <- sort(wi)

  qcrit <- qf(alpha / p, df1 = 1, df2 = df, lower.tail = FALSE)

  y_fun <- function(s) {
    sum(pf((wi / s) * qcrit, df1 = 1, df2 = df, lower.tail = FALSE))
  }

  # Find largest r such that y_fun(tau[r]) <= alpha
  lo <- 1L
  hi <- p

  while (lo < hi) {
    mid <- ceiling((lo + hi) / 2)

    if (y_fun(tau[mid]) <= alpha) {
      lo <- mid
    } else {
      hi <- mid - 1L
    }
  }

  r <- lo

  if (r == p) {
    s_star <- tau[p]
  } else {
    s_star <- uniroot(
      function(s) y_fun(s) - alpha,
      interval = c(tau[r], tau[r + 1]),
      tol = tol
    )$root
  }

  pf((1 / s_star) * qcrit, df1 = 1, df2 = df, lower.tail = FALSE)
}

a1_GSBH_VS_fast <- function(tau, alpha, X, cache = NULL, err = 1e-6) {
  if (is.null(cache)) cache <- prepare_VS(X)

  d <- cache$p
  df <- cache$df

  w1 <- 1 / (cache$diagS * cache$a_ii)

  if (tau <= min(w1)) {
    return(
      pf(
        qf(alpha / d, df1 = 1, df2 = df, lower.tail = FALSE) / tau,
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      )
    )
  }

  high_idx <- tau > w1
  low_count <- sum(!high_idx)

  w_high <- w1[high_idx]
  tau_over_w_high <- tau / w_high

  upp_bd_fun <- function(x) {
    total <- 0

    if (length(w_high) > 0) {
      inner <- pf(
        tau_over_w_high * qf(d * x, df1 = 1, df2 = df, lower.tail = FALSE),
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      ) / d

      total <- total + sum(
        pf(
          w_high * qf(inner, df1 = 1, df2 = df, lower.tail = FALSE),
          df1 = 1,
          df2 = df,
          lower.tail = FALSE
        )
      )
    }

    if (low_count > 0) {
      total <- total + low_count * pf(
        tau * qf(x, df1 = 1, df2 = df, lower.tail = FALSE),
        df1 = 1,
        df2 = df,
        lower.tail = FALSE
      )
    }

    total
  }

  f <- function(x) upp_bd_fun(x) - alpha

  j <- 5
  while (f(10^(-j)) > 0) {
    j <- j + 1
  }

  lower <- 10^(-j)
  upper <- 10^(-j + 1)

  uniroot(f, interval = c(lower, upper), tol = err)$root
}

drugs <- c("APV", "ATV", "IDV", "LPV", "NFV", "RTV", "SQV")

read_pi_data <- function(path) {
  input <- read.table(path, fill = TRUE, header = TRUE,
                      na.strings = c("NA", ""), stringsAsFactors = FALSE)
  start <- match("P1", names(input))
  if (is.na(start) || !all(drugs %in% names(input))) {
    stop("PI_DATA must contain columns APV, ATV, IDV, LPV, NFV, RTV, SQV, and P1.")
  }

  genotypes <- as.matrix(input[, seq.int(start, ncol(input)), drop = FALSE])
  valid_cells <- !is.na(genotypes) & grepl("^(\\.|-|[A-Zid]+)$", genotypes)
  valid_rows <- rowSums(valid_cells) == ncol(genotypes)
  genotypes <- genotypes[valid_rows, , drop = FALSE]

  # One binary feature per position and symbol present in the genotype.
  design <- do.call(cbind, lapply(c(LETTERS, "i", "d"), function(symbol) {
    present <- matrix(as.numeric(grepl(symbol, genotypes, fixed = TRUE)),
                      nrow = nrow(genotypes), dimnames = dimnames(genotypes))
    colnames(present) <- paste(colnames(genotypes), symbol, sep = ".")
    present
  }))
  list(design = design[, colSums(design) != 0, drop = FALSE],
       outcomes = input[valid_rows, drugs, drop = FALSE])
}

read_tsm_positions <- function(path) {
  panel <- read.delim(path, header = FALSE, stringsAsFactors = FALSE)
  if (ncol(panel) != 2L || !is.numeric(panel[[1L]]) ||
      any(!is.finite(panel[[1L]]))) {
    stop("The treatment-selected mutation panel must have two tab-delimited ",
         "columns, with protease positions in the first column.")
  }
  unique(panel[[1L]])
}

analyze_drug <- function(drug, input, tsm_positions, alpha) {
  raw_outcome <- input$outcomes[[drug]]
  observed <- !is.na(raw_outcome)
  # SQV can remain a character column after filtering the raw genotype rows.
  outcome <- suppressWarnings(as.numeric(raw_outcome[observed]))
  if (any(!is.finite(outcome) | outcome <= 0)) {
    stop("Nonmissing resistance measurements for ", drug,
         " must be finite positive numbers before the log transform.")
  }
  y <- log(outcome)

  # Start every drug from the same master design.
  design <- input$design[observed, , drop = FALSE]
  design <- design[, colSums(design) >= 3, drop = FALSE]
  keep <- colSums(abs(cor(design) - 1) < 1e-4) == 1
  design <- design[, keep, drop = FALSE]
  gram <- crossprod(design)
  inverse_gram <- chol2inv(chol(gram))
  wi <- 1 / (diag(gram) * diag(inverse_gram))

  # Archive convention for the real-data SBH2 comparison.
  # This raw-design inverse Gram is not a correlation matrix.
  tau_sbh2 <- min(eigen(cov2cor(inverse_gram), symmetric = TRUE, only.values = TRUE)$values)
  common_shifts <- c(
    SBH2 = tau_sbh2, M1 = min(wi), M2 = max(wi), M3 = median(wi),
    M4 = mean(wi), M5 = exp(mean(log(wi))), M6 = 1 / mean(1 / wi)
  )

  scaled <- sweep(design, 2L, sqrt(diag(gram)), "/")
  cache <- prepare_VS(scaled)
  unshifted_and_sbh1 <- VS_GSBH_fast(scaled, y, tau = 1, cache = cache)
  selected <- c(
    list(SBH1 = fast_BH2(unshifted_and_sbh1$P1,
                         a1_SBH1_VS_fast(alpha, scaled, cache))),
    lapply(common_shifts, function(tau) {
      shifted <- VS_GSBH_fast(scaled, y, tau, cache)$P2
      fast_BH2(shifted, a1_GSBH_VS_fast(tau, alpha, scaled, cache))
    }),
    list(
      BH = fast_BH(unshifted_and_sbh1$P, alpha),
      BY = fast_BY(unshifted_and_sbh1$P, alpha),
      dBH = dbh::dBH_lm(y = y, X = scaled, side = "two", alpha = alpha,
                       intercept = TRUE, gamma = 1, niter = 1, avals_type = "BH")$rejs,
      dBY = dbh::dBH_lm(y = y, X = scaled, side = "two", alpha = alpha,
                       intercept = TRUE, gamma = NULL, niter = 1, avals_type = "BH")$rejs
    )
  )

  feature_positions <- as.integer(sub("^P([0-9]+)\\..*$", "\\1", colnames(design)))
  called_positions <- lapply(selected, function(indices) unique(feature_positions[indices]))
  on_panel <- vapply(called_positions, function(positions) {
    sum(positions %in% tsm_positions)
  }, integer(1L))
  off_panel <- lengths(called_positions) - on_panel
  data.frame(
    drug = drug, alpha = alpha, n = nrow(design), p = ncol(design),
    method = names(selected), selected_features = unname(lengths(selected)),
    on_panel = unname(on_panel), off_panel = unname(off_panel)
  )
}

plot_counts <- function(counts, path) {
  pdf(path, width = 8, height = 7, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  par(mar = c(6, 7, 5, 2))
  for (drug in drugs) {
    result <- counts[counts$drug == drug, ]
    bars <- rbind(result$on_panel, result$off_panel)
    colors <- c("navy", "orange")
    barplot(bars, names.arg = result$method, horiz = TRUE, las = 1,
            col = colors, xlim = c(0, max(1, colSums(bars))),
            main = paste("Resistance to", drug), xlab = "Selected protease positions")
    legend("top", inset = c(0, -0.085), xpd = NA, bty = "n", horiz = TRUE,
           legend = c("On TSM panel", "Off TSM panel"), fill = colors)
    mtext(sprintf("n = %d, p = %d, alpha = %.2f", result$n[1L], result$p[1L],
                  result$alpha[1L]), side = 1, line = 4.1)
  }
}

main <- function(args) {
  if (length(args) != 4L) {
    stop("Usage: Rscript real_data.R <0.01|0.05> <PI_DATA.txt> ",
         "<PI_NP_TSM.tsv> <output-directory>", call. = FALSE)
  }
  alpha <- suppressWarnings(as.numeric(args[1L]))
  if (is.na(alpha) || !(alpha %in% c(0.01, 0.05))) {
    stop("alpha must be 0.01 or 0.05.", call. = FALSE)
  }
  if (!all(file.exists(args[2:3]))) {
    stop("Both HIVDB data files must exist at the supplied local paths.",
         call. = FALSE)
  }
  if (!requireNamespace("dbh", quietly = TRUE)) {
    stop("Install the dbh R package before running this analysis.", call. = FALSE)
  }

  input <- read_pi_data(args[2L])
  tsm_positions <- read_tsm_positions(args[3L])
  counts <- do.call(rbind, lapply(drugs, analyze_drug, input = input,
                                tsm_positions = tsm_positions, alpha = alpha))
  dir.create(args[4L], recursive = TRUE, showWarnings = FALSE)
  filename <- file.path(args[4L], sprintf("pi_resistance_alpha_%.2f", alpha))
  write.csv(counts, paste0(filename, ".csv"), row.names = FALSE)
  plot_counts(counts, paste0(filename, ".pdf"))
}

main(commandArgs(trailingOnly = TRUE))
