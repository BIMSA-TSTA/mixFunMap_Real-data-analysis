suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
simulation_index <- function(n_time,time_range=c(1,14))
  seq(time_range[1],time_range[2],length.out=as.integer(n_time))
six_names <- c("mixfunmap","ordinary_funmap","minp_gmmat","rr_gwas","parameter_gmmat_minp","gemma_mvlmm")
d_methods <- six_names[c(1,2,5)]
rho_levels <- c(.05,.08,.10,.12,.15)
assert_v3 <- function() {
  ns <- loadNamespace("mixFunMap")
  found <- as.character(getNamespaceVersion(ns))
  required <- "0.1.1"
  if(found!=required)
    stop("This analysis requires mixFunMap (",required,"). Loaded ",found,
         ". See the installation instructions in README.md, then restart R.")
  invisible(found)
}

cell <- function(kind,n=100L,T=10L,snr=4,scenario="QK",rho=0,L=1L,
                 parameter="",percent=0L,varied_factor="effect") {
  key <- paste(kind,scenario,n,T,snr,sep="_")
  name <- paste(key,L,round(100*rho),parameter,percent,sep="_")
  data.table(design=name,kind=kind,n=as.integer(n),T=as.integer(T),snr=as.numeric(snr),
    scenario=scenario,rho=rho,L=as.integer(L),parameter=parameter,percent=as.integer(percent),
    varied_factor=varied_factor,experiment=if(rho==0)"null" else "alternative",
    bank=paste(if(kind%in%c("moderate","joint")) "moderate" else "standard",scenario,n,T,snr,sep="_"))
}

baseline_plan <- function(plate) {
  x <- baseline_cells()
  take <- switch(plate,Figure2=x$varied_factor %in% c("baseline","effect"),
    FigureS1=x$rho==0,FigureS2=x$rho %in% c(0,.12))
  rbindlist(lapply(which(take),function(i)
    cell("baseline",x$n[i],x$T[i],x$snr[i],x$scenario[i],x$rho[i],varied_factor=x$varied_factor[i])))
}

get_cfg <- function() list(mode = "article", simulation_schema = "logistic-v15-p3dwald-relative-qtl-d11m1-neutral-n100-fam5-q010-k050-henderson-fst001-fwer",
    seed = 20260812L, familywise_alpha = 0.05,
    n = 100L, n_time = 10L, time_range = c(1, 14), target_snr = 4,
    reference_effect = 0.12, causal_alignment = "K-neutral",
    m = 500L, m_kinship = 1000L, scenarios = c("none", "Q", "K",
    "QK"), grids = list(n = c(50L, 100L, 200L), n_time = c(6L,
    10L, 14L), snr = c(2, 4, 6), effect = c(0.05,
    0.08, 0.1, 0.12, 0.15
    )), n_rep = list(null = 300L, alternative = 200L), genotype = list(
        n_population = 2L, maf_range = c(0.1,
        0.45), causal_maf_range = c(0.25, 0.35
        ), population_fst = 0.01, target_family_size = 5L, family_icc = 0.15,
        min_group_n = 5L), causal_balance = list(max_abs_cor_q = 0.05,
        max_population_maf_gap = 0.02, reference_quantiles = c(0.1,
        0.9), family_reference_quantiles = NULL,
        k_pc_r2_reference_quantiles = NULL, reference_min_markers = 10L,
        n_k_pc = 5L, max_attempts = 2000L), causal_balance_profiles = list(
        `K-typical` = list(family_reference_quantiles = c(0.1,
        0.9), k_pc_r2_reference_quantiles = c(0.1,
        0.9)), `K-neutral` = list(family_reference_quantiles = c(0.1,
        0.9), k_pc_r2_reference_quantiles = c(0.1,
        0.3))), structure_validation = list(max_q_k_pc_abs_cor = 0.05,
        min_within_family_k_gap = 0.05, max_family_frequency_centering_error = 1e-10,
        preflight_max_scan_q_median_abs_cor = 0.12, preflight_max_scan_q_p90_abs_cor = 0.25,
        preflight_max_population_maf_gap_median = 0.12), theta0 = c(A = 1,
    K = 0.65, T0 = 7), qtl_relative_direction = c(A = 1,
    K = 1, T0 = -1), q_effect_direction = c(A = 0.12, K = 0.03,
    T0 = 0.45), tau2_direction = c(A = 0.01, K = 0.02,
    T0 = 0.24), q_effect = c(A = 0.2320563917280984,
    K = 0.0580140979320246, T0 = 0.870211468980369), tau2 = c(A = 0.026214183952675385,
    K = 0.05242836790535077, T0 = 0.6291404148642092), nuisance_calibration = list(
        resolved = TRUE, target_ratio_q = 0.1,
        target_ratio_k = 0.5, n = 100L, n_time = 10L, snr = 4,
        m_kinship = 1000L, mc_draws = 500L, seed = 20260806L,
        q_effect_scale = 1.93380326440082, tau2_scale = 2.6214183952675385,
        achieved_ratio_q = 0.09999999999298322, achieved_ratio_k = 0.4999999999999361),
    numerical_zero_tau2 = 1e-06, phi = 0.55,
    mixfunmap = list(max_outer = 12L, max_resid_optim = 40L,
        max_outer_snp = 3L, retry_max_outer = 20L, retry_max_resid_optim = 100L,
        retry_max_outer_snp = 6L, tol_theta = 0.05,
        damp_alpha = 0.2, association_test = "wald",
        refresh_p3d_tests = TRUE, solver = "henderson", reml_engine = "henderson"),
    ordinary_funmap = list(maxit = 300L, reltol = 1e-08), minp = list(
        correction = "bonferroni", maxiter = 200L, tol = 1e-05,
        primary_optimizer = "AI", fallback_optimizer = "Brent",
        dispersion_boundary = 1e-10), bootstrap_reps = 2000L,
    min_valid_fraction = 0.95, genomewide_alpha = 0.0001)

design_sad1 <- function(phi,n_time) {
  t <- seq_len(n_time)
  variance <- (1-phi^(2*t))/(1-phi^2)
  sigma <- outer(t,t,function(i,j) variance[pmin(i,j)]*phi^abs(i-j))
  stopifnot(max(abs(sigma-mixFunMap::sad1_base(phi,n_time)))<1e-12)
  sigma
}

make_nested_structure <- function(n,
                                  q = 2L,
                                  target_family_size = 10L) {
  n <- as.integer(n)
  q <- as.integer(q)
  if (q != 2L || n < 4L || n %% q != 0L) {
    stop("The v6 simulation requires an even sample size and two balanced populations.",
         call. = FALSE)
  }
  sample_ids <- paste0("id", seq_len(n))
  population <- sample(rep(seq_len(q), each = n / q), n, replace = FALSE)
  family <- character(n)
  for (pop in seq_len(q)) {
    members <- which(population == pop)
    n_family <- max(2L, ceiling(length(members) / as.integer(target_family_size)))
    assignment <- sample(rep(seq_len(n_family), length.out = length(members)),
                         length(members), replace = FALSE)
    family[members] <- paste0("p", pop, "_f", assignment)
  }
  names(population) <- names(family) <- sample_ids
  Q <- matrix(as.numeric(population == 2L), ncol = 1L,
              dimnames = list(sample_ids, "Q1"))
  list(sample_ids = sample_ids, population = population, family = family, Q = Q)
}

center_family_probabilities <- function(raw_probability,
                                        family_size,
                                        target_probability,
                                        eps = 1e-8) {
  raw_probability <- pmin(pmax(as.numeric(raw_probability), eps), 1 - eps)
  family_size <- as.numeric(family_size)
  target_probability <- as.numeric(target_probability)[1L]
  if (!length(raw_probability) || length(raw_probability) != length(family_size) ||
      any(!is.finite(family_size)) || any(family_size <= 0) ||
      !is.finite(target_probability) || target_probability <= 0 ||
      target_probability >= 1) {
    stop("Invalid family-frequency centering inputs.", call. = FALSE)
  }
  logits <- stats::qlogis(raw_probability)
  objective <- function(offset) {
    stats::weighted.mean(stats::plogis(logits + offset), family_size) -
      target_probability
  }
  offset <- stats::uniroot(objective, interval = c(-50, 50), tol = 1e-12)$root
  probability <- stats::plogis(logits + offset)
  error <- abs(stats::weighted.mean(probability, family_size) - target_probability)
  list(probability = probability, offset = offset, error = error)
}

draw_nested_marker <- function(population,
                               family,
                               base_maf,
                               population_fst,
                               family_icc) {
  population_levels <- sort(unique(population))
  if (!is.finite(population_fst) || population_fst < 0 || population_fst >= 1) {
    stop("population_fst must lie in [0, 1).", call. = FALSE)
  }
  population_prob <- if (population_fst == 0) {
    rep(base_maf, length(population_levels))
  } else {
    concentration <- (1 - population_fst) / population_fst
    stats::rbeta(
      length(population_levels),
      base_maf * concentration,
      (1 - base_maf) * concentration
    )
  }
  population_prob <- pmin(pmax(population_prob, 0.02), 0.98)
  names(population_prob) <- population_levels

  concentration <- (1 - family_icc) / family_icc
  family_levels <- unique(family)
  family_population <- vapply(family_levels, function(fam) {
    population[match(fam, family)]
  }, numeric(1))
  raw_family_prob <- vapply(family_levels, function(fam) {
    pop <- population[match(fam, family)]
    p <- population_prob[as.character(pop)]
    stats::rbeta(1L, p * concentration, (1 - p) * concentration)
  }, numeric(1))
  raw_family_prob <- pmin(pmax(raw_family_prob, 0.02), 0.98)
  family_size <- table(family)
  family_prob <- raw_family_prob
  centering_error <- numeric(length(population_levels))
  names(centering_error) <- population_levels
  for (pop in population_levels) {
    selected <- which(family_population == pop)
    centered <- center_family_probabilities(
      raw_probability = raw_family_prob[selected],
      family_size = as.numeric(family_size[family_levels[selected]]),
      target_probability = population_prob[as.character(pop)]
    )
    family_prob[selected] <- centered$probability
    centering_error[as.character(pop)] <- centered$error
  }
  names(family_prob) <- family_levels
  list(
    genotype = stats::rbinom(length(family), size = 1L, prob = family_prob[family]),
    population_probability = population_prob,
    family_probability = family_prob,
    max_centering_error = max(centering_error)
  )
}

simulate_nested_markers <- function(population,
                                    family,
                                    m,
                                    maf_range = c(0.10, 0.45),
                                    population_fst = 0.01,
                                    family_icc = 0.15,
                                    min_group_n = 5L,
                                    marker_prefix = "snp") {
  m <- as.integer(m)
  if (!is.finite(family_icc) || family_icc <= 0 || family_icc >= 1) {
    stop("family_icc must lie strictly between zero and one.", call. = FALSE)
  }
  geno <- matrix(NA_real_, nrow = m, ncol = length(population))
  centering_error <- rep(NA_real_, m)
  base_maf <- stats::runif(m, maf_range[1], maf_range[2])
  for (j in seq_len(m)) {
    accepted <- FALSE
    for (attempt in seq_len(1000L)) {
      candidate <- draw_nested_marker(
        population, family, base_maf[j], population_fst, family_icc
      )
      marker <- candidate$genotype
      if (sum(marker == 0) >= min_group_n && sum(marker == 1) >= min_group_n) {
        geno[j, ] <- marker
        centering_error[j] <- candidate$max_centering_error
        accepted <- TRUE
        break
      }
    }
    if (!accepted) {
      stop("Unable to generate a polymorphic nested marker with the requested group sizes.",
           call. = FALSE)
    }
  }
  rownames(geno) <- paste0(marker_prefix, seq_len(m))
  list(
    genotype = geno,
    audit = list(
      max_family_frequency_centering_error = max(centering_error),
      mean_family_frequency_centering_error = mean(centering_error)
    )
  )
}

stabilize_projected_kinship <- function(K, eps = 1e-6) {
  K <- (as.matrix(K) + t(as.matrix(K))) / 2
  eig <- eigen(K, symmetric = TRUE)
  values <- pmax(eig$values, 0)
  K <- eig$vectors %*% (values * t(eig$vectors))
  K <- (K + t(K)) / 2
  diag(K) <- diag(K) + eps
  mean_diag <- mean(diag(K))
  if (!is.finite(mean_diag) || mean_diag <= 0) {
    stop("Projected kinship has a non-positive mean diagonal.", call. = FALSE)
  }
  K / mean_diag
}

project_kinship_off_q <- function(K, Q) {
  X <- cbind(intercept = 1, as.matrix(Q))
  H <- diag(nrow(X)) - X %*% qr.solve(crossprod(X), t(X))
  out <- stabilize_projected_kinship(H %*% K %*% H)
  dimnames(out) <- dimnames(K)
  out
}

kinship_structure_audit <- function(K, Q, population, family, n_pc = 5L) {
  eig <- eigen((K + t(K)) / 2, symmetric = TRUE)
  keep <- which(eig$values > max(eig$values) * 1e-8)
  keep <- head(keep, as.integer(n_pc))
  pc_cor <- if (length(keep)) {
    abs(stats::cor(as.numeric(Q[, 1L]), eig$vectors[, keep, drop = FALSE]))
  } else 0
  upper <- upper.tri(K)
  same_family <- outer(family, family, "==") & upper
  same_population <- outer(population, population, "==") & upper
  different_family_same_population <- !outer(family, family, "==") & same_population
  within_mean <- if (any(same_family)) mean(K[same_family]) else NA_real_
  between_mean <- if (any(different_family_same_population)) {
    mean(K[different_family_same_population])
  } else NA_real_
  list(
    q_k_pc_max_abs_cor = if (length(pc_cor)) max(pc_cor) else 0,
    within_family_k_mean = within_mean,
    between_family_k_mean = between_mean,
    within_family_k_gap = within_mean - between_mean
  )
}

simulate_logistic_genotype <- function(n,
                                       m,
                                       m_kinship = 1000L,
                                       q = 2L,
                                       maf_range = c(0.10, 0.45),
                                       population_fst = 0.01,
                                       target_family_size = 10L,
                                       family_icc = 0.15,
                                       min_group_n = 5L) {
  if (n < 2L * min_group_n) stop("n is too small for min_group_n.", call. = FALSE)
  if (m < 2L || m_kinship < 2L) stop("m and m_kinship must be at least 2.", call. = FALSE)
  structure <- make_nested_structure(n, q, target_family_size)
  scan_panel <- simulate_nested_markers(
    structure$population, structure$family, m, maf_range, population_fst,
    family_icc, min_group_n, "snp"
  )
  kinship_panel <- simulate_nested_markers(
    structure$population, structure$family, m_kinship, maf_range,
    population_fst, family_icc, min_group_n, "ksnp"
  )
  geno <- scan_panel$genotype
  kinship_geno <- kinship_panel$genotype
  colnames(geno) <- colnames(kinship_geno) <- structure$sample_ids
  K_raw <- mixFunMap::kinship_vanraden(kinship_geno)
  dimnames(K_raw) <- list(structure$sample_ids, structure$sample_ids)
  K <- project_kinship_off_q(K_raw, structure$Q)
  audit <- kinship_structure_audit(
    K, structure$Q, structure$population, structure$family
  )
  frequency_audit <- list(
    family_frequency_centering_error = max(
      scan_panel$audit$max_family_frequency_centering_error,
      kinship_panel$audit$max_family_frequency_centering_error
    ),
    scan_family_frequency_centering_error =
      scan_panel$audit$max_family_frequency_centering_error,
    kinship_family_frequency_centering_error =
      kinship_panel$audit$max_family_frequency_centering_error,
    population_fst_used = population_fst,
    family_icc_used = family_icc
  )
  c(structure, list(geno = geno, kinship_geno = kinship_geno, K_raw = K_raw,
                    K = K, structure_audit = audit,
                    frequency_audit = frequency_audit))
}

kinship_pc_matrix <- function(K, n_pc = 5L) {
  eig <- eigen((K + t(K)) / 2, symmetric = TRUE)
  keep <- which(eig$values > max(eig$values) * 1e-8)
  keep <- head(keep, as.integer(n_pc))
  if (!length(keep)) return(matrix(numeric(), nrow = nrow(K), ncol = 0L))
  eig$vectors[, keep, drop = FALSE]
}

causal_k_pc_r2 <- function(g, K = NULL, n_pc = 5L, pcs = NULL) {
  if (is.null(pcs)) pcs <- kinship_pc_matrix(K, n_pc)
  centered <- as.numeric(g) - mean(g)
  denominator <- sum(centered^2)
  if (!ncol(pcs) || denominator <= 0) return(0)
  min(1, sum(as.numeric(crossprod(pcs, centered))^2) / denominator)
}

causal_marker_audit <- function(g, Q, K, population, family, n_pc = 5L, pcs = NULL) {
  population_maf <- tapply(g, population, mean)
  family_maf <- tapply(g, family, mean)
  abs_cor_q <- suppressWarnings(abs(stats::cor(as.numeric(g), as.numeric(Q[, 1L]))))
  if (!is.finite(abs_cor_q)) abs_cor_q <- Inf
  list(
    qtl_maf = mean(g),
    qtl_maf_pop1 = unname(population_maf[1L]),
    qtl_maf_pop2 = unname(population_maf[2L]),
    qtl_population_maf_gap = diff(range(population_maf)),
    qtl_abs_cor_q = abs_cor_q,
    qtl_family_maf_range = diff(range(family_maf)),
    qtl_k_pc_r2 = causal_k_pc_r2(g, K, n_pc, pcs)
  )
}

scan_marker_structure_audit <- function(geno, Q, population) {
  abs_cor_q <- apply(geno, 1L, function(g) {
    value <- suppressWarnings(abs(stats::cor(as.numeric(g), as.numeric(Q[, 1L]))))
    if (is.finite(value)) value else NA_real_
  })
  population_maf_gap <- apply(geno, 1L, function(g) {
    diff(range(tapply(g, population, mean)))
  })
  list(
    scan_q_median_abs_cor = stats::median(abs_cor_q, na.rm = TRUE),
    scan_q_p90_abs_cor = unname(stats::quantile(abs_cor_q, 0.90, na.rm = TRUE)),
    scan_population_maf_gap_median = stats::median(population_maf_gap, na.rm = TRUE),
    scan_population_maf_gap_p90 = unname(stats::quantile(population_maf_gap, 0.90, na.rm = TRUE))
  )
}

causal_structure_reference <- function(geno,
                                       K,
                                       family,
                                       maf_range,
                                       n_pc = 5L,
                                       quantiles = c(0.10, 0.90),
                                       min_markers = 10L,
                                       family_quantiles = quantiles,
                                       k_pc_r2_quantiles = quantiles) {
  validate_quantiles <- function(x, name) {
    x <- as.numeric(x)
    if (length(x) != 2L || any(!is.finite(x)) ||
        x[1L] < 0 || x[2L] > 1 || x[1L] > x[2L]) {
      stop(name, " must contain two ordered probabilities in [0, 1].",
           call. = FALSE)
    }
    x
  }
  family_quantiles <- validate_quantiles(family_quantiles, "family_quantiles")
  k_pc_r2_quantiles <- validate_quantiles(k_pc_r2_quantiles,
                                          "k_pc_r2_quantiles")
  pcs <- kinship_pc_matrix(K, n_pc)
  marker_maf <- rowMeans(geno)
  eligible <- which(marker_maf >= maf_range[1] & marker_maf <= maf_range[2])
  if (length(eligible) < min(as.integer(min_markers), nrow(geno))) {
    eligible <- seq_len(nrow(geno))
  }
  family_range <- vapply(eligible, function(j) {
    diff(range(tapply(geno[j, ], family, mean)))
  }, numeric(1))
  k_pc_r2 <- vapply(eligible, function(j) {
    causal_k_pc_r2(geno[j, ], pcs = pcs)
  }, numeric(1))
  list(
    pcs = pcs,
    family_maf_range = stats::setNames(
      as.numeric(stats::quantile(
        family_range, family_quantiles, names = FALSE, type = 8
      )),
      c("lcl", "ucl")
    ),
    k_pc_r2 = stats::setNames(
      as.numeric(stats::quantile(
        k_pc_r2, k_pc_r2_quantiles, names = FALSE, type = 8
      )),
      c("lcl", "ucl")
    ),
    n_reference_markers = length(eligible)
  )
}

draw_family_structured_balanced_marker <- function(population,
                                                   family,
                                                   carrier_count,
                                                   family_icc) {
  g <- integer(length(population))
  for (pop in sort(unique(population))) {
    members <- which(population == pop)
    fam <- family[members]
    fam_levels <- unique(fam)
    target_maf <- carrier_count / length(members)
    concentration <- (1 - family_icc) / family_icc
    family_weight <- stats::rbeta(
      length(fam_levels), target_maf * concentration,
      (1 - target_maf) * concentration
    )
    family_weight <- pmin(pmax(family_weight, 1e-6), 1 - 1e-6)
    names(family_weight) <- fam_levels
    selected <- sample(
      members, size = carrier_count, replace = FALSE,
      prob = family_weight[fam]
    )
    g[selected] <- 1L
  }
  g
}

make_balanced_causal_marker <- function(Q,
                                        K,
                                        population,
                                        family,
                                        reference_geno,
                                        maf_range = c(0.25, 0.35),
                                        family_icc = 0.15,
                                        balance = list()) {
  defaults <- list(
    max_abs_cor_q = 0.05, max_population_maf_gap = 0.02,
    reference_quantiles = c(0.10, 0.90), reference_min_markers = 10L,
    family_reference_quantiles = NULL, k_pc_r2_reference_quantiles = NULL,
    n_k_pc = 5L, max_attempts = 2000L
  )
  balance <- utils::modifyList(defaults, balance)
  family_reference_quantiles <- if (is.null(balance$family_reference_quantiles)) {
    balance$reference_quantiles
  } else {
    balance$family_reference_quantiles
  }
  k_pc_r2_reference_quantiles <- if (is.null(balance$k_pc_r2_reference_quantiles)) {
    balance$reference_quantiles
  } else {
    balance$k_pc_r2_reference_quantiles
  }
  population_levels <- sort(unique(population))
  population_sizes <- table(population)
  if (length(unique(as.integer(population_sizes))) != 1L) {
    stop("Balanced causal-marker construction requires equal population sizes.", call. = FALSE)
  }
  n_population <- unname(population_sizes[1L])
  min_count <- ceiling(maf_range[1] * n_population)
  max_count <- floor(maf_range[2] * n_population)
  if (min_count > max_count) stop("Causal MAF range is infeasible for this sample size.", call. = FALSE)

  reference <- causal_structure_reference(
    reference_geno, K, family, maf_range, balance$n_k_pc,
    quantiles = balance$reference_quantiles,
    min_markers = balance$reference_min_markers,
    family_quantiles = family_reference_quantiles,
    k_pc_r2_quantiles = k_pc_r2_reference_quantiles
  )

  for (attempt in seq_len(as.integer(balance$max_attempts))) {
    carrier_count <- sample(seq.int(min_count, max_count), 1L)
    g <- draw_family_structured_balanced_marker(
      population, family, carrier_count, family_icc
    )
    audit <- causal_marker_audit(
      g, Q, K, population, family, balance$n_k_pc, reference$pcs
    )
    accepted <- audit$qtl_maf >= maf_range[1] && audit$qtl_maf <= maf_range[2] &&
      audit$qtl_abs_cor_q <= balance$max_abs_cor_q &&
      audit$qtl_population_maf_gap <= balance$max_population_maf_gap &&
      audit$qtl_family_maf_range >= reference$family_maf_range["lcl"] &&
      audit$qtl_family_maf_range <= reference$family_maf_range["ucl"] &&
      audit$qtl_k_pc_r2 >= reference$k_pc_r2["lcl"] &&
      audit$qtl_k_pc_r2 <= reference$k_pc_r2["ucl"]
    if (accepted) {
      audit$qtl_family_maf_reference_lcl <- unname(reference$family_maf_range["lcl"])
      audit$qtl_family_maf_reference_ucl <- unname(reference$family_maf_range["ucl"])
      audit$qtl_k_pc_r2_reference_lcl <- unname(reference$k_pc_r2["lcl"])
      audit$qtl_k_pc_r2_reference_ucl <- unname(reference$k_pc_r2["ucl"])
      audit$qtl_structure_reference_n <- reference$n_reference_markers
      return(list(genotype = g, audit = audit, attempts = attempt))
    }
  }
  stop("Unable to construct a Q-balanced causal marker with the requested K structure.",
       call. = FALSE)
}

causal_alignment_from_job <- function(job) {
  value <- job$causal_alignment
  if (is.null(value) || !length(value) || is.na(value[1L]) || !nzchar(value[1L])) {
    return("K-typical")
  }
  as.character(value[1L])
}

causal_balance_from_job <- function(job, cfg) {
  alignment <- causal_alignment_from_job(job)
  profiles <- cfg$causal_balance_profiles
  if (is.null(profiles) || is.null(profiles[[alignment]])) {
    stop("Unknown causal_alignment: ", alignment, call. = FALSE)
  }
  utils::modifyList(cfg$causal_balance, profiles[[alignment]])
}

draw_kinship_effect <- function(K, variance) {
  n <- nrow(K)
  if (!is.finite(variance) || variance <= 0) return(rep(0, n))
  eig <- eigen((K + t(K)) / 2, symmetric = TRUE)
  root <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * stats::rnorm(n))
  as.numeric(root) * sqrt(variance)
}

draw_curve_residuals <- function(n, Sigma) {
  L <- chol(Sigma + diag(1e-10, nrow(Sigma)))
  t(L) %*% matrix(stats::rnorm(nrow(Sigma) * n), nrow = nrow(Sigma), ncol = n)
}

logistic_curve_matrix <- function(theta, index) {
  vapply(seq_len(nrow(theta)), function(i) mixFunMap::logistic_mu(theta[i, ], index),
         numeric(length(index)))
}

trajectory_heterogeneity_variance <- function(curve_difference) {
  curve_difference <- as.matrix(curve_difference)
  if (ncol(curve_difference) < 2L) return(0)
  mean(apply(curve_difference, 1L, stats::var))
}

average_counterfactual_effect <- function(theta_base, parameter_effect, index) {
  mean_fun <- mixFunMap::mean_logistic()
  theta1 <- mean_fun$clip(sweep(theta_base, 2L, parameter_effect, "+"), index)
  mu0 <- logistic_curve_matrix(theta_base, index)
  mu1 <- logistic_curve_matrix(theta1, index)
  rowMeans(mu1 - mu0)
}

simulate_logistic_benchmark <- function(n = 100,
                                        m = 500,
                                        m_kinship = 1000,
                                        index = seq(1, 14, length.out = 10),
                                        scenario = c("none", "Q", "K", "QK"),
                                        effect_scale = 0,
                                        theta0 = c(A = 1.0, K = 0.65, T0 = 7.0),
                                        qtl_relative_direction = c(A = 1.0, K = 1.0, T0 = -1.0),
                                        q_effect = c(A = 0.12, K = 0.03, T0 = 0.45),
                                        tau2 = c(A = 0.010, K = 0.020, T0 = 0.240),
                                        phi = 0.55,
                                        target_snr = 4,
                                        maf_range = c(0.10, 0.45),
                                        causal_maf_range = c(0.25, 0.35),
                                        population_fst = 0.01,
                                        target_family_size = 5L,
                                        family_icc = 0.15,
                                        causal_balance = list(),
                                        min_group_n = 5L,
                                        numerical_zero_tau2 = 1e-6,
                                        qtl_index = NULL,
                                        q_effect_scale_used = 1,
                                        tau2_scale_used = 1,
                                        seed = NULL) {
  assert_v3()
  scenario <- match.arg(scenario)
  if (!is.null(seed)) {
    RNGkind("L'Ecuyer-CMRG")
    set.seed(as.integer(seed))
  }
  index <- as.numeric(index)
  if (length(index) < 4L || any(!is.finite(index)) || is.unsorted(index, strictly = TRUE)) {
    stop("index must contain at least four strictly increasing finite values.", call. = FALSE)
  }
  if (!is.finite(effect_scale) || effect_scale < 0 || !is.finite(target_snr) || target_snr <= 0) {
    stop("effect_scale must be non-negative and target_snr must be positive.", call. = FALSE)
  }

  g <- simulate_logistic_genotype(
    n, m, m_kinship, 2L, maf_range, population_fst,
    target_family_size, family_icc, min_group_n
  )
  geno <- g$geno
  if (is.null(qtl_index)) qtl_index <- sample(seq_len(m), 1L)
  qtl_index <- as.integer(qtl_index[1L])
  if (!is.finite(qtl_index) || qtl_index < 1L || qtl_index > m) {
    stop("qtl_index is outside the marker range.", call. = FALSE)
  }
  balanced_qtl <- make_balanced_causal_marker(
    Q = g$Q, K = g$K, population = g$population, family = g$family,
    reference_geno = geno, maf_range = causal_maf_range,
    family_icc = family_icc, balance = causal_balance
  )
  geno[qtl_index, ] <- balanced_qtl$genotype
  qtl_audit <- balanced_qtl$audit
  scan_structure_audit <- scan_marker_structure_audit(geno, g$Q, g$population)

  theta0 <- stats::setNames(as.numeric(theta0), c("A", "K", "T0"))
  qtl_relative_direction <- stats::setNames(
    as.numeric(qtl_relative_direction), names(theta0)
  )
  if (length(qtl_relative_direction) != length(theta0) ||
      any(!is.finite(qtl_relative_direction))) {
    stop("qtl_relative_direction must contain one finite value per trajectory parameter.",
         call. = FALSE)
  }
  delta <- theta0 * qtl_relative_direction * effect_scale
  q_effect <- stats::setNames(as.numeric(q_effect), names(theta0))
  tau2 <- stats::setNames(as.numeric(tau2), names(theta0))
  has_Q <- scenario %in% c("Q", "QK")
  has_K <- scenario %in% c("K", "QK")
  mean_fun <- mixFunMap::mean_logistic()
  theta_reference <- matrix(theta0, nrow = n, ncol = 3L, byrow = TRUE,
                            dimnames = list(colnames(geno), names(theta0)))
  q_shift <- if (has_Q) g$Q[, 1L] %o% q_effect else matrix(0, n, 3L)
  k_shift <- matrix(0, nrow = n, ncol = 3L)
  if (has_K) {
    for (j in seq_len(3L)) k_shift[, j] <- draw_kinship_effect(g$K, tau2[j])
  }
  theta_q <- mean_fun$clip(theta_reference + q_shift, index)
  theta_k <- mean_fun$clip(theta_reference + k_shift, index)
  theta_base <- mean_fun$clip(theta_reference + q_shift + k_shift, index)
  theta <- mean_fun$clip(theta_base + geno[qtl_index, ] %o% delta, index)

  reference_curve <- mixFunMap::logistic_mu(theta0, index)
  mu_reference <- matrix(reference_curve, nrow = length(index), ncol = n)
  mu_q <- logistic_curve_matrix(theta_q, index)
  mu_k <- logistic_curve_matrix(theta_k, index)
  mu_base <- logistic_curve_matrix(theta_base, index)
  mu <- logistic_curve_matrix(theta, index)
  signal_variance <- stats::var(reference_curve)
  base_sigma <- design_sad1(phi, length(index))
  theoretical_unit_variance <- mean(diag(base_sigma))
  gamma <- sqrt(signal_variance / (target_snr * theoretical_unit_variance))
  Sigma <- gamma^2 * base_sigma
  residual <- gamma * draw_curve_residuals(n, base_sigma)
  theoretical_noise_variance <- mean(diag(Sigma))
  realized_noise_variance <- mean(residual^2)
  expected_snr <- signal_variance / theoretical_noise_variance
  achieved_snr <- signal_variance / realized_noise_variance
  q_variance <- if (has_Q) trajectory_heterogeneity_variance(mu_q - mu_reference) else 0
  k_variance <- if (has_K) trajectory_heterogeneity_variance(mu_k - mu_reference) else 0
  qk_variance <- trajectory_heterogeneity_variance(mu_base - mu_reference)
  pheno <- mu + residual
  colnames(pheno) <- colnames(geno)
  rownames(pheno) <- paste0("t", seq_along(index))

  chromosome <- rep(seq_len(max(1L, ceiling(m / 50))), each = 50L, length.out = m)
  marker_map <- data.frame(
    marker = rownames(geno), chr = chromosome,
    pos = ave(seq_len(m), chromosome, FUN = seq_along) * 10000,
    stringsAsFactors = FALSE
  )
  tau2_dgp <- if (has_K) tau2 else stats::setNames(rep(0, 3L), names(tau2))
  tau2_fit <- if (has_K) tau2 else stats::setNames(rep(numerical_zero_tau2, 3L), names(tau2))

  list(
    pheno = pheno, index = index, geno = geno, kinship_geno = g$kinship_geno,
    Q = g$Q, K = g$K, K_raw = g$K_raw, population = g$population,
    family = g$family, marker_map = marker_map, scenario = scenario,
    qtl = qtl_index, qtl_id = rownames(geno)[qtl_index], qtl_maf = qtl_audit$qtl_maf,
    qtl_audit = qtl_audit, structure_audit = g$structure_audit,
    scan_structure_audit = scan_structure_audit,
    frequency_audit = g$frequency_audit,
    qtl_balance_attempts = balanced_qtl$attempts,
    effect_scale = effect_scale, theta_base = theta_base, theta = theta,
    mu_reference = mu_reference, mu_base = mu_base, mu = mu, residual = residual,
    true_effect_curve = average_counterfactual_effect(theta_base, delta, index),
    truth = list(
      has_Q = has_Q, has_K = has_K, theta0 = theta0,
      qtl_relative_direction = qtl_relative_direction,
      relative_effect = effect_scale, qtl_effect = delta,
      q_effect = if (has_Q) q_effect else stats::setNames(rep(0, 3L), names(q_effect)),
      tau2_dgp = tau2_dgp, tau2_fit = tau2_fit, phi = phi, gamma = gamma,
      target_snr = target_snr, achieved_snr = achieved_snr, expected_snr = expected_snr,
      signal_variance = signal_variance,
      theoretical_noise_variance = theoretical_noise_variance,
      realized_noise_variance = realized_noise_variance,
      q_variance_ratio = q_variance / theoretical_noise_variance,
      k_variance_ratio = k_variance / theoretical_noise_variance,
      qk_variance_ratio = qk_variance / theoretical_noise_variance,
      q_effect_scale_used = q_effect_scale_used,
      tau2_scale_used = tau2_scale_used
    )
  )
}

simulate_logistic_from_job <- function(job, cfg) {
  if (!isTRUE(cfg$nuisance_calibration$resolved)) {
    stop("Simulation configuration must be nuisance-calibrated before running jobs.", call. = FALSE)
  }
  causal_alignment <- causal_alignment_from_job(job)
  out <- simulate_logistic_benchmark(
    n = job$n, m = job$m, m_kinship = job$m_kinship,
    index = simulation_index(job$n_time, cfg$time_range),
    scenario = job$scenario, effect_scale = job$effect_scale,
    theta0 = cfg$theta0,
    qtl_relative_direction = cfg$qtl_relative_direction,
    q_effect = cfg$q_effect, tau2 = cfg$tau2, phi = cfg$phi,
    target_snr = job$snr, maf_range = cfg$genotype$maf_range,
    causal_maf_range = cfg$genotype$causal_maf_range,
    population_fst = cfg$genotype$population_fst,
    target_family_size = cfg$genotype$target_family_size,
    family_icc = cfg$genotype$family_icc,
    causal_balance = causal_balance_from_job(job, cfg),
    min_group_n = min(cfg$genotype$min_group_n, floor(job$n / 4)),
    numerical_zero_tau2 = cfg$numerical_zero_tau2,
    q_effect_scale_used = cfg$nuisance_calibration$q_effect_scale,
    tau2_scale_used = cfg$nuisance_calibration$tau2_scale,
    seed = job$seed
  )
  out$causal_alignment <- causal_alignment
  out
}

benchmark_adjustment_inputs <- function(sim, method = c("mixfunmap", "minp")) {
  method <- match.arg(method)
  Q <- if (sim$truth$has_Q) sim$Q else NULL
  if (sim$truth$has_K) {
    K <- sim$K
  } else if (method == "mixfunmap") {
    K <- diag(ncol(sim$pheno))
    dimnames(K) <- list(colnames(sim$pheno), colnames(sim$pheno))
  } else {
    K <- NULL
  }
  list(Q = Q, K = K)
}

baseline_cells <- function() {
  d <- data.frame(n=c(100L,50L,200L,100L,100L,100L,100L),
    T=c(10L,10L,10L,6L,14L,10L,10L),snr=c(4,4,4,4,4,2,6),
    varied_factor=c("baseline","N","N","T","T","SNR","SNR"))
  y <- rbind(transform(d,rho=0),transform(d[rep(1L,5L),],rho=c(.05,.08,.10,.12,.15),
    varied_factor="effect"),transform(d[-1,],rho=.12))
  x <- do.call(rbind,lapply(c("none","Q","K","QK"),function(q) transform(y,scenario=q)))
  x$seed0 <- 20260811L+cumsum(ifelse(x$rho==0,300L,200L))-ifelse(x$rho==0,300L,200L)
  rownames(x) <- NULL
  x
}

baseline_sim <- function(n,visits,snr,scenario,rho,replicate,seed=NULL) {
  if(is.null(seed)) {
    x <- baseline_cells()
    ok <- x$n==n & x$T==visits & x$snr==snr & x$scenario==scenario & abs(x$rho-rho)<1e-10
    stopifnot(sum(ok)==1L)
    seed <- x$seed0[ok]+replicate
  }
  job <- list(n=as.integer(n),m=500L,m_kinship=1000L,n_time=as.integer(visits),
     snr=as.numeric(snr),scenario=scenario,effect_scale=as.numeric(rho),
     causal_alignment="K-neutral",seed=as.integer(seed))
  s <- simulate_logistic_from_job(job,get_cfg())
  s$causal <- if (rho==0) character() else as.character(s$qtl_id)
  s
}

panel_rng <- function(seed,attempt=1L) {
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  set.seed(as.integer(seed))
  if (attempt>1L) {
    state <- .GlobalEnv$.Random.seed
    for (i in seq_len(attempt-1L)) state <- parallel::nextRNGSubStream(state)
    assign(".Random.seed",state,.GlobalEnv)
  }
}

fig3_marker_audit <- function(sim,eigen_k=eigen(sim$K,symmetric=TRUE)) {
  G <- t(sim$geno)
  x <- qr(cbind(1,sim$Q))
  u <- eigen_k$vectors[,seq_len(5L),drop=FALSE]
  qr_u <- qr(qr.resid(x,u))
  stopifnot(qr_u$rank == 5L)
  w <- qr.Q(qr_u)
  residual <- qr.resid(x,G)
  centered <- scale(G, center=TRUE, scale=FALSE)
  within <- colSums(residual^2)
  p1 <- colMeans(G[sim$population==1L,,drop=FALSE])
  p2 <- colMeans(G[sim$population==2L,,drop=FALSE])
  fam_mean <- rowsum(G,sim$family) / as.numeric(table(sim$family))
  d <- data.frame(marker=colnames(G), allele_frequency=colMeans(G),
    p1=p1, p2=p2, pop_gap=abs(p2-p1), signed_gap=p2-p1,
    abs_cor_q=abs(drop(cor(sim$Q[,1L],G))),
    family_range=apply(fam_mean,2L,max)-apply(fam_mean,2L,min),
    k_r2=colSums(crossprod(u,centered)^2)/colSums(centered^2),
    partial_k_r2=ifelse(within>1e-10,colSums(crossprod(w,residual)^2)/within, NA_real_),
    stringsAsFactors=FALSE, row.names=NULL)
  list(markers=d, eigenvalues=eigen_k$values)
}

weak_target <- function(bg,seed) {
  m <- bg$markers
  ok <- m$allele_frequency>=.25 & m$allele_frequency<=.35 & is.finite(m$partial_k_r2)
  q <- unname(quantile(m$partial_k_r2[ok],c(.2,.35,.5),type=7))
  pool <- which(ok & m$pop_gap>=.05-1e-12 & m$pop_gap<=.10+1e-12 &
    m$abs_cor_q<=.10+1e-12 & m$partial_k_r2>=q[1] & m$partial_k_r2<=q[3])
  if (!length(pool)) return(NULL)
  dist <- abs(m$allele_frequency[pool]-m$allele_frequency[bg$selected[1L]])
  tied <- pool[dist<=min(dist)+1e-12]
  dk <- abs(m$partial_k_r2[tied]-q[2L])
  tied <- tied[dk<=min(dk)+1e-14]
  panel_rng(seed)
  list(selected=tied[sample.int(length(tied),1L)],eligible_n=length(pool),quantiles=q)
}

conditional_panel <- function(g,pos,a,fst,seed=NULL,kin=NULL,noise=NULL) {
  cfg <- get_cfg()
  hooks <- new.env(parent=environment(simulate_logistic_benchmark))
  hooks$simulate_logistic_genotype <- function(...) g
  hooks$make_balanced_causal_marker <- function(...) a
  if(!is.null(kin)) {
    k <- 0L
    hooks$draw_kinship_effect <- function(K,variance) {
      k <<- k+1L
      kin[,k]*sqrt(variance)
    }
    hooks$draw_curve_residuals <- function(n,Sigma) noise
  }
  generate <- simulate_logistic_benchmark
  environment(generate) <- hooks
  generate(n=ncol(g$geno),m=500L,m_kinship=1000L,index=simulation_index(10L,cfg$time_range),
    scenario="QK",effect_scale=0,theta0=cfg$theta0,qtl_relative_direction=cfg$qtl_relative_direction,
    q_effect=cfg$q_effect,tau2=cfg$tau2,phi=cfg$phi,target_snr=4,qtl_index=pos,population_fst=fst,
    q_effect_scale_used=cfg$nuisance_calibration$q_effect_scale,
    tau2_scale_used=cfg$nuisance_calibration$tau2_scale,seed=seed)
}

plant_loci <- function(s,beta,rho,shift) {
  s$causal <- if(nrow(beta)) rownames(beta) else character()
  colnames(beta) <- c("A","k","t0")
  s$planted <- beta
  s$target <- beta
  s$effect_scale <- s$truth$relative_effect <- rho
  if(!nrow(beta)) return(s)
  s$theta <- mixFunMap::mean_logistic()$clip(s$theta_base+shift,s$index)
  s$mu <- logistic_curve_matrix(s$theta,s$index)
  s$pheno <- s$mu+s$residual
  dimnames(s$pheno) <- list(paste0("t",seq_along(s$index)),colnames(s$geno))
  s$truth$qtl_effect <- setNames(beta[1L,],names(s$truth$theta0))
  g <- s$geno[s$causal[1L],]
  base <- s$theta_base+shift-g %o% beta[1L,]
  curve <- function(x) logistic_curve_matrix(mixFunMap::mean_logistic()$clip(x,s$index),s$index)
  s$true_effect_curve <- rowMeans(curve(sweep(base,2L,beta[1L,],"+"))-curve(base))
  s
}

balanced_effects <- data.frame(
  rho=c(.05,.08,.10,.12,.15),
  A=c(.039356990899088395,.062832523695740439,.078429984411296449,.093982998542763929,.11721523000693568),
  k=c(.12737010544048583,.22244426056816918,.29618369209947248,.38026173736491664,.53119092551394287),
  t0=c(-.29799564622931962,-.47598606165198776,-.59442070594787699,-.71269917077050637,-.88979237310330683),
  target_rms=c(.060208219545118957,.097376995886474277,.12257327664101286,.14809304089464581,.18695974588290568))

moderate_sim <- function(rho,replicate,balanced=TRUE) {
  stopifnot(rho==0 || any(abs(balanced_effects$rho-rho)<1e-12))
  seed <- (if(rho==0) 52101000L else 52102000L) + as.integer(replicate)
  selection <- (if(rho==0) 610001000L else 610002000L) + as.integer(replicate)
  par <- get_cfg()$genotype
  panel_rng(seed)
  candidates <- integer()
  for(attempt in seq_len(100L)) {
    g <- simulate_logistic_genotype(100L,500L,1000L,par$n_population,
      par$maf_range,.05,par$target_family_size,par$family_icc,par$min_group_n)
    info <- fig3_marker_audit(g)
    m <- info$markers
    matched <- m$allele_frequency>=.25 & m$allele_frequency<=.35 & is.finite(m$partial_k_r2)
    if(!any(matched)) next
    quantiles <- unname(quantile(m$partial_k_r2[matched],c(.4,.5,.6),type=7L))
    candidates <- which(matched & m$pop_gap>=.15-1e-12 & m$pop_gap<=.25+1e-12 &
      m$partial_k_r2>=quantiles[1L] & m$partial_k_r2<=quantiles[3L])
    if(length(candidates)) break
  }
  if(!length(candidates)) stop("No moderate-QK eligible marker within 100 panels: ",seed)
  distance <- abs(m$partial_k_r2[candidates]-quantiles[2L])
  tied <- candidates[abs(distance-min(distance))<=1e-14]
  selected <- tied[sample.int(length(tied),1L)]
  reference_af <- m$allele_frequency[selected]
  if (balanced) {
    weak <- weak_target(list(markers=m,selected=selected),selection)
    if(is.null(weak)) stop("No weak marker for replicate ",replicate)
    selected <- weak$selected
  }
  audit <- causal_marker_audit(g$geno[selected,],g$Q,g$K,g$population,g$family)
  marker <- list(genotype=g$geno[selected,],audit=audit,attempts=attempt)
  s <- conditional_panel(g,selected,marker,.05,seed+3000000L)
  s$causal_alignment <- if(balanced) "moderate-QK-weak-marker" else "moderate-QK"
  s$ref_freq <- reference_af
  if (rho==0) return(plant_loci(s,matrix(numeric(),0,3),0,NULL))
  b <- if(balanced) {
    i <- which.min(abs(balanced_effects$rho-rho))
    as.numeric(balanced_effects[i,c("A","k","t0")])
  } else s$truth$theta0*c(1,1,-1)*rho
  beta <- matrix(b,1,3,dimnames=list(s$qtl_id,names(s$truth$theta0)))
  plant_loci(s,beta,rho,t(s$geno[selected,,drop=FALSE])%*%beta)
}

final_fast_draw <- function(population,family) {
  families <- unique(family)
  member <- match(family,families)
  group <- population[match(families,family)]
  size <- tabulate(member,length(families))
  group <- unname(group)
  function(population,family,base_maf,population_fst,family_icc) {
    a <- (1-population_fst)/population_fst
    p <- pmax(.02,pmin(.98,rbeta(2L,base_maf*a,(1-base_maf)*a)))
    a <- (1-family_icc)/family_icc
    raw <- pmax(.02,pmin(.98,rbeta(length(group),p[group]*a,(1-p[group])*a)))
    prob <- numeric(length(group)); err <- numeric(2L)
    for (i in 1:2) {
      ix <- group==i
      centered <- center_family_probabilities(raw[ix],size[ix],p[i])
      prob[ix] <- centered$probability
      err[i] <- centered$error
    }
    list(genotype=rbinom(length(member),1L,prob[member]),max_centering_error=max(err))
  }
}

final_genotypes <- function() {
  g <- make_nested_structure(1000L,2L,5L)
  fam <- unlist(lapply(1:2,function(i) sample(unique(g$family[g$population==i]),50L)),
                use.names=FALSE)
  g$small <- which(g$family %in% fam)
  stopifnot(length(g$small)==500L,all(table(g$population[g$small])==250L),
            all(table(g$family[g$small])==5L))
  e <- new.env(parent=environment(simulate_nested_markers))
  e$draw_nested_marker <- final_fast_draw(g$population,g$family)
  draw <- simulate_nested_markers
  environment(draw) <- e
  scan <- draw(g$population,g$family,500L,c(.10,.45),.01,.15,5L,"snp")
  kin <- draw(g$population,g$family,1000L,c(.10,.45),.01,.15,5L,"ksnp")
  g$geno <- scan$genotype;g$kinship_geno <- kin$genotype
  colnames(g$geno) <- colnames(g$kinship_geno) <- g$sample_ids
  g$frequency_audit <- list(family_frequency_centering_error=max(
    scan$audit$max_family_frequency_centering_error,kin$audit$max_family_frequency_centering_error),
    scan_family_frequency_centering_error=scan$audit$max_family_frequency_centering_error,
    kinship_family_frequency_centering_error=kin$audit$max_family_frequency_centering_error,
    population_fst_used=.01,family_icc_used=.15)
  g
}

final_structure <- function(g,idx) {
  s <- list(geno=g$geno[,idx,drop=FALSE],kinship_geno=g$kinship_geno[,idx,drop=FALSE],
            Q=g$Q[idx,,drop=FALSE],family=g$family[idx],population=g$population[idx],
            frequency_audit=g$frequency_audit)
  s$K_raw <- mixFunMap::kinship_vanraden(s$kinship_geno)
  dimnames(s$K_raw) <- list(names(s$population),names(s$population))
  s$K <- project_kinship_off_q(s$K_raw,s$Q)
  s$structure_audit <- kinship_structure_audit(s$K,s$Q,s$population,s$family)
  eig <- eigen(s$K,symmetric=TRUE)
  info <- fig3_marker_audit(s,eig)
  list(g=s,indices=idx,eigen=eig,pcs=eig$vectors[,1:5,drop=FALSE],
       markers=info$markers,reference=final_reference(info$markers))
}

final_reference <- function(m) {
  z <- m[m$allele_frequency>=.25 & m$allele_frequency<=.35,]
  if (nrow(z)<10L) z <- m
  list(family=unname(quantile(z$family_range,c(.10,.90),type=8)),
       k=unname(quantile(z$k_r2,c(.10,.30),type=8)),n=nrow(z))
}

final_anchor <- function(panels,reference_af) {
  small <- panels[[1]]$indices; full <- panels[[2]]$g
  outer <- setdiff(seq_along(full$family),small)
  count <- as.integer(round(250*reference_af))
  stopifnot(abs(count/250-reference_af)<1e-12,reference_af>=.25,reference_af<=.35)
  for(at in seq_len(2000L)) {
    g <- integer(1000L)
    for (ix in list(small,outer))
      g[ix] <- draw_family_structured_balanced_marker(full$population[ix],full$family[ix],count,.15)
    audits <- lapply(panels,function(z) {
      s <- z$g;r <- z$reference
      a <- causal_marker_audit(g[z$indices],s$Q,s$K,s$population,s$family,pcs=z$pcs)
      a$qtl_family_maf_reference_lcl <- r$family[1];a$qtl_family_maf_reference_ucl <- r$family[2]
      a$qtl_k_pc_r2_reference_lcl <- r$k[1];a$qtl_k_pc_r2_reference_ucl <- r$k[2]
      a$qtl_structure_reference_n <- r$n
      a
    })
    good <- vapply(audits,function(a)
      abs(a$qtl_maf-reference_af)<1e-12 && a$qtl_abs_cor_q<=.05 &&
        a$qtl_population_maf_gap<=.02 && a$qtl_family_maf_range>=a$qtl_family_maf_reference_lcl &&
        a$qtl_family_maf_range<=a$qtl_family_maf_reference_ucl &&
        a$qtl_k_pc_r2>=a$qtl_k_pc_r2_reference_lcl && a$qtl_k_pc_r2<=a$qtl_k_pc_r2_reference_ucl,
      logical(1))
    if (all(good)) return(list(genotype=g,audits=audits,attempts=at))
  }
  NULL
}

final_hierarchy <- function(panels,pos) {
  ok <- lapply(panels,function(z){
    m <- z$markers
    with(m,allele_frequency>=.25 & allele_frequency<=.35 & pop_gap<=.06+1e-12 &
      abs_cor_q<=.10+1e-12 & family_range>=z$reference$family[1]-1e-12 &
      family_range<=z$reference$family[2]+1e-12)
  })
  pool <- which(ok[[1]] & ok[[2]])
  dist <- lapply(panels,function(z) abs(z$markers$k_r2-mean(z$reference$k)))
  score <- pmax(dist[[1]],dist[[2]])
  selected <- pos
  for(i in setdiff(pool[order(score[pool],pool)],pos)) {
    good <- vapply(panels,function(z)
      all(cor(t(z$g$geno[selected,,drop=FALSE]),z$g$geno[i,])^2<.10),logical(1))
    if (all(good)) selected <- c(selected,i)
    if (length(selected)==10L) return(list(selected=selected,eligible_n=length(pool),
                                           scores=score[selected]))
  }
  NULL
}

nested_panel <- function(L,af,seed) {
  cfg <- get_cfg()
  choose <- NULL
  for(at in seq_len(100L)) {
    panel_rng(seed,at)
    g <- final_genotypes()
    panels <- lapply(list(g$small,seq_len(1000L)),function(ix) final_structure(g,ix))
    panel_rng(seed+200000L,at)
    pos <- sample.int(500L,1L)
    anchor <- final_anchor(panels,af)
    if (is.null(anchor)) next
    for(i in seq_along(panels)) {
      z <- panels[[i]]
      z$g$geno[pos,] <- anchor$genotype[z$indices]
      a <- anchor$audits[[i]]; m <- z$markers
      m[pos,c("allele_frequency","p1","p2","pop_gap","signed_gap","abs_cor_q","family_range","k_r2")] <-
        c(a$qtl_maf,a$qtl_maf_pop1,a$qtl_maf_pop2,a$qtl_population_maf_gap,
          a$qtl_maf_pop2-a$qtl_maf_pop1,a$qtl_abs_cor_q,a$qtl_family_maf_range,a$qtl_k_pc_r2)
      x <- qr(cbind(1,z$g$Q));r <- qr.resid(x,z$g$geno[pos,])
      w <- qr.Q(qr(qr.resid(x,z$pcs)))
      m$partial_k_r2[pos] <- sum(crossprod(w,r)^2)/sum(r^2)
      z$markers <- m;panels[[i]] <- z
    }
    choose <- final_hierarchy(panels,pos)
    if(!is.null(choose)) break
  }
  if(is.null(anchor) || is.null(choose)) stop("Nested panel selection exhausted at seed ",seed)
  panel_rng(seed+100000L)
  innovation <- matrix(rnorm(3000L),1000L,3L,dimnames=list(g$sample_ids,names(cfg$theta0)))
  noise <- draw_curve_residuals(1000L,design_sad1(cfg$phi,10L))
  i <- if(L==5L) 1L else 2L
  z <- panels[[i]]
  ix <- z$indices
  a <- list(genotype=anchor$genotype[ix],audit=anchor$audits[[i]],attempts=anchor$attempts)
  ev <- z$eigen
  kin <- ev$vectors %*% (sqrt(pmax(ev$values,0))*crossprod(ev$vectors,innovation[ix,,drop=FALSE]))
  s <- conditional_panel(z$g,pos,a,.01,kin=kin,noise=noise[,ix,drop=FALSE])
  s$causal_alignment <- "K-neutral"
  list(sim=s,selected=choose$selected)
}

multi_sim <- function(L,replicate,null=FALSE) {
  L <- as.integer(L)
  stopifnot(L %in% c(1L,5L,10L))
  rho <- if(null) 0 else .15
  single <- baseline_sim(100L,10L,4,"QK",rho,replicate)
  af <- mean(single$geno[single$qtl,])
  if(L==1L) {
    s <- single
    selection <- s$qtl
  } else {
    stream <- if(!null) 880010000L else if(L==5L) 880020000L else 880030000L
    bg <- nested_panel(L,af,stream+as.integer(replicate))
    s <- bg$sim
    selection <- head(bg$selected,L)
  }
  s$ref_freq <- af
  if(null) return(plant_loci(s,matrix(numeric(),0,3),0,NULL))
  ids <- rownames(s$geno)[selection]
  G <- t(s$geno[ids,,drop=FALSE])
  theta <- s$truth$theta0
  beta <- matrix(0,L,3,dimnames=list(ids,names(theta)))
  w <- head(.25^((0:9)/9),L)
  if (L==1L) {
    beta[1,] <- s$truth$qtl_effect
    s$planted <- beta
    colnames(s$planted) <- c("A","k","t0")
    s$causal <- ids
  } else {
    active <- list(1:2,c(1,3),2:3,1:3)
    for(i in seq_len(L)) {
      a <- if(i==1L) 1:3 else active[[1L+(replicate+i-3L)%%4L]]
      beta[i,a] <- c(1,1,-1)[a]*w[i]/sqrt(length(a))
    }
    centered <- sweep(G,2L,colMeans(G),"-")
    v <- sum(colMeans((centered%*%beta)^2))
    beta <- sweep(beta,2L,theta,"*") * sqrt(3*rho^2*af*(1-af)/v)
    raw <- G%*%beta
    offset <- af*theta*c(1,1,-1)*rho
    shift <- sweep(sweep(raw,2L,colMeans(raw),"-"),2L,offset,"+")
    s <- plant_loci(s,beta,rho,shift)
  }
  s$weights <- w
  s
}

single_sim <- function(parameter,percent,replicate) {
  x <- baseline_sim(100L,10L,4,"QK",.15,replicate)
  direction <- x$truth$qtl_relative_direction
  direction[-match(parameter,c("A","k","t0"))] <- 0
  x$truth$qtl_relative_direction <- direction
  delta <- x$truth$theta0*direction*(percent/100)
  beta <- matrix(delta,1L,3L,dimnames=list(x$qtl_id,names(delta)))
  plant_loci(x,beta,percent/100,x$geno[x$qtl,] %o% delta)
}

fit_reg_stage <- function(y, tt, Q, method) {
  stopifnot(length(method)==1L, method %in% c("P1","P2","P3"))
  y <- as.matrix(y)
  tt <- as.numeric(tt)
  ids <- colnames(y)
  nt <- nrow(y)
  n <- ncol(y)
  stopifnot(!is.null(ids), !anyDuplicated(ids), length(tt)==nt,
            all(is.finite(y)), all(is.finite(tt)), nt>=5L, all(diff(tt)>0))
  if (!is.null(Q) && !is.null(rownames(Q))) {
    stopifnot(!anyDuplicated(rownames(Q)), setequal(rownames(Q),ids))
    Q <- Q[match(ids,rownames(Q)),,drop=FALSE]
  }
  strata <- if(is.null(Q)) rep.int(1,n) else as.numeric(Q)
  stopifnot(length(strata)==n,all(is.finite(strata)))
  groups <- split(seq_len(n),strata)
  stopifnot(all(lengths(groups)>=5L))
  span <- diff(range(tt))
  x <- (tt-tt[1])/span
  I <- diag(nt)

  batch <- function(Y, lo, hi, centre, W, lambda, pooled=FALSE) {
    nb <- if(pooled) 13L else 9L
    nc <- if(pooled) 31L else 25L
    b <- seq(lo[2],hi[2],length.out=nb)
    ct <- seq(lo[3],hi[3],length.out=nc)
    bg <- rep(b, each=nc)
    cg <- rep(ct, times=nb)
    funcs <- plogis(t((outer(x,cg,"-")))*exp(bg))
    wy <- W %*% Y
    sws <- rowSums((funcs %*% W)*funcs) + lambda[1]
    swy <- funcs %*% wy + lambda[1]*centre[1]
    a <- swy/sws
    a[a<lo[1]] <- lo[1]
    a[a>hi[1]] <- hi[1]
    rss <- a*(a*sws-2*swy) + lambda[2]*(bg-centre[2])^2 + lambda[3]*(cg-centre[3])^2
    splitpt <- (nb%/%2L)*nc
    best <- max.col(-t(rss),ties.method="first")
    low <- max.col(-t(rss[seq_len(splitpt),,drop=FALSE]),ties.method="first")
    high <- splitpt+max.col(-t(rss[-seq_len(splitpt),,drop=FALSE]),ties.method="first")
    starts <- rbind(best,ifelse(best<=splitpt,high,low))
    ctrl <- list(maxit=100L, factr=1e5, pgtol=1e-9)
    one <- function(i) {
      v <- wy[,i]
      prev <- NULL
      last <- NULL
      f <- function(z) {
        if (!identical(z,prev)) {
          rate <- exp(z[1])
          h <- rate*(x-z[2])
          s <- plogis(h)
          ws <- drop(W %*% s)
          den <- sum(s*ws)+lambda[1]
          num <- sum(v*s)+lambda[1]*centre[1]
          A <- min(hi[1],max(lo[1],num/den))
          d <- 2*A*s*(1-s)*(A*ws-v)
          p <- z-centre[-1]
          l <- lambda[-1]*p
          last <<- list(value=A*(A*den-2*num)+sum(p*l),
                        grad=c(sum(d*h),-rate*sum(d))+2*l,A=A)
          prev <<- z
        }
        last
      }
      bestval <- Inf
      pars <- rep(NA_real_,3L)
      for (j in starts[,i]) {
        opt <- tryCatch(optim(c(bg[j],cg[j]),function(z) f(z)$value,
                        function(z) f(z)$grad,method="L-BFGS-B",
                        lower=lo[-1], upper=hi[-1], control=ctrl),
                        error=function(e) NULL)
        if (!is.null(opt) && opt$convergence==0L && is.finite(opt$value) &&
            opt$value<bestval) {
          bestval <- opt$value
          pars <- c(f(opt$par)$A,opt$par)
        }
      }
      if (!is.finite(bestval)) {
        j <- starts[1L,i]
        alt <- tryCatch(nlminb(c(bg[j],cg[j]),function(z) f(z)$value,
                         function(z) f(z)$grad,lower=lo[-1],upper=hi[-1]),
                         error=function(e) NULL)
        if (!is.null(alt) && alt$convergence==0L && is.finite(alt$objective))
          pars <- c(f(alt$par)$A,alt$par)
      }
      pars
    }
    t(vapply(seq_len(ncol(Y)),one,numeric(3)))
  }

  pilot <- lapply(groups,function(ix) {
    yy <- y[,ix,drop=FALSE]
    meanY <- rowMeans(yy)
    scaleA <- max(meanY,1e-6)
    m <- drop(batch(matrix(meanY,nt,1L),
                    c(.05*scaleA,log(.1),-.5),c(4*scaleA,log(100),1.5),
                    numeric(3),I,numeric(3),TRUE))
    if (!all(is.finite(m))) stop("No converged pooled Logistic fit")
    rate <- exp(m[2])
    h <- rate*(x-m[3])
    s <- plogis(h)
    ds <- m[1]*s*(1-s)
    J <- cbind(s,ds*h,-rate*ds)
    qrj <- qr(J)
    if (qrj$rank<3L) stop("Rank-deficient pooled Logistic Jacobian")
    yc <- yy-meanY
    projected <- qr.coef(qrj,yc)
    spread <- apply(projected,1L,mad)
    width <- pmax(c(.25*m[1],log(1.5),.1),
                  pmin(3*spread,c(1.5*m[1],log(4),.5)))
    lo <- m-width
    lo[1] <- max(.1*m[1],lo[1])
    hi <- m+width
    Z <- qr.Q(qrj,complete=TRUE)[,-(1:3),drop=FALSE]
    list(ix=ix,m=m,lo=lo,hi=hi,J=J,Z=Z,df=length(ix)-1L,
         scatter=tcrossprod(crossprod(Z,yc)),C=tcrossprod(yc)/(length(ix)-1L))
  })
  phi <- 0
  sig2 <- NA_real_
  W <- I
  dvar <- rep(NA_real_,3L)
  if (method!="P1") {
    nu <- (nt-3L)*(n-length(groups))
    R <- function(r) toeplitz(r^(0:(nt-1L)))
    profile <- function(r,variance=FALSE) {
      V <- R(r)
      total <- 0
      ld <- 0
      for (p in pilot) {
        ch <- chol(crossprod(p$Z,V %*% p$Z))
        ld <- ld+2*p$df*sum(log(diag(ch)))
        total <- total+sum(chol2inv(ch)*p$scatter)
      }
      if (variance) return(total/nu)
      ld + nu*log(total/nu)
    }
    phi <- optimize(profile,c(-.9,.9),tol=1e-5)$minimum
    sig2 <- profile(phi,TRUE)
    stopifnot(is.finite(sig2),sig2>0)
    W <- chol2inv(chol(R(phi)))
    if (method=="P3") {
      dv <- vapply(pilot,function(p) {
        V <- chol2inv(chol(crossprod(p$J,W%*%p$J)))
        H <- V %*% crossprod(p$J,W)
        observed <- H %*% p$C %*% t(H)
        p$df*diag(observed-sig2*V)/c(p$m[1]^2,1,1)
      },numeric(3))
      dvar <- pmax(rowSums(dv)/(n-length(groups)),c(.05,.10,.04)^2)
    }
  }

  val <- matrix(NA_real_,n,3L)
  boundary <- rep(NA,n)
  for (p in pilot) {
    penalty <- if (method=="P3") sig2/(dvar*c(p$m[1]^2,1,1)) else numeric(3)
    fit <- batch(y[,p$ix,drop=FALSE],p$lo,p$hi,p$m,W,penalty)
    val[p$ix,] <- fit
    b <- t(fit)
    eps <- 1e-6*(p$hi-p$lo)
    boundary[p$ix] <- colSums((b-p$lo<=eps)|(p$hi-b<=eps))>0
  }
  ok <- apply(is.finite(val),1L,all)
  est <- data.frame(A=val[,1],k=exp(val[,2])/span,t0=tt[1]+span*val[,3],row.names=ids)
  list(est=est,status=if(all(ok)) "ok" else "partial",
       boundary=boundary,phi=phi,residual_variance=sig2,prior_variances=dvar,
       limits=lapply(pilot,function(p)cbind(lo=p$lo,centre=p$m,hi=p$hi)))
}

check_six_dependencies <- function() {
  for (pkg in c("mixFunMap","data.table","GMMAT","processx"))
    if (!requireNamespace(pkg, quietly=TRUE)) stop("Missing R package ", pkg)
  version <- assert_v3()
  spec <- gemma_command()
  test <- processx::run(spec$exe,c(spec$prefix,"-h"),error_on_status=FALSE,
                        windows_hide_window=TRUE,timeout=60)
  if (test$status!=0L || !grepl("GEMMA",paste(test$stdout,test$stderr),ignore.case=TRUE))
    stop("GEMMA failed its startup check. Check GEMMA_PATH and, on Windows, GEMMA_WSL_DISTRO. ",test$stderr)
  invisible(version)
}

gemma_command <- function(folder=NULL) {
  exe <- Sys.getenv("GEMMA_PATH","gemma")
  if (.Platform$OS.type!="windows") {
    path <- if (grepl("/",exe,fixed=TRUE) && file.exists(exe)) normalizePath(exe) else unname(Sys.which(exe))
    if (!nzchar(path) || file.access(path,1L)!=0) stop("No GEMMA executable found. Set GEMMA_PATH or put gemma on PATH.")
    return(list(exe=path,prefix=character()))
  }
  distro <- Sys.getenv("GEMMA_WSL_DISTRO")
  args <- if(nzchar(distro)) c("-d",distro) else character()
  if (!is.null(folder)) {
    p <- normalizePath(folder,winslash="/",mustWork=TRUE)
    if (!grepl("^[A-Za-z]:/",p)) stop("The WSL bridge requires a local working directory.")
    args <- c(args,"--cd",paste0("/mnt/",tolower(substr(p,1,1)),substring(p,3)))
  }
  list(exe="wsl.exe",prefix=c(args,"--exec","/usr/bin/env","OPENBLAS_NUM_THREADS=1",
        "OMP_NUM_THREADS=1","MKL_NUM_THREADS=1","LC_ALL=C",exe))
}

scan_mixfunmap_benchmark <- function(sim, cfg, verbose = FALSE) {
  if (!requireNamespace("mixFunMap", quietly = TRUE)) stop("mixFunMap must be installed or loaded.", call. = FALSE)
  adjustment <- benchmark_adjustment_inputs(sim, method = "mixfunmap")
  settings <- cfg$mixfunmap
  association_test <- settings$association_test %||% "wald"
  refresh_dual_tests <- isTRUE(settings$refresh_p3d_tests) ||
    identical(association_test, "p3d_lrt")
  scan_test <- if (refresh_dual_tests) "p3d_lrt" else association_test
  total_clock <- proc.time()[["elapsed"]]

  null_clock <- proc.time()[["elapsed"]]
  fit <- mixFunMap::fit_fixed_tau_retry(
    list(pheno=sim$pheno, index=sim$index, Q=adjustment$Q, K=adjustment$K,
         tau2=sim$truth$tau2_fit), settings, verbose)
  retried <- attr(fit,"fixed_tau_diagnostics")$retried
  null_runtime <- proc.time()[["elapsed"]] - null_clock

  scan_once <- function(max_outer_snp, geno = sim$geno) {
    mixFunMap::qkfunmap_scan(
      fit_null = fit, geno = geno, cores = 1L,
      max_outer_snp = max_outer_snp, fix_tau3 = FALSE,
      tol_theta = settings$tol_theta,
      test = scan_test,
      solver = fit$solver %||% settings$solver
    )
  }
  scan_clock <- proc.time()[["elapsed"]]
  scan <- scan_once(settings$max_outer_snp)
  beta <- as.data.frame(scan$beta)
  primary_pval_name <- if (identical(association_test, "p3d_lrt")) {
    "lrt_pval"
  } else {
    "wald_pval"
  }
  primary_pval <- beta[[primary_pval_name]]
  valid_fraction <- mean(
    is.finite(primary_pval) & primary_pval > 0 & primary_pval <= 1 &
      beta$converged > 0
  )
  outer_converged_fraction <- mean(beta$outer_converged > 0)
  if (!is.finite(valid_fraction) || valid_fraction < cfg$min_valid_fraction ||
      !is.finite(outer_converged_fraction) ||
      outer_converged_fraction < cfg$min_valid_fraction) {
    retry_marker <- !(
      is.finite(primary_pval) & primary_pval > 0 & primary_pval <= 1 &
        beta$converged > 0 & beta$outer_converged > 0
    )
    if (any(retry_marker)) {
      retry_scan <- scan_once(
        settings$retry_max_outer_snp,
        geno = sim$geno[retry_marker, , drop = FALSE]
      )
      retry_beta <- as.data.frame(retry_scan$beta)
      beta[match(rownames(retry_beta), rownames(beta)), names(retry_beta)] <-
        retry_beta
      scan$beta <- as.matrix(beta)
      primary_pval <- beta[[primary_pval_name]]
    }
    retried <- TRUE
  }
  scan_runtime <- proc.time()[["elapsed"]] - scan_clock
  total_runtime <- proc.time()[["elapsed"]] - total_clock

  stat_name <- paste0(
    if (identical(association_test, "p3d_lrt")) "lrt" else "wald",
    fit$mean$npar, "df"
  )
  wald_name <- paste0("wald", fit$mean$npar, "df")
  lrt_name <- paste0("lrt", fit$mean$npar, "df")
  map <- sim$marker_map[match(rownames(beta), sim$marker_map$marker), , drop = FALSE]
  out <- data.frame(
    marker = rownames(beta), chr = map$chr, pos = map$pos,
    stat = beta[[stat_name]], df = fit$mean$npar,
    pval = beta[[primary_pval_name]],
    wald_stat = beta[[wald_name]], wald_pval = beta$wald_pval,
    lrt_stat = beta[[lrt_name]], lrt_pval = beta$lrt_pval,
    association_test = association_test,
    converged = isTRUE(fit$usable) & beta$converged > 0,
    outer_converged = beta$outer_converged > 0,
    runtime_sec = total_runtime, method = "mixfunmap",
    null_runtime_sec = null_runtime, scan_runtime_sec = scan_runtime,
    beta[, grepl("^beta", names(beta)), drop = FALSE],
    stringsAsFactors = FALSE, check.names = FALSE
  )
  outer <- setNames(rep(settings$max_outer_snp,nrow(out)),out$marker)
  if (exists("retry_marker",inherits=FALSE)) outer[retry_marker] <- settings$retry_max_outer_snp
  attr(out,"outer") <- outer
  attr(out, "fit") <- fit
  attr(out, "scan") <- scan
  attr(out, "scan_test") <- scan_test
  attr(out, "primary_association_test") <- association_test
  attr(out, "p3d_likelihood_refreshed") <- refresh_dual_tests
  attr(out, "retried") <- retried
  out
}

rr_lower <- lower.tri(matrix(0, 3L, 3L), diag = TRUE)
rr_matrix <- function(x) {
  a <- matrix(0, 3L, 3L)
  a[rr_lower] <- x
  a + t(a) - diag(diag(a))
}

rr_factor <- function(x) {
  a <- matrix(0, 3L, 3L)
  a[rr_lower] <- x
  a
}

rr_psd <- function(a, floor = 0) {
  e <- eigen(a, symmetric = TRUE)
  tcrossprod(sweep(e$vectors, 2L, sqrt(pmax(e$values, floor)), "*"))
}

rr_inverse <- function(a) {
  l11 <- sqrt(a[, 1L])
  l21 <- a[, 2L] / l11
  l31 <- a[, 3L] / l11
  l22 <- sqrt(a[, 4L] - l21^2)
  l32 <- (a[, 5L] - l21*l31) / l22
  l33 <- sqrt(a[, 6L] - l31^2 - l32^2)
  i11 <- 1/l11
  i22 <- 1/l22
  i33 <- 1/l33
  i21 <- -l21*i11*i22
  i32 <- -l32*i22*i33
  i31 <- -(l31*i11 + l32*i21)*i33
  list(inv = cbind(i11^2 + i21^2 + i31^2, i21*i22 + i31*i32, i31*i33,
                   i22^2 + i32^2, i32*i33, i33^2),
       logdet = 2*(log(l11) + log(l22) + log(l33)))
}

rr_mv <- function(a, x) {
  cbind(a[,1L]*x[,1L] + a[,2L]*x[,2L] + a[,3L]*x[,3L],
        a[,2L]*x[,1L] + a[,4L]*x[,2L] + a[,5L]*x[,3L],
        a[,3L]*x[,1L] + a[,5L]*x[,2L] + a[,6L]*x[,3L])
}

rr_outer <- function(x) {
  cbind(x[,1L]^2, x[,2L]*x[,1L], x[,3L]*x[,1L],
        x[,2L]^2, x[,3L]*x[,2L], x[,3L]^2)
}

rr_align <- function(axis, samples, label) {
  if (is.null(axis) || anyNA(axis) || anyDuplicated(axis) ||
      length(axis) != length(samples) || anyNA(match(samples, axis)))
    stop("RR: mismatching sample IDs for ", label, call. = FALSE)
  match(samples, axis)
}

rr_prepare <- function(sim) {
  yy <- as.matrix(sim$pheno)
  id <- colnames(yy)
  if (is.null(id) || anyNA(id) || anyDuplicated(id) || !all(is.finite(yy)))
    stop("RR needs a finite phenotype matrix with unique sample IDs.", call. = FALSE)
  index <- as.numeric(sim$index)
  nt <- nrow(yy)
  if (length(index) != nt || nt < 4L || any(!is.finite(index)) || anyDuplicated(index))
    stop("RR needs at least four distinct observed times.", call. = FALSE)
  if (length(sim$scenario) != 1L || !sim$scenario %in% c("none","Q","K","QK"))
    stop("Unknown RR adjustment scenario.", call. = FALSE)
  has_k <- sim$scenario %in% c("K","QK")
  x <- matrix(1, length(id), 1L)
  if (sim$scenario %in% c("Q","QK")) {
    q <- as.matrix(sim$Q)
    x <- cbind(x, q[rr_align(rownames(q), id, "Q"), , drop = FALSE])
  }
  fixed <- qr(x)
  if (fixed$rank != ncol(x) || nrow(x) - fixed$rank < 4L)
    stop("RR fixed effects are rank deficient or too few error contrasts remain.", call. = FALSE)
  h <- qr.Q(fixed, complete = TRUE)[, -seq_len(fixed$rank), drop = FALSE]
  lambda <- numeric(ncol(h))
  if (has_k) {
    k <- as.matrix(sim$K)
    k <- k[rr_align(rownames(k), id, "K rows"), rr_align(colnames(k), id, "K columns")]
    if (any(!is.finite(k)) || max(abs(k - t(k))) > 1e-8*max(1,max(abs(k))))
      stop("RR needs a finite symmetric K.", call. = FALSE)
    eig <- eigen(crossprod(h, k %*% h), symmetric = TRUE)
    if (min(eig$values) < -1e-7*max(1, max(eig$values)))
      stop("K is indefinite on the REML contrast space.", call. = FALSE)
    lambda <- pmax(eig$values, 0)
    if (diff(range(lambda)) < 1e-8*max(1, max(lambda)))
      stop("RR cannot distinguish the two random regressions for this K.", call. = FALSE)
    h <- h %*% eig$vectors
  }
  t_std <- 2*(index - min(index))/diff(range(index)) - 1
  b <- cbind(1, t_std, (3*t_std^2 - 1)/2)
  qb <- qr(b)
  basis <- qr.Q(qb, complete = TRUE)
  y <- crossprod(h, t(yy)) %*% basis
  scale <- sqrt(mean(y^2))
  if (!is.finite(scale) || scale <= 0) stop("RR phenotype has zero residual variance.")
  y <- y/scale
  geno <- as.matrix(sim$geno)
  geno <- geno[, rr_align(colnames(geno), id, "genotypes"), drop = FALSE]
  if (is.null(rownames(geno)) || anyNA(rownames(geno)) || anyDuplicated(rownames(geno)))
    stop("RR needs unique marker identifiers.")
  list(h = h, lambda = lambda, y = y[,1:3,drop=FALSE],
       orth_ss = sum(y[,-(1:3),drop=FALSE]^2), orth_df = (nt - 3L)*ncol(h),
       scale = scale, b = b, rinv = backsolve(qr.R(qb), diag(3L)),
       geno = geno, has_k = has_k)
}

rr_independent <- function(d) {
  r <- nrow(d$y)
  e <- eigen(crossprod(d$y)/r, symmetric = TRUE)
  s <- d$orth_ss/d$orth_df
  for (j in order(e$values)) {
    if (e$values[j] >= s) break
    pooled <- e$values <= e$values[j]
    s <- (d$orth_ss + r*sum(e$values[pooled]))/(d$orth_df + r*sum(pooled))
  }
  if (!is.finite(s) || s <= 1e-12) stop("RR residual variance is degenerate.")
  cmat <- tcrossprod(sweep(e$vectors, 2L, sqrt(pmax(e$values - s, 0)), "*"))
  list(C = cmat, G = matrix(0,3L,3L), s = s, converged = TRUE,
       status = "closed form", kkt = 0, iterations = 0L)
}

rr_fit_null <- function(d) {
  initial <- rr_independent(d)
  if (!d$has_k) return(initial)
  r <- nrow(d$y)
  orth_df <- d$orth_df
  z <- d$y
  lambda <- d$lambda
  lin <- cbind(1, lambda)
  mom <- qr.solve(lin, rr_outer(z))
  floor <- 0.025
  c0 <- rr_psd(rr_matrix(mom[1L,]) - diag(initial$s,3L), floor)
  g0 <- rr_psd(rr_matrix(mom[2L,]), floor)
  start <- c(t(chol(c0))[rr_lower], t(chol(g0))[rr_lower], log(initial$s))
  last_par <- NULL
  last_out <- NULL
  evaluate <- function(par) {
    if (identical(par,last_par)) return(last_out)
    lc <- rr_factor(par[1:6])
    lg <- rr_factor(par[7:12])
    cmat <- tcrossprod(lc)
    gmat <- tcrossprod(lg)
    s <- exp(par[13L])
    w <- tcrossprod(lambda, gmat[rr_lower])
    w <- sweep(w, 2L, (cmat + diag(s,3L))[rr_lower], "+")
    dec <- rr_inverse(w)
    v <- rr_mv(dec$inv,z)
    obj <- (sum(dec$logdet) + sum(v*z) + orth_df*log(s) + d$orth_ss/s)/(2*r)
    score <- dec$inv - rr_outer(v)
    dc <- rr_matrix(colMeans(score)/2)
    dg <- rr_matrix(drop(crossprod(lambda,score))/(2*r))
    ds <- sum(diag(dc)) + (orth_df - d$orth_ss/s)/(2*r*s)
    grad <- c(2*(dc %*% lc)[rr_lower], 2*(dg %*% lg)[rr_lower], ds*s)
    last_par <<- par
    last_out <<- list(obj = obj, grad = grad, dc = dc, dg = dg, ds = ds,
                      C = cmat, G = gmat, s = s)
    last_out
  }
  objective <- function(par) evaluate(par)$obj
  gradient <- function(par) evaluate(par)$grad
  fit <- function(p) nlminb(p, objective, gradient,
    lower = c(rep(-Inf,12L),log(1e-10)), upper = c(rep(Inf,12L),log(100)),
    control = list(iter.max = 180L, eval.max = 260L, rel.tol = 1e-10))
  check <- function(o) {
    max(abs(o$C - rr_psd(o$C - o$dc)), abs(o$G - rr_psd(o$G - o$dg)), abs(o$ds*o$s))
  }
  sol <- fit(start)
  o <- evaluate(sol$par)
  kkt <- check(o)
  if (kkt > 5e-4) {
    c1 <- rr_psd(o$C - o$dc, 1e-4)
    g1 <- rr_psd(o$G - o$dg, 1e-4)
    alt <- fit(c(t(chol(c1))[rr_lower], t(chol(g1))[rr_lower], log(o$s)))
    o2 <- evaluate(alt$par)
    k2 <- check(o2)
    if (o2$obj < o$obj || (abs(o2$obj-o$obj) < 1e-8 && k2 < kkt)) {
      sol <- alt
      o <- o2
      kkt <- k2
    }
  }
  list(G = o$G, C = o$C, s = o$s, converged = is.finite(kkt) && kkt <= 5e-4,
       status = sol$message, kkt = kkt, iterations = sol$iterations)
}

rr_scan <- function(d, fit) {
  w <- tcrossprod(d$lambda, fit$G[rr_lower])
  w <- sweep(w, 2L, (fit$C + diag(fit$s,3L))[rr_lower], "+")
  v <- rr_inverse(w)$inv
  geno <- d$geno
  finite <- rowSums(!is.finite(geno)) == 0L
  geno[!finite,] <- 0
  g <- geno %*% d$h
  ss <- rowSums(g^2)
  valid <- finite & ss > 1e-12*pmax(1,rowSums(geno^2))
  marker <- rownames(geno)
  out <- data.frame(marker, pval = NA_real_, converged = FALSE, stat = NA_real_,
    beta0 = NA_real_, beta1 = NA_real_, beta2 = NA_real_,
    invalid_reason = ifelse(!finite, "nonfinite genotype", "no adjusted genotype variation"),
    stringsAsFactors = FALSE)
  if (!fit$converged) {
    out$invalid_reason <- "null REML did not converge"
    return(out)
  }
  if (!any(valid)) return(out)
  g <- g[valid,,drop=FALSE]
  score <- g %*% rr_mv(v, d$y)
  info <- (g^2) %*% v
  cov <- rr_inverse(info)$inv
  beta <- rr_mv(cov, score)
  stat <- rowSums(beta*score)
  ix <- which(valid)
  good <- is.finite(stat) & stat >= -1e-10
  out$invalid_reason[ix] <- "invalid joint information"
  ix <- ix[good]
  stat <- pmax(0,stat[good])
  out$stat[ix] <- stat
  out$pval[ix] <- pchisq(stat, 3L, lower.tail = FALSE)
  out$converged[ix] <- TRUE
  out$invalid_reason[ix] <- NA_character_
  coef <- beta[good,,drop=FALSE] %*% t(d$rinv) * d$scale
  out[ix,c("beta0","beta1","beta2")] <- coef
  out
}

revise_rr <- function(sim) {
  tick <- function() as.numeric(Sys.time())
  t0 <- tick()
  d <- rr_prepare(sim)
  fit <- rr_fit_null(d)
  t1 <- tick()
  scan <- rr_scan(d,fit)
  t2 <- tick()
  causal <- match(sim$qtl_id,scan$marker)
  effect <- rep(NA_real_,nrow(d$b))
  if (length(causal) == 1L && !is.na(causal) && scan$converged[causal]) {
    beta <- as.numeric(unlist(scan[causal,c("beta0","beta1","beta2")], use.names=FALSE))
    effect <- drop(d$b %*% beta)
  }
  canon <- function(a) d$scale^2 * d$rinv %*% a %*% t(d$rinv)
  boundary <- function(a) {
    ev <- eigen(a, symmetric = TRUE, only.values = TRUE)$values
    min(ev) <= 1e-6 * max(1, max(ev))
  }
  diagnostics <- list(null_converged = fit$converged, status = fit$status,
    kkt_residual = fit$kkt, iterations = fit$iterations, n_effective = nrow(d$h),
    boundary_G = if (d$has_k) boundary(fit$G) else NA,
    boundary_C = boundary(fit$C), G = if (d$has_k) canon(fit$G) else NULL,
    C = canon(fit$C), residual_variance = d$scale^2 * fit$s,
    invalid_markers = sum(!scan$converged))
  list(scan = scan, effect = effect, diagnostics = diagnostics,
    timing = c(total_runtime_sec = t2-t0, null_runtime_sec = t1-t0,
               scan_runtime_sec = t2-t1, curve_runtime_sec = NA_real_))
}

revise_parameter_ids <- function(observed, expected, label) {
  if (is.null(observed) || anyNA(observed) || any(!nzchar(observed)) ||
      anyDuplicated(observed) || !setequal(observed, expected)) {
    stop(label, " IDs must be unique and match phenotype IDs.")
  }
  match(expected, observed)
}

revise_parameter_scores <- function(estimates, geno, Q, K, traits = c("A", "k", "t0")) {
  ids <- colnames(geno)
  markers <- rownames(geno)
  n_markers <- length(markers)
  p <- stat <- matrix(NA_real_, n_markers, length(traits), dimnames = list(markers, traits))
  input <- tempfile("revise_param_geno_", fileext = ".tsv")
  output <- tempfile("revise_param_score_", fileext = ".tsv")
  on.exit(unlink(c(input, output)), add = TRUE)
  utils::write.table(cbind(marker = markers, geno), input, quote = FALSE,
                     row.names = FALSE, col.names = FALSE, sep = "\t", na = "NA")
  dat <- data.frame(id = ids)
  covariates <- character()
  if (!is.null(Q)) {
    covariates <- paste0("q", seq_len(ncol(Q)))
    dat[covariates] <- Q
  }
  fixed <- if (length(covariates)) stats::reformulate(covariates, response = "y") else y ~ 1
  audit <- data.frame(parameter = traits, optimizer = NA_character_, fallback = FALSE,
                      dispersion = NA_real_, kinship_variance = NA_real_, n_valid = 0L,
                      primary_error = NA_character_, error = NA_character_, warnings = NA_character_,
                      null_sec = 0, score_sec = 0)
  for (j in seq_along(traits)) {
    dat$y <- estimates[[traits[j]]]
    if (diff(range(dat$y)) <= 1e-12 * max(1, max(abs(dat$y)))) {
      audit$error[j] <- "Constant parameter phenotype"
      next
    }
    warnings <- character()
    attempt <- function(optimizer) {
      phase <- "null_sec"
      start <- proc.time()[["elapsed"]]
      on.exit({
        audit[[phase]][j] <<- audit[[phase]][j] + proc.time()[["elapsed"]] - start
      })
      fit <- GMMAT::glmmkin(fixed = fixed, data = dat, kins = K, id = "id",
                            family = stats::gaussian(), method = "REML", method.optim = optimizer,
                            maxiter = 200L, tol = 1e-5, verbose = FALSE)
      if (!isTRUE(fit$converged)) stop("GMMAT null model did not converge.")
      dispersion <- unname(fit$theta["dispersion"])
      if (!is.null(K) && (!is.finite(dispersion) || dispersion <= 1e-10)) {
        stop("GMMAT Gaussian residual dispersion at boundary.")
      }
      fit_ids <- unique(as.character(fit$id_include))
      select <- revise_parameter_ids(fit_ids, ids, "GMMAT fitted sample")
      audit$null_sec[j] <<- audit$null_sec[j] + proc.time()[["elapsed"]] - start
      phase <- "score_sec"
      start <- proc.time()[["elapsed"]]
      if (file.exists(output)) unlink(output)
      GMMAT::glmm.score(obj = fit, infile = input, outfile = output, center = TRUE,
                        select = select, nperbatch = min(100L, n_markers),
                        infile.nrow = n_markers, infile.nrow.skip = 0L, infile.sep = "\t",
                        infile.na = "NA", infile.ncol.skip = 1L, infile.ncol.print = 1L,
                        infile.header.print = "SNP", ncores = 1L, verbose = FALSE)
      score <- utils::read.delim(output, check.names = FALSE,
                                colClasses = c(SNP = "character"), stringsAsFactors = FALSE)
      ord <- revise_parameter_ids(score$SNP, markers, "GMMAT score marker")
      score <- score[ord, , drop = FALSE]
      valid <- is.finite(score$PVAL) & score$PVAL >= 0 & score$PVAL <= 1 &
        is.finite(score$SCORE) & is.finite(score$VAR) & score$VAR > 0
      if (!any(valid)) stop("GMMAT returned no valid marker scores.")
      list(p = ifelse(valid, score$PVAL, NA_real_),
           stat = ifelse(valid, score$SCORE^2 / score$VAR, NA_real_),
           dispersion = dispersion, kinship = unname(fit$theta["kins1"]))
    }
    for (optimizer in c("AI", "Brent")) {
      audit$fallback[j] <- optimizer == "Brent"
      attempt_result <- tryCatch(withCallingHandlers(attempt(optimizer), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
      if (inherits(attempt_result, "error")) {
        if (optimizer == "AI") audit$primary_error[j] <- conditionMessage(attempt_result)
        else audit$error[j] <- conditionMessage(attempt_result)
        next
      }
      audit$optimizer[j] <- optimizer
      audit$dispersion[j] <- attempt_result$dispersion
      audit$kinship_variance[j] <- attempt_result$kinship
      p[, j] <- attempt_result$p
      stat[, j] <- attempt_result$stat
      audit$n_valid[j] <- sum(is.finite(attempt_result$p))
      break
    }
    if (length(warnings)) audit$warnings[j] <- paste(unique(warnings), collapse = " | ")
  }
  list(p = p, stat = stat, audit = audit)
}

revise_parameter_join <- function(scores) {
  p <- scores$p
  nvalid <- rowSums(is.finite(p))
  minimum <- pmin(p[, 1L], p[, 2L], p[, 3L], na.rm = TRUE)
  minimum[nvalid == 0L] <- NA_real_
  data.frame(marker = rownames(p), pval = pmin(1, 3 * minimum),
             converged = nvalid > 0L, complete = nvalid == 3L, p_A = p[, 1L], p_k = p[, 2L],
             p_t0 = p[, 3L], stat_A = scores$stat[, 1L], stat_k = scores$stat[, 2L],
             stat_t0 = scores$stat[, 3L], n_parameter_valid = nvalid,
             n_parameter_tests = 3L, row.names = NULL)
}

revise_parameter <- function(sim) {
  start <- proc.time()[["elapsed"]]
  traits <- c("A", "k", "t0")
  pheno <- as.matrix(sim$pheno)
  ids <- colnames(pheno)
  revise_parameter_ids(ids, ids, "Phenotype")
  genotype <- as.matrix(sim$geno)
  order <- revise_parameter_ids(colnames(genotype), ids, "Genotype")
  geno <- genotype[, order, drop = FALSE]
  markers <- rownames(geno)
  revise_parameter_ids(markers, markers, "Genotype marker")
  if (any(!is.finite(geno))) stop("Non-finite genotype dosage.")
  scenario <- match.arg(sim$scenario, c("none", "Q", "K", "QK"))
  Q <- K <- NULL
  if (scenario %in% c("Q", "QK")) {
    Q <- as.matrix(sim$Q)
    Q <- Q[revise_parameter_ids(rownames(Q), ids, "Q"), , drop = FALSE]
    if (any(!is.finite(Q))) stop("Non-finite Q adjustment.")
  }
  if (scenario %in% c("K", "QK")) {
    K <- as.matrix(sim$K)
    K <- K[revise_parameter_ids(rownames(K), ids, "K row"),
           revise_parameter_ids(colnames(K), ids, "K column"), drop = FALSE]
    if (any(!is.finite(K)) || !isSymmetric(K, tol = 1e-9)) stop("Invalid kinship matrix.")
  }
  curve_start <- proc.time()[["elapsed"]]
  stage <- fit_reg_stage(pheno, sim$index, Q, "P3")
  curve_sec <- proc.time()[["elapsed"]] - curve_start
  est <- as.data.frame(stage$est)
  stopifnot(identical(rownames(est), ids), all(traits %in% names(est)))
  keep <- rowSums(is.finite(as.matrix(est[, traits, drop = FALSE]))) == 3L
  stopifnot(all(est$A[keep] > 0), all(est$k[keep] > 0))
  individuals <- data.frame(est, id = ids, valid = as.logical(keep), boundary = stage$boundary)
  n_eff <- sum(keep)
  selected <- est[keep, traits, drop = FALSE]
  if (!is.null(Q)) Q <- Q[keep, , drop = FALSE]
  if (!is.null(K)) K <- K[keep, keep, drop = FALSE]
  reason <- NA_character_
  if (n_eff < ceiling(ncol(pheno) * 0.8)) {
    reason <- "insufficient_effective_n"
  } else {
    design <- matrix(1, n_eff, 1L)
    if (!is.null(Q)) design <- cbind(design, Q)
    if (qr(design)$rank != ncol(design)) reason <- "rank_deficient_fixed_design"
  }
  if (is.na(reason)) {
    scores <- revise_parameter_scores(selected, geno[, keep, drop = FALSE], Q, K)
    if (all(!is.finite(scores$p))) reason <- "all_parameter_scans_failed"
  } else {
    empty <- matrix(NA_real_, nrow(geno), 3L, dimnames = list(markers, c("A", "k", "t0")))
    scores <- list(p = empty, stat = empty, audit = data.frame(
      parameter = colnames(empty), optimizer = NA_character_, fallback = FALSE,
      dispersion = NA_real_, kinship_variance = NA_real_, n_valid = 0L, primary_error = NA_character_,
      error = reason, warnings = NA_character_, null_sec = 0, score_sec = 0))
  }
  scan <- revise_parameter_join(scores)
  diagnostics <- list(n_effective = n_eff, n_planned = ncol(pheno),
                      failure_fraction = mean(!keep),
                      boundary_fraction = if (n_eff) mean(stage$boundary[keep]) else NA_real_,
                      stage = stage[c("status", "phi", "residual_variance", "prior_variances", "limits")],
                      reason = reason, individual = individuals, parameter_audit = scores$audit)
  timing <- c(total_runtime_sec = proc.time()[["elapsed"]] - start,
              null_runtime_sec = sum(scores$audit$null_sec),
              scan_runtime_sec = sum(scores$audit$score_sec), curve_runtime_sec = curve_sec)
  list(scan = scan, effect = NULL, diagnostics = diagnostics, timing = timing)
}

fig3_effect_traits <- c("A", "K", "T0")

fig3_effect_ids <- function(observed, expected, label) {
  if (is.null(observed) || anyNA(observed) || any(!nzchar(observed)) ||
      anyDuplicated(observed) || !setequal(observed, expected)) {
    stop("Invalid or unmatched ", label, " IDs.")
  }
  match(expected, observed)
}

fig3_effect_inputs <- function(sim, causal_ids, individual) {
  y <- as.matrix(sim$pheno)
  ids <- colnames(y)
  fig3_effect_ids(ids, ids, "phenotype")
  t <- sim$index
  if (length(t) != nrow(y) || length(t) < 3L || any(!is.finite(t)) || any(diff(t) <= 0))
    stop("Invalid visit grid.")
  g <- as.matrix(sim$geno)
  markers <- rownames(g)
  fig3_effect_ids(markers, markers, "genotype marker")
  if (!length(causal_ids) || anyNA(causal_ids) || anyDuplicated(causal_ids) ||
      !all(causal_ids %in% markers)) stop("Unmatched or duplicated requested markers.")
  G <- t(g[causal_ids, fig3_effect_ids(colnames(g), ids, "genotype"), drop = FALSE])
  if (any(!is.finite(G))) stop("Nonfinite genotype dosage.")
  X <- matrix(1, length(ids), 1, dimnames = list(ids, "(Intercept)"))
  scenario <- match.arg(sim$scenario, c("none", "Q", "K", "QK"))
  if (scenario %in% c("Q", "QK")) {
    Q <- as.matrix(sim$Q)
    X <- cbind(X, Q[fig3_effect_ids(rownames(Q), ids, "Q"), , drop = FALSE])
    if (any(!is.finite(X))) stop("Nonfinite covariate.")
  }
  K <- NULL
  if (scenario %in% c("K", "QK")) {
    K <- as.matrix(sim$K)
    K <- K[fig3_effect_ids(rownames(K), ids, "kinship row"),
           fig3_effect_ids(colnames(K), ids, "kinship column"), drop = FALSE]
    if (any(!is.finite(K)) || !isSymmetric(K, tol = 1e-9)) stop("Invalid kinship matrix.")
    ev <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
    if (min(ev) < -1e-9 * max(1, max(abs(ev)))) stop("Indefinite kinship matrix.")
  }
  individual <- individual[fig3_effect_ids(as.character(individual$id), ids, "stage-one"),
                           , drop = FALSE]
  theta <- as.matrix(individual[, c("A", "k", "t0")])
  colnames(theta) <- fig3_effect_traits
  if (anyNA(individual$valid) || any(!is.finite(theta[individual$valid, , drop = FALSE])))
    stop("Inconsistent stage-one fit diagnostics.")
  list(y = y, time = t, G = G, X = X, K = K, theta = theta, individual = individual)
}

fig3_effect_gls <- function(y, X, G, D, sigma2, tau, K) {
  n <- length(y)
  diagonal <- sigma2 + D
  V <- diag(diagonal, n)
  if (!is.null(K) && tau != 0) V <- V + tau * K
  sd <- sqrt(diag(V))
  if (any(!is.finite(sd) | sd <= 0)) stop("invalid_variance_diagonal")
  L <- t(chol(V / tcrossprod(sd)))
  z <- forwardsolve(L, cbind(X, y, G) / sd)
  p <- ncol(X)
  xqr <- qr(z[, seq_len(p), drop = FALSE])
  if (xqr$rank != p || n <= p) stop("rank_deficient_fixed_design")
  z <- qr.resid(xqr, z[, (p + 1L):ncol(z), drop = FALSE])
  residual_g <- z[, -1L, drop = FALSE]
  I <- colSums(residual_g^2)
  U <- drop(crossprod(residual_g, z[, 1L]))
  tol <- 1e-14 * colSums(forwardsolve(L, G / sd)^2)
  good <- is.finite(U) & is.finite(I) & I > tol
  list(beta = ifelse(good, U / I, NA_real_), U = U, I = I)
}

fig3_main_effects <- function(d, fit, empty) {
  keep <- which(d$individual$valid)
  K <- if (!is.null(d$K)) d$K[keep, keep, drop = FALSE]
  audit <- fit$diagnostics$parameter_audit
  traits <- c("A", "k", "t0")
  if (anyDuplicated(audit$parameter) || !all(traits %in% audit$parameter))
    stop("Invalid stage-two null-model audit.")
  scan <- fit$scan
  if (is.null(scan$marker) || anyDuplicated(scan$marker) || !all(rownames(empty) %in% scan$marker))
    stop("Invalid stage-two scan marker IDs.")
  rows <- match(rownames(empty), scan$marker)
  beta <- U <- I <- ref <- empty
  reason <- matrix(NA_character_, nrow(empty), ncol(empty), dimnames = dimnames(empty))
  for (j in seq_along(traits)) {
    a <- audit[match(traits[j], audit$parameter), , drop = FALSE]
    s <- a$dispersion
    tau <- if (is.null(K)) 0 else a$kinship_variance
    ref[, j] <- scan[[paste0("stat_", traits[j])]][rows]
    if (!is.finite(s) || s <= 0 || !is.finite(tau) || tau < 0 || a$n_valid == 0L) {
      reason[, j] <- if (!is.na(a$error)) a$error else "invalid_saved_null"
      next
    }
    gls <- tryCatch(fig3_effect_gls(d$theta[keep, j], d$X[keep, , drop = FALSE],
      d$G[keep, , drop = FALSE], 0, s, tau, K), error = identity)
    if (inherits(gls, "error")) {
      reason[, j] <- conditionMessage(gls)
      next
    }
    U[, j] <- gls$U
    I[, j] <- gls$I
    reference <- ref[, j]
    stat <- gls$U * gls$beta
    observed <- is.finite(reference)
    agree <- observed & is.finite(stat) & abs(stat - reference) <= 2e-4 * (1 + reference)
    reason[!observed, j] <- "saved_score_unavailable"
    reason[observed & !agree, j] <- "saved_gmmat_score_mismatch"
    beta[agree, j] <- gls$beta[agree]
  }
  list(beta = beta, diagnostics = list(U = U, I = I, saved_stat = ref, reason = reason,
       n_effective = length(keep), null = audit, dosage = "one unit of input genotype"))
}

gemma_ml_matrix <- function(log, label, dimension) {
  pos <- grep(paste0("^## MLE estimate for ",label," in the null model:[[:space:]]*$"),log)
  if (length(pos)!=1L) stop("Missing or ambiguous ML ",label)
  fields <- strsplit(trimws(sub("^[[:space:]]*##", "", log[pos+seq_len(dimension)])),"[[:space:]]+")
  values <- lapply(fields,as.numeric)
  if (any(!is.finite(unlist(values)))) stop("Nonfinite ML ",label)
  if (all(lengths(values)==dimension)) {
    a <- do.call(rbind,values)
    if (!isSymmetric(unname(a),tol=1e-10)) stop("Asymmetric ML ",label)
    return(a)
  }
  if (!identical(lengths(values),seq_len(dimension))) stop("Invalid ML matrix dimensions: ",label)
  a <- matrix(0,dimension,dimension)
  for (i in seq_len(dimension)) a[i,seq_len(i)] <- values[[i]]
  a[upper.tri(a)] <- t(a)[upper.tri(a)]
  a
}

gemma_check_score <- function(d, scan, log, assoc) {
  audit <- list(ok=FALSE,reason="", reason_class="unverified",
    loglik_ml=NA_real_,loglik_iid=NA_real_,loglik_rebuilt=NA_real_,loglik_tolerance=NA_real_,
    min_eig_vg=NA_real_,min_eig_ve=NA_real_,vg_to_data_scale=NA_real_,
    n_checked=0L, max_abs_p_diff=NA_real_,max_log10p_diff=NA_real_,
    max_beta_error=NA_real_,max_vbeta_error=NA_real_,checked_markers=character())
  tryCatch({
    nt <- nrow(d$y)
    n <- ncol(d$y)
    X <- if (is.null(d$q)) matrix(1,n,1L) else d$q
    xqr <- qr(X)
    if (xqr$rank != ncol(X) || n-xqr$rank<nt) stop("Insufficient residual rank")
    y <- t(d$y)
    iid <- crossprod(qr.resid(xqr,y))/n
    audit$loglik_iid <- -n/2*(nt*(1+log(2*pi))+2*sum(log(diag(chol(iid)))))
    lh <- grep("^## MLE log-likelihood in the null model =",log,value=TRUE)
    if (length(lh)!=1L) stop("Missing or ambiguous ML log likelihood")
    audit$loglik_ml <- as.numeric(sub(".*=[[:space:]]*","",lh))
    if (!is.finite(audit$loglik_ml)) stop("Nonfinite ML log likelihood")
    lt <- 1e-5*max(1,abs(audit$loglik_iid))
    if (audit$loglik_ml + lt < audit$loglik_iid) {
      audit$reason_class <- "failed_likelihood_bound"
      stop("ML below feasible iid fit")
    }

    G <- gemma_ml_matrix(log,"Vg",nt)
    E <- gemma_ml_matrix(log,"Ve",nt)
    audit$min_eig_vg <- min(eigen(G,symmetric=TRUE,only.values=TRUE)$values)
    audit$min_eig_ve <- min(eigen(E,symmetric=TRUE,only.values=TRUE)$values)
    audit$vg_to_data_scale <- max(abs(G))/max(abs(iid))
    if (audit$min_eig_vg < -6e-6*sqrt(sum(G^2))) stop("Indefinite genetic covariance")
    if (audit$min_eig_ve < -6e-6*sqrt(sum(E^2))) stop("Indefinite residual covariance")

    eligible <- which(scan$converged & is.finite(scan$pval))
    if (!length(eligible)) stop("No finite marker score")
    sel <- eligible[unique(round(seq(1,length(eligible),length.out=min(length(eligible),5L))))]
    marks <- scan$marker[sel]
    audit$checked_markers <- marks
    idx <- match(marks,d$markers)
    raw <- match(marks,assoc$rs)
    if (anyNA(idx) || anyNA(raw)) stop("Validation marker absent from input or output")
    L <- qr.Q(xqr,complete=TRUE)[,-seq_len(xqr$rank),drop=FALSE]
    ek <- eigen(crossprod(L,d$kin %*% L),symmetric=TRUE)
    if (min(ek$values) < -1e-8*max(1,max(ek$values))) stop("Indefinite kinship contrasts")
    lambda <- pmax(0,ek$values)
    U <- L %*% ek$vectors
    z <- crossprod(U,y)
    gs <- d$g[idx,,drop=FALSE] %*% U
    tri <- upper.tri(E,diag=TRUE)
    wt <- matrix(0,length(lambda),sum(tri))
    wy <- matrix(0,length(lambda),nt)
    printed_chol <- function(a) tryCatch(chol(a),error=function(e)
      stop("Logged covariance is not positive definite at printed precision"))
    for (i in seq_along(lambda)) {
      ii <- chol2inv(printed_chol(E+lambda[i]*G))
      wt[i,] <- ii[tri]
      wy[i,] <- drop(ii %*% z[i,])
    }
    Kc <- sweep(d$kin,1L,rowMeans(d$kin),"-")
    Kc <- sweep(Kc,2L,colMeans(Kc),"-")
    eig_all <- eigen(Kc,symmetric=TRUE,only.values=TRUE)$values
    ld <- sum(vapply(pmax(0,eig_all),function(a)
      2*sum(log(diag(printed_chol(E+a*G)))),numeric(1)))
    audit$loglik_rebuilt <- -.5*(n*nt*log(2*pi)+ld+sum(z*wy))
    audit$loglik_tolerance <- .001*n*nt + 1e-5*max(1,abs(audit$loglik_ml))
    if (abs(audit$loglik_ml-audit$loglik_rebuilt) > audit$loglik_tolerance) {
      audit$reason_class <- "likelihood_not_reproduced"
      stop("Full ML likelihood is not reproduced from the printed covariances")
    }
    info <- (gs^2) %*% wt
    score <- gs %*% wy
    beta_names <- paste0("beta_",seq_len(nt))
    rc <- which(tri,arr.ind=TRUE)
    cov_names <- paste0("Vbeta_",rc[,1L],"_",rc[,2L])
    if (!all(c(beta_names,cov_names) %in% names(assoc))) stop("Missing GEMMA beta or Vbeta columns")
    differences <- matrix(0,length(sel),4L)
    for (i in seq_along(sel)) {
      a <- matrix(0,nt,nt)
      a[tri] <- info[i,]
      a[lower.tri(a)] <- t(a)[lower.tri(a)]
      vv <- chol2inv(chol(a))
      bb <- drop(vv %*% score[i,])
      test <- sum(bb*score[i,])
      lp <- pchisq(test,nt,lower.tail=FALSE,log.p=TRUE)
      official_p <- assoc$p_score[raw[i]]
      bo <- as.numeric(unlist(assoc[raw[i],beta_names,drop=FALSE],use.names=FALSE))
      vo <- as.numeric(unlist(assoc[raw[i],cov_names,drop=FALSE],use.names=FALSE))
      if (assoc$allele1[raw[i]] != "A") bo <- -bo
      differences[i,] <- c(abs(exp(lp)-official_p),abs(lp/log(10)-log10(official_p)),
        max(abs(bb-bo))/max(1,max(abs(bb))),max(abs(vv[tri]-vo))/max(1e-8,max(abs(vv))))
    }
    maxima <- apply(differences,2L,max)
    audit$n_checked <- length(sel)
    audit$max_abs_p_diff <- maxima[1L]
    audit$max_log10p_diff <- maxima[2L]
    audit$max_beta_error <- maxima[3L]
    audit$max_vbeta_error <- maxima[4L]
    if (any(!is.finite(maxima)) || any(maxima >= c(2e-4,5e-4,2e-4,5e-4))) {
      audit$reason_class <- "score_not_reproduced"
      stop("Independent null-covariance GLS disagrees with GEMMA")
    }
    audit$ok <- TRUE
    audit$reason_class <- "verified"
    audit
  },error=function(e) {audit$reason <- conditionMessage(e); audit})
}

gemma_clock <- function() as.numeric(Sys.time())

gemma_align <- function(ids, target, label) {
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      length(ids) != length(target) || !setequal(ids, target))
    stop("GEMMA: incomplete or duplicated ", label, " identifiers.")
  match(target, ids)
}

gemma_prepare <- function(sim) {
  y <- as.matrix(sim$pheno)
  ids <- colnames(y)
  gemma_align(ids, ids, "phenotype")
  nt <- nrow(y)
  if (nt < 2L || length(sim$index) != nt || any(!is.finite(sim$index)) ||
      any(diff(sim$index) <= 0) || any(!is.finite(y)))
    stop("GEMMA requires a complete finite phenotype matrix on ordered times.")
  g <- as.matrix(sim$geno)
  g <- g[, gemma_align(colnames(g), ids, "genotype"), drop = FALSE]
  markers <- rownames(g)
  gemma_align(markers, markers, "marker")
  if (any(grepl("[[:space:],]", markers)) || !nrow(g) || any(!is.finite(g)) ||
      any(g < 0 | g > 2)) stop("GEMMA requires unambiguous marker IDs and finite [0,2] dosages.")
  kin <- as.matrix(sim$K)
  kin <- kin[gemma_align(rownames(kin), ids, "kinship row"),
             gemma_align(colnames(kin), ids, "kinship column"), drop = FALSE]
  if (any(!is.finite(kin)) || !isSymmetric(kin, tol = 1e-9)) stop("Invalid kinship matrix.")
  if (length(sim$scenario) != 1L || !sim$scenario %in% c("Q", "K", "none", "QK"))
    stop("Unknown V15 scenario.")
  q <- NULL
  if (sim$scenario %in% c("Q", "QK")) {
    q <- as.matrix(sim$Q)
    q <- q[gemma_align(rownames(q), ids, "covariate"), , drop = FALSE]
    if (any(!is.finite(q)) || !ncol(q)) stop("Invalid Q covariates.")
    q <- cbind(intercept = 1, q)
    if (qr(q)$rank != ncol(q)) stop("Rank-deficient GEMMA fixed-effect design.")
  }
  map <- sim$marker_map
  if (is.null(map) || anyDuplicated(map$marker) || !all(c("marker", "chr", "pos") %in% names(map)))
    stop("GEMMA needs an unambiguous SNP map.")
  map <- map[match(markers, map$marker), , drop = FALSE]
  if (anyNA(map) || any(!is.finite(map$pos)) || any(grepl("[[:space:],]", map$chr)))
    stop("GEMMA marker annotation is missing or malformed.")
  list(y = y, g = g, kin = kin, q = q, map = map, ids = ids, markers = markers, nt = nt)
}

gemma_export <- function(d, folder) {
  save_table <- function(x, name) data.table::fwrite(as.data.frame(x), file.path(folder, name),
    sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE, na = "NA", eol = "\n")
  save_table(data.frame(rs = d$markers, counted = "A", other = "G", d$g, check.names = FALSE), "geno.txt")
  save_table(t(d$y), "pheno.txt")
  save_table(d$kin, "kinship.txt")
  if (!is.null(d$q)) save_table(d$q, "covariates.txt")
  save_table(d$map[, c("marker", "pos", "chr")], "annotation.txt")
  save_table(data.frame(sample = d$ids), "samples.txt")
}

gemma_run_cli <- function(folder,n_time,has_q,timeout_sec,profile_args=character()) {
  args <- c("-g","geno.txt","-p","pheno.txt","-a","annotation.txt","-k","kinship.txt",
            if(has_q) c("-c","covariates.txt"),"-lmm","3","-n",as.character(seq_len(n_time)),
            profile_args,"-outdir",".","-o","gemma")
  cmd <- gemma_command(folder)
  if (.Platform$OS.type=="windows") {
    cmd$prefix <- append(cmd$prefix,
      c("/usr/bin/timeout","-k","5s",paste0(timeout_sec,"s")),after=length(cmd$prefix)-1L)
  }
  proc <- processx::run(cmd$exe,c(cmd$prefix,args),wd=folder,
    stdout=file.path(folder,"stdout.log"),stderr=file.path(folder,"stderr.log"),
    error_on_status=FALSE,timeout=timeout_sec+30,windows_hide_window=TRUE)
  list(status=as.integer(proc$status),timed_out=isTRUE(proc$timeout)||proc$status==124L,args=args)
}

gemma_read_log <- function(folder, name) {
  f <- file.path(folder, name)
  if (!file.exists(f)) return(character())
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")
  x <- unlist(strsplit(x, "\r", fixed = TRUE), use.names = FALSE)
  x[!grepl("^\u0008* *[=]* *>? *[0-9]+%|^\u0008+$", x, perl = TRUE)]
}

gemma_output <- function(folder, d, process, stdout, stderr, log) {
  scan <- data.frame(marker = d$markers, pval = NA_real_, converged = FALSE, stat = NA_real_,
                     df = d$nt, allele1 = NA_character_, allele0 = NA_character_,
                     invalid_reason = "filtered_or_missing_in_gemma", stringsAsFactors = FALSE)
  betas <- paste0("beta_", seq_len(d$nt))
  scan[betas] <- rep(list(NA_real_), d$nt)
  messages <- c(stdout, stderr, log)
  warning_lines <- utils::head(unique(grep("warning|failed to converge|not converge|singular|not positive",
                                          messages, ignore.case = TRUE, value = TRUE)), 24L)
  model_error <- grep("gsl (error|domain)|matrix is singular|not positive definite|floating.point exception|numerical (error|failure)",
                      messages, ignore.case = TRUE, value = TRUE)
  hard_numeric <- any(grepl("gsl error|floating.point exception", messages, ignore.case = TRUE))
  status <- "ok"
  reason <- NA_character_
  n_out <- 0L
  a <- NULL
  if (process$timed_out) {
    status <- "timeout"
    reason <- "GEMMA exceeded the configured process timeout"
  } else if (process$status != 0L || hard_numeric) {
    if (!length(model_error) && !process$status %in% c(136L))
      stop("GEMMA process/transport error ", process$status, ": ", paste(tail(messages, 5), collapse = " | "))
    status <- "numerical_failure"
    reason <- if (length(model_error)) tail(model_error, 1L) else "GEMMA terminated with SIGFPE"
  } else {
    f <- file.path(folder, "gemma.assoc.txt")
    if (!file.exists(f)) stop("GEMMA returned success without an association file: ",
                              paste(tail(messages, 5), collapse = " | "))
    a <- data.table::fread(f, data.table = FALSE, showProgress = FALSE, colClasses = c(rs = "character"))
    if (!all(c("rs", "allele1", "allele0", "p_score", betas) %in% names(a)) ||
        anyNA(a$rs) || anyDuplicated(a$rs) || any(!a$rs %in% d$markers))
      stop("Malformed GEMMA association table or unexpected/duplicated marker IDs.")
    col <- match(a$rs, d$markers)
    n_out <- nrow(a)
    if (n_out && !all((a$allele1 == "A" & a$allele0 == "G") | (a$allele1 == "G" & a$allele0 == "A")))
      stop("GEMMA association allele labels differ from the BIMBAM alleles supplied.")
    scan$allele1[col] <- a$allele1
    scan$allele0[col] <- a$allele0
    valid <- is.finite(a$p_score) & a$p_score >= 0 & a$p_score <= 1
    scan$pval[col[valid]] <- a$p_score[valid]
    scan$stat[col[valid]] <- stats::qchisq(a$p_score[valid], df = d$nt, lower.tail = FALSE)
    scan$converged[col[valid]] <- TRUE
    scan$invalid_reason[col] <- ifelse(valid, NA_character_, "nonfinite_or_invalid_score")
    sign <- ifelse(a$allele1 == "A", 1, -1)
    for (key in betas) scan[[key]][col] <- sign * a[[key]]
    if (!all(scan$converged)) {
      status <- if (any(scan$converged)) "partial" else "numerical_failure"
      reason <- "Missing or invalid GEMMA marker scores"
    }
  }
  if (n_out == 0L) scan$invalid_reason <- reason
  list(scan = scan, assoc = a, status = status, reason = reason, n_output = n_out, warnings = warning_lines)
}

gemma_iid_ml <- function(d) {
  x <- if (is.null(d$q)) matrix(1, length(d$ids), 1L) else d$q
  e <- qr.resid(qr(x), t(d$y))
  c <- chol(crossprod(e)/nrow(e))
  -.5*nrow(e)*(ncol(e)*(1+log(2*pi)) + 2*sum(log(diag(c))))
}

gemma_trial_check <- function(d, parsed, log, iid_ll) {
  out <- list(ok = FALSE, reason = parsed$reason, loglik_iid = iid_ll, loglik_ml = NA_real_)
  if (!parsed$status %in% c("ok", "partial")) return(out)
  line <- grep("^## MLE log-likelihood in the null model *=", log, value = TRUE)
  if (length(line) != 1L) stop("Missing or duplicate MLE log-likelihood in GEMMA output.")
  ll <- suppressWarnings(as.numeric(sub(".*= *", "", line)))
  out$loglik_ml <- ll
  if (!is.finite(ll) || ll < iid_ll - max(.001, abs(iid_ll)*1e-5)) {
    out$reason <- "GEMMA null MLE below feasible independent-individual likelihood or nonfinite"
    return(out)
  }
  check <- gemma_check_score(d, parsed$scan, log, parsed$assoc)
  if (!is.list(check) || length(check$ok) != 1L || is.na(check$ok))
    stop("Malformed result from independent GEMMA score verification.")
  check
}

gemma_scan <- function(sim, job, work_dir, keep_work = FALSE, timeout_sec = 900) {
  total_start <- gemma_clock()
  if (length(timeout_sec) != 1L || !is.finite(timeout_sec) || timeout_sec <= 0)
    stop("Invalid GEMMA timeout.")
  if (length(job$job_id) != 1L || !grepl("^[A-Za-z0-9_.-]+$", job$job_id))
    stop("Invalid GEMMA job identifier.")
  d <- gemma_prepare(sim)
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
  base <- normalizePath(work_dir, winslash = "/", mustWork = TRUE)
  folder <- tempfile(paste0("g-", job$job_id, "-"), tmpdir = base)
  if (!dir.create(folder, showWarnings = FALSE)) stop("Unable to create GEMMA task directory.")
  folder <- normalizePath(folder, winslash = "/", mustWork = TRUE)
  if (!identical(normalizePath(dirname(folder), winslash = "/"), base)) stop("Unsafe GEMMA task directory.")
  if (!keep_work) on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  gemma_export(d, folder)
  iid_ll <- gemma_iid_ml(d)
  exported <- gemma_clock()
  profiles <- list(default = character(), em120 = c("-emi", "120"), em60 = c("-emi", "60"))
  attempts <- list()
  process_sec <- 0
  for (profile in names(profiles)) {
    available <- ceiling(timeout_sec - (gemma_clock()-exported))
    if (available <= 0 && length(attempts)) break
    available <- max(1L, available)
    if (length(attempts)) {
      prev <- file.path(folder, paste0("attempt_", tail(names(attempts), 1L)))
      dir.create(prev, showWarnings = FALSE)
      files <- file.path(folder, c("stdout.log", "stderr.log", "gemma.log.txt", "gemma.assoc.txt"))
      files <- files[file.exists(files)]
      if (length(files) && !all(file.rename(files, file.path(prev, basename(files)))))
        stop("Unable to preserve an earlier GEMMA attempt.")
    }
    start <- gemma_clock()
    process <- gemma_run_cli(folder, d$nt, !is.null(d$q), available, profiles[[profile]])
    elapsed <- gemma_clock()-start
    process_sec <- process_sec + elapsed
    stdout <- gemma_read_log(folder, "stdout.log")
    stderr <- gemma_read_log(folder, "stderr.log")
    log <- gemma_read_log(folder, "gemma.log.txt")
    parsed <- gemma_output(folder, d, process, stdout, stderr, log)
    if (parsed$status %in% c("ok", "partial")) {
      log_number <- function(key) {
        field <- grep(paste0("^## ", key, " *="), log, value = TRUE)
        if (length(field) != 1L) return(NA_integer_)
        as.integer(sub(".*= *", "", field))
      }
      if (!process$timed_out && process$status == 0L &&
          !isTRUE(log_number("number of analyzed individuals") == length(d$ids) &&
                  log_number("number of phenotypes") == d$nt))
        stop("GEMMA silently changed the sample count or phenotype count.")
    }
    check <- gemma_trial_check(d, parsed, log, iid_ll)
    raw_p <- parsed$scan$pval
    attempts[[profile]] <- list(profile = profile,
      status = if (isTRUE(check$ok) || process$timed_out) parsed$status else "numerical_failure",
      args = process$args, exit_status = process$status, process_sec = elapsed,
      n_output = parsed$n_output, n_zero = sum(raw_p == 0, na.rm = TRUE),
      n_one = sum(raw_p == 1, na.rm = TRUE), check = check, warning_lines = parsed$warnings,
      raw_p_score = if (!isTRUE(check$ok)) stats::setNames(raw_p, d$markers) else NULL,
      official_log = if (!isTRUE(check$ok)) log else NULL)
    if (isTRUE(check$ok) || process$timed_out) break
  }
  parsed$scan$raw_p_score <- parsed$scan$pval
  if (!isTRUE(check$ok)) {
    parsed$status <- if (process$timed_out) "timeout" else "numerical_failure"
    parsed$reason <- check$reason
    parsed$scan$converged <- FALSE
    parsed$scan$pval <- parsed$scan$stat <- NA_real_
    parsed$scan$invalid_reason <- parsed$reason
  }
  q <- match(sim$qtl_id, parsed$scan$marker)
  effect <- if (length(q) == 1L && !is.na(q) && parsed$scan$converged[q]) {
    as.numeric(unlist(parsed$scan[q, paste0("beta_", seq_len(d$nt)), drop = FALSE], use.names = FALSE))
  } else rep(NA_real_, d$nt)
  finish <- gemma_clock()
  diag <- list(status = parsed$status, reason = parsed$reason, exit_status = process$status,
    n_effective = length(d$ids), n_time = d$nt, n_markers = length(d$markers),
    n_output = parsed$n_output, n_valid = sum(parsed$scan$converged), has_q = !is.null(d$q),
    has_k = TRUE, test = "GEMMA 0.98.5 mvLMM score", args = process$args,
    selected_profile = if (isTRUE(check$ok)) tail(names(attempts), 1L) else NA_character_,
    attempts = attempts, n_attempts = length(attempts), null_check = check,
    work_dir = if (keep_work) folder else NULL, warning_lines = parsed$warnings,
    stdout_tail = tail(stdout, 6L), stderr_tail = tail(stderr, 6L), gemma_log = log)
  timing <- c(total_runtime_sec = finish-total_start, null_runtime_sec = NA_real_,
    scan_runtime_sec = process_sec, curve_runtime_sec = NA_real_,
    export_runtime_sec = exported-total_start, process_runtime_sec = process_sec,
    parse_runtime_sec = finish-exported-process_sec)
  list(scan = parsed$scan, effect = effect, diagnostics = diag, timing = timing)
}

scan_six_mapped <- function(s,cfg,causal,work,map_methods) {
  assert_v3()
  stopifnot(cfg$mixfunmap$association_test=="wald",isTRUE(cfg$mixfunmap$refresh_p3d_tests),
            cfg$minp$correction=="bonferroni")
  ids <- colnames(s$pheno)
  markers <- rownames(s$geno)
  stopifnot(length(ids)>0L,length(markers)>0L,!anyDuplicated(markers),!anyDuplicated(ids),
            !anyDuplicated(causal),all(causal %in% markers),nrow(s$pheno)==length(s$index))
  s$geno <- s$geno[ ,gemma_align(colnames(s$geno),ids,"genotype"),drop=FALSE]
  s$marker_map <- as.data.frame(s$marker_map)
  s$marker_map <- s$marker_map[gemma_align(s$marker_map$marker,markers,"map"),,drop=FALSE]
  s$K <- s$K[gemma_align(rownames(s$K),ids,"K rows"),gemma_align(colnames(s$K),ids,"K cols"),drop=FALSE]
  has_q <- s$scenario %in% c("Q","QK")
  has_k <- s$scenario %in% c("K","QK")
  if (has_q) s$Q <- s$Q[gemma_align(rownames(s$Q),ids,"Q"),,drop=FALSE]
  tau <- if(has_k) cfg$tau2 else rep(cfg$numerical_zero_tau2,3L)
  s$truth <- list(has_Q=has_q,has_K=has_k,tau2_fit=tau)
  shared <- list(pheno=s$pheno,geno=s$geno,index=s$index,marker_map=s$marker_map)
  methods <- six_names
  one <- function(method) {
    start <- proc.time()[["elapsed"]]
    empty <- matrix(NA_real_,length(causal),3,dimnames=list(causal,c("A","k","t0")))
    x <- tryCatch(switch(method,
      mixfunmap=list(scan=scan_mixfunmap_benchmark(s,cfg)),
      ordinary_funmap=list(scan=do.call(mixFunMap::scan_ordinary_funmap,c(shared,
          list(min_group_n=cfg$genotype$min_group_n,retain_marker=causal),cfg$ordinary_funmap))),
      minp_gmmat=list(scan=do.call(mixFunMap::scan_minp_gmmat,
          c(shared,list(Q=if(has_q) s$Q,K=if(has_k) s$K),cfg$minp))),
      rr_gwas=revise_rr(s),
      parameter_gmmat_minp=revise_parameter(s),
      gemma_mvlmm=gemma_scan(s,list(job_id="fit"),work_dir=work)
    ),error=identity)
    if (inherits(x,"error")) {
      if(method=="gemma_mvlmm") stop(x)
      return(list(p=setNames(rep(NA_real_,length(markers)),markers),
        beta=if(method %in% methods[c(1,2,5)]) empty,
        reason=conditionMessage(x),elapsed=proc.time()[["elapsed"]]-start,
        diagnostics=list(status="error"),valid=0L,usable=FALSE))
    }
    a <- x$scan
    stopifnot(!anyDuplicated(a$marker),setequal(markers,a$marker))
    ok <- a$converged %in% TRUE & is.finite(a$pval) & a$pval>0 & a$pval<=1
    p <- setNames(ifelse(ok,a$pval,NA_real_),a$marker)[markers]
    dg <- x$diagnostics
    beta <- NULL
    if (method=="mixfunmap") {
      f <- attr(a,"fit")
      stopifnot(isTRUE(f$usable),all(f$tau2==tau),identical(a$pval,a$wald_pval),
                isTRUE(attr(a,"p3d_likelihood_refreshed")))
      dg <- list(null_converged=f$converged,null_usable=f$usable,engine=f$reml_engine_used,
        null_retried=f$max_reml_optim==cfg$mixfunmap$retry_max_resid_optim,
        dense_fallback=f$reml_fallback,marker_retries=sum(attr(a,"outer")==cfg$mixfunmap$retry_max_outer_snp),
        outer_valid=sum(a$outer_converged,na.rm=TRUE),tau2=f$tau2,phi=f$phi,gamma=f$gamma)
      beta <- empty
      if(length(causal)) {
        beta[,] <- as.matrix(a[match(causal,a$marker),c("betaA","betaK","betaT0"),drop=FALSE])
        beta[!is.finite(p[causal]),] <- NA_real_
      }
    } else if(method=="ordinary_funmap") {
      dg <- list(null_phi=attr(a,"null_phi"),null_gamma=attr(a,"null_gamma"),
                 null_convergence_code=attr(a,"null_fit")$convergence)
      beta <- empty
      keep <- attr(a,"retained_markers")
      for (m in causal[is.finite(p[causal])]) {
        th <- keep[[m]]$theta
        if (all(c("0","1") %in% rownames(th))) beta[m,] <- th["1",]-th["0",]
      }
    } else if (method=="minp_gmmat") {
      stopifnot(all(a$pval[ok]==pmin(1,nrow(s$pheno)*a$min_p_raw[ok])))
      dg <- list(index_audit=attr(a,"index_audit"))
    } else if (method=="parameter_gmmat_minp") {
      stopifnot(all(a$pval[ok]==pmin(1,3*pmin(a$p_A[ok],a$p_k[ok],a$p_t0[ok],na.rm=TRUE))))
      dg$complete_marker_fraction <- mean(a$complete)
      beta <- empty
      if(length(causal)) {
        dat <- fig3_effect_inputs(s,causal,dg$individual)
        eff <- fig3_main_effects(dat,x,empty)
        beta <- eff$beta
        dg$effect_estimation <- eff$diagnostics
      }
    }
    usable <- sum(ok)>=ceiling(length(markers)*cfg$min_valid_fraction)
    reason <- NA_character_
    if (!usable) {
      reason <- if (length(dg$reason)==1L && !is.na(dg$reason)) dg$reason else
        if(method=="rr_gwas" && !isTRUE(dg$null_converged)) "RR null failed" else "insufficient_valid_markers"
    }
    list(p=p,beta=beta,reason=reason,elapsed=proc.time()[["elapsed"]]-start,
         diagnostics=dg,valid=sum(ok),usable=usable)
  }
  setNames(map_methods(methods,one),methods)
}

interval <- function(h,n) {
  if (!is.finite(n) || n==0 || !is.finite(h)) return(c(NA_real_,NA_real_))
  z <- qnorm(.975); p <- h/n
  pmax(0,pmin(1,(p+z*z/(2*n)+c(-1,1)*z*sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)))
}

single_power <- function(a) {
  h <- sum(a$tp); n <- nrow(a); ci <- interval(h,n)
  list(n_planned=n,n_usable=sum(a$scan_usable),hits=h,estimate=h/n,lcl=ci[1],ucl=ci[2])
}

rank_intervals <- function(records) {
  old_rng <- RNGkind()
  old_seed <- get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  on.exit({
    do.call(RNGkind,as.list(old_rng))
    if(!is.null(old_seed)) assign(".Random.seed",old_seed,envir=.GlobalEnv)
    else if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv)
  })
  r <- as.data.table(records)[experiment=="alternative" & varied_factor=="effect",
       .(scenario,effect_scale,method,replicate,qtl_rank)]
  setorder(r,scenario,effect_scale,method,replicate)
  stopifnot(!anyDuplicated(r,by=c("scenario","effect_scale","method","replicate")),
            all(r$qtl_rank %in% 1:501))
  r[, {
    s <- match(.BY$scenario,c("K","none","Q","QK"))-1L
    i <- match(.BY$effect_scale,rho_levels)-1L
    j <- match(.BY$method,c("minp_gmmat","mixfunmap","ordinary_funmap",
                            "gemma_mvlmm","parameter_gmmat_minp","rr_gwas"))-1L
    seed <- 20260812L+2L+54L*s+3L*i+1L+(j%%3L)+216L*(j%/%3L)
    set.seed(seed,kind="L'Ecuyer-CMRG",sample.kind="Rejection")
    ranks <- as.numeric(qtl_rank)
    ci <- if (.N==1L) rep(ranks,2L) else {
      x <- replicate(2000L,median(sample(ranks,length(ranks),replace=TRUE)))
      unname(quantile(x,c(.025,.975)))
    }
    list(n_total=.N,rank_median=median(ranks),rank_lcl=ci[1L],rank_ucl=ci[2L],seed=seed)
  },by=.(scenario,effect_scale,method)]
}

bootstrap_weights <- function(rec,seed) {
  set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  make <- function(l) {
    k <- unique(rec[L==l,.(replicate,reference_af)])[order(replicate)]
    stopifnot(identical(k$replicate,seq_len(nrow(k))),all(is.finite(k$reference_af)))
    w <- matrix(0L,nrow(k),2000L)
    for(ix in split(k$replicate,k$reference_af)) w[ix,] <- rmultinom(ncol(w),length(ix),rep(1,length(ix)))
    w
  }
  low <- make(1L); high <- make(5L)
  paired <- function(l) unique(rec[L==l,.(replicate,reference_af)])[order(replicate)]
  stopifnot(identical(paired(5L),paired(10L)))
  list("1"=low,"5"=high,"10"=high)
}

finite_ci <- function(v) {
  ok <- is.finite(v)
  if(!any(ok)) return(c(NA_real_,NA_real_))
  unname(quantile(v[ok],c(.025,.975),type=7))
}

sums_by_rep <- function(x,W) {
  v <- numeric(nrow(W));ok <- is.finite(x)
  v[ok] <- x[ok]
  drop(crossprod(v,W))
}

parameter_baselines <- c(A=1,k=.65,t0=7)

summarise_multilocus <- function(x) {
  z <- x$records[projection==TRUE][order(replicate)]
  stopifnot(setequal(z$method,six_names),setequal(z$L,c(1L,5L,10L)),all(z$n==100*z$L),
            !anyDuplicated(z,by=c("id","method")),!anyNA(z$scan_usable),
            all(z[,uniqueN(id),by=.(L,replicate)]$V1==1L),
            all(z[!is.na(tp),tp>=0 & tp<=L]),
            all(z[is.finite(fp),scan_usable & fp>=0 & tp+fp<=n_valid]))
  z[,f1:=fifelse(scan_usable,2*tp/(L+tp+fp),NA_real_)]
  weights <- bootstrap_weights(z,771201L)
  average <- function(tag) {
    z[,{
      v <- get(tag)
      W <- weights[[as.character(.BY$L)]]
      stopifnot(identical(replicate,seq_len(nrow(W))))
      ci <- finite_ci(sums_by_rep(v,W)/sums_by_rep(is.finite(v),W))
      list(metric=if(tag=="fdp") "fdr" else tag,
        estimate=if(any(is.finite(v))) mean(v,na.rm=TRUE) else NA_real_,
        lcl=ci[1],ucl=ci[2],n_planned=.N,n_usable=sum(scan_usable),n_denominator=sum(is.finite(v)))
    },by=.(n,L,method)]
  }
  list(de_recovery=rbindlist(lapply(c("recall","fdp"),average)),
       f_f1=average("f1")[order(L,match(method,six_names))],
       recovery_counts=z[order(L,replicate,method),
         .(id,n,L,replicate,method,n_valid,scan_usable,tp,fp,reference_af)])
}

study_plates <- c("Figure2","Figure3","FigureS1","FigureS2","FigureS3")
plate_list <- function(plate) {
  stopifnot(length(plate)==1L,plate %in% c("all",study_plates))
  if(plate=="all") study_plates else plate
}

design_plan <- function(plate) {
  p <- plate_list(plate)
  pieces <- lapply(intersect(p,c("Figure2","FigureS1","FigureS2")),baseline_plan)
  if("Figure3" %in% p) {
    pieces <- c(pieces,list(cell("baseline",varied_factor="baseline"),cell("baseline",rho=.15)),
      lapply(c(0,rho_levels),function(r)cell("moderate",rho=r)),
      lapply(rho_levels,function(r)cell("joint",rho=r)))
    for(k in c(5L,10L)) for(r in c(0,.15))
      pieces[[length(pieces)+1L]] <- cell("multi",n=k*100L,L=k,rho=r)
  }
  if("FigureS3" %in% p) {
    pieces[[length(pieces)+1L]] <- cell("baseline",varied_factor="baseline")
    for(tr in c("A","k","t0")) for(pct in (1:5)*if(tr=="k")20L else 5L)
      pieces[[length(pieces)+1L]] <- cell("single",parameter=tr,percent=pct,rho=pct/100)
  }
  z <- unique(rbindlist(pieces),by="design")
  z[,projection:=("Figure3" %in% p) & rho==.15 & scenario=="QK" &
      ((kind=="baseline" & n==100L & T==10L & snr==4) | kind=="multi")]
  z
}

calibration <- function(null) {
  null[,{
    v <- sort(min_scan_p[scan_usable])
    b <- length(v)
    k <- ceiling(.05*b)
    cutoff <- if(b) v[k] else NA_real_
    nh <- sum(v<.05/500)
    w <- interval(nh,b)
    list(planned=.N,b=b,n_failed=.N-b,threshold_rank=k,cutoff=cutoff,
         nominal_rejections=nh,nominal_fwer=if(b) nh/b else NA_real_,lcl=w[1],ucl=w[2],
         attained_fwer=if(b)mean(v<cutoff) else NA_real_)
  },by=.(bank,method)]
}

single_rmse <- function(est) {
  p <- copy(est)
  ref <- parameter_baselines
  stopifnot(all(p$parameter %in% names(ref)),
            !anyDuplicated(p,by=c("parameter","percent","replicate")),
            all(is.finite(p$truth)),all(abs(p$truth-ref[p$parameter]*p$percent/100*
              ifelse(p$parameter=="t0",-1,1))<1e-10))
  p[,common:=Reduce("&",lapply(.SD,is.finite)),.SDcols=d_methods]
  nr <- max(p$replicate)
  stopifnot(nrow(p)==15L*nr,all(p[,list(ok=setequal(replicate,seq_len(nr))),
            by=.(parameter,percent)]$ok))
  set.seed(771203L,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
  W <- rmultinom(2000L,nr,rep(1,nr))
  setorder(p,parameter,percent,replicate)
  rbindlist(lapply(d_methods,function(m) p[,{
    beta <- get(m)
    se <- (beta-truth)^2
    se[!common] <- 0
    num <- drop(crossprod(se,W))
    den <- drop(crossprod(as.numeric(common),W))
    base <- unname(ref[.BY$parameter])
    raw <- if(any(common)) sqrt(sum(se)/sum(common)) else NA_real_
    ci <- finite_ci(100*sqrt(num[den>0]/den[den>0])/base)
    list(method=m,panel="B",n_planned=.N,
         n_usable=sum(is.finite(beta)),n_common=sum(common),rmse=raw,baseline=base,
         estimate=100*raw/base,lcl=ci[1],ucl=ci[2])
  },by=.(n,parameter,percent)]))
}

baseline_tables <- function(x,plate) {
  z <- x$records[kind=="baseline" & design %in% baseline_plan(plate)$design]
  id <- c("scenario","n","T","snr","varied_factor","experiment","effect_scale","method")
  null <- merge(unique(z[experiment=="null",.(bank,scenario,n,T,snr,varied_factor,experiment,effect_scale=rho)]),
                x$cuts,by="bank")
  null <- null[,.(scenario,n,T,snr,varied_factor,experiment,effect_scale,method,n_usable=b,
         n_total=planned,fwer=nominal_fwer,fwer_lcl=lcl,fwer_ucl=ucl)]
  if(plate=="FigureS1") return(list(summary=null))
  a <- z[experiment=="alternative",c(single_power(.SD),list(rank_median=median(qtl_rank))),
         by=.(scenario,n,T,snr,varied_factor,experiment,effect_scale=rho,method)]
  a[,hits:=NULL]
  setnames(a,c("n_planned","estimate","lcl","ucl"),
           c("n_total","adjusted_power","adjusted_power_lcl","adjusted_power_ucl"))
  setcolorder(a,c(id,"n_usable","n_total"))
  if(plate=="FigureS2") return(list(summary=a))
  list(summary=rbindlist(list(null,a),fill=TRUE),
       rank_intervals=rank_intervals(z[,.(scenario,effect_scale=rho,method,replicate,
                                         qtl_rank,experiment,varied_factor)]))
}

figure3_tables <- function(x) {
  r <- x$records
  a <- x$cuts[bank=="moderate_QK_100_10_4",.(method,nominal_fwer,lcl,ucl,planned,b,n_failed)]
  b <- r[kind=="moderate" & rho>0,single_power(.SD),by=.(method,rho)]
  b[,target_rms:=balanced_effects$target_rms[match(rho,balanced_effects$rho)]]
  cc <- r[kind=="joint",single_power(.SD),by=.(n,rho,method)]
  cc[,scenario:="moderate"]
  c(list(a_fwer=a,b_power=b,c_power=cc),summarise_multilocus(x))
}

figureS3_tables <- function(x) {
  p <- x$records[kind=="single",single_power(.SD),by=.(n,parameter,percent,method)]
  p[,panel:="A"]
  order_rows <- function(z) z[order(match(parameter,c("A","k","t0")),percent,match(method,six_names))]
  list(power=order_rows(p),rmse=order_rows(single_rmse(x$single)))
}

write_tables <- function(x,plate,out) {
  for(name in plate_list(plate)) {
    tables <- switch(name,Figure3=figure3_tables(x),FigureS3=figureS3_tables(x),
                     baseline_tables(x,name))
    dest <- file.path(out,name)
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    for(nm in names(tables)) fwrite(tables[[nm]],file.path(dest,paste0(nm,".csv")))
  }
}

commit_rds <- function(x,file) {
  tmp <- tempfile("writing-",tmpdir=dirname(file))
  on.exit(unlink(tmp))
  saveRDS(x,tmp)
  if(!file.rename(tmp,file)) stop("Could not save ",file)
}

input_fingerprint <- function(job,s,cfg) {
  input <- list(job=job,sim=s,config=cfg)
  if (requireNamespace("digest",quietly=TRUE))
    return(digest::digest(serialize(input,NULL,version=2),serialize=FALSE,algo="md5"))
  path <- tempfile("scan-input-")
  on.exit(unlink(path))
  saveRDS(input,path,version=2,compress=FALSE)
  key <- unname(tools::md5sum(path))
  if (is.na(key)) stop("Unable to fingerprint ",job$id)
  key
}

method_files <- function(folder,id) {
  file.path(folder,"partial",paste0(id,"__",six_names,".rds"))
}

method_checkpoints <- function(files,run_id,job,s,cfg) {
  key <- list(format=1L,run=run_id,id=job$id,seed=job$seed,input=input_fingerprint(job,s,cfg))
  markers <- rownames(s$geno)
  rng <- function() get0(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  function(methods,one) {
    stopifnot(identical(methods,six_names),length(files)==length(methods))
    lapply(seq_along(methods),function(i) {
      method <- methods[i]
      path <- files[i]
      identity <- c(key,list(method=method,before=rng()))
      saved <- file.exists(path)
      if (saved) {
        part <- tryCatch(readRDS(path),error=function(e)
          stop("Unreadable method checkpoint ",path,": ",conditionMessage(e)))
        if (!identical(part$key,identity) || !is.integer(part$after))
          stop("Method checkpoint does not match this run, dataset or RNG state: ",path,
               ". Move the previous run directory aside before retrying.")
        x <- part$result
      } else {
        x <- one(method)
      }
      stopifnot(is.numeric(x$p),identical(names(x$p),markers),
                length(x$elapsed)==1L,is.finite(x$elapsed),
                length(x$usable)==1L,is.logical(x$usable),!is.na(x$usable))
      if (saved) {
        assign(".Random.seed",part$after,envir=.GlobalEnv)
      } else {
        after <- rng()
        stopifnot(is.integer(after))
        commit_rds(list(key=identity,after=after,result=x),path)
      }
      x
    })
  }
}

run_task <- function(job,folder,mode,keep_input,run_id) {
  path <- file.path(folder,"scans",paste0(job$id,".rds"))
  input <- file.path(folder,"inputs",paste0(job$id,".rds"))
  if(mode=="data" && file.exists(input)) return(invisible(NULL))
  if(mode!="data" && file.exists(path) && (!keep_input || file.exists(input))) return(invisible(NULL))
  s <- switch(job$kind,
    baseline=if(job$projection) multi_sim(1L,job$replicate) else baseline_sim(job$n,job$T,job$snr,job$scenario,job$rho,job$replicate,seed=job$seed),
    moderate=moderate_sim(job$rho,job$replicate,balanced=TRUE),
    joint=moderate_sim(job$rho,job$replicate,balanced=FALSE),
    multi=multi_sim(job$L,job$replicate,null=job$rho==0),
    single=single_sim(job$parameter,job$percent,job$replicate),
    stop("Unknown design"))
  ids <- rownames(s$geno)
  stopifnot(identical(colnames(s$pheno),colnames(s$geno)),all(is.finite(s$pheno)),
    nrow(s$geno)==500L,ncol(s$geno)==job$n,nrow(s$pheno)==job$T,
    !anyDuplicated(ids),all(s$causal %in% ids),length(s$causal)==if(job$rho==0)0L else job$L)
  if(keep_input && !file.exists(input)) commit_rds(s,input)
  if(mode=="data" || file.exists(path)) return(invisible(NULL))
  cfg <- get_cfg()
  effect_markers <- if(job$kind=="single") s$causal else character()
  files <- method_files(folder,job$id)
  mapper <- method_checkpoints(files,run_id,job,s,cfg)
  fit <- scan_six_mapped(s,cfg,effect_markers,tempdir(),mapper)
  stopifnot(setequal(names(fit),six_names))
  fit <- fit[six_names]
  for(x in fit) stopifnot(length(x$p)==500L,identical(names(x$p),ids))
  single <- NULL
  if(job$kind=="single") {
    k <- match(job$parameter,c("A","k","t0"))
    single <- data.table(marker=s$causal,truth=as.numeric(s$planted[1L,k]))
    for(m in d_methods) {
      est <- fit[[m]]$beta
      single[[m]] <- if(is.null(est)) NA_real_ else as.numeric(est[s$causal,k])
    }
  }
  output <- list(id=job$id,single=single,causal=s$causal,reference_af=if(is.null(s$ref_freq))NA_real_ else as.numeric(s$ref_freq)[1],
    p=vapply(fit,function(x)as.numeric(x$p),numeric(500L)),
    ids=ids,elapsed=vapply(fit,function(x)as.numeric(x$elapsed)[1],0.0),
    reason=vapply(fit,function(x)if(length(x$reason)&&!all(is.na(x$reason))) paste(x$reason,collapse=" ") else NA_character_,""),
    usable=vapply(fit,function(x)!identical(x$usable,FALSE),TRUE))
  commit_rds(output,path)
  unlink(files,expand=FALSE)
  invisible(NULL)
}

collect_task <- function(job,path,threshold=NULL) {
  z <- readRDS(file.path(path,"scans",paste0(job$id,".rds")))
  p <- z$p; rownames(p) <- z$ids
  stopifnot(identical(job$id,z$id),identical(colnames(p),six_names),nrow(p)==500L)
  p[!is.finite(p)|p<=0|p>1] <- NA_real_
  valid <- colSums(is.finite(p))
  usable <- valid>=475L & z$usable
  mins <- vapply(seq_along(usable),function(i)if(usable[i])min(p[,i],na.rm=TRUE) else NA_real_,0.0)
  r <- cbind(as.data.table(job)[rep(1L,6L)],data.table(method=six_names,n_valid=as.integer(valid),
        scan_usable=as.logical(usable),min_scan_p=mins,elapsed=as.numeric(z$elapsed),
        reason=as.character(z$reason),reference_af=z$reference_af))
  if(is.null(threshold)) return(r)
  cut <- threshold[bank==job$bank][match(six_names,method),cutoff]
  stopifnot(length(cut)==6L)
  sig <- sweep(p,2L,cut,"<"); sig[is.na(sig)] <- FALSE
  sig[,!usable] <- FALSE
  ix <- match(z$causal,z$ids)
  tp <- colSums(sig[ix,,drop=FALSE]); calls <- colSums(sig)
  fp <- calls-tp; unavailable <- !is.finite(cut)
  tp[unavailable] <- NA_real_
  fp[unavailable | !usable] <- NA_real_
  p0 <- p[ix[1],];p0[!usable] <- NA_real_
  rk <- 1L+colSums(sweep(p,2L,p0,"<"),na.rm=TRUE)
  rk[!is.finite(p0)] <- 501L
  r[,':='(cutoff=cut,causal=paste(z$causal,collapse="|"),qtl_p=if(length(ix)==1)as.numeric(p0) else NA_real_,
          qtl_rank=if(length(ix)==1)as.integer(rk) else NA_integer_,tp=as.numeric(tp),fp=as.numeric(fp),
          recall=as.numeric(tp)/length(ix),fdp=as.numeric(fp)/pmax(calls,1))]
  single <- z$single
  if(!is.null(single)) single[,id:=job$id]
  list(records=r,single=single)
}

read_evidence <- function(folder) {
  get_csv <- function(nm) fread(file.path(folder,paste0(nm,".csv")),na.strings="NA")
  jobs <- get_csv("jobs")
  records <- get_csv("scans")
  stopifnot(!anyDuplicated(jobs$id),!anyDuplicated(records,by=c("id","method")),
            nrow(records)==nrow(jobs)*length(six_names),setequal(jobs$id,records$id),
            setequal(records$method,six_names))
  r <- merge(records,jobs,by="id")
  cuts <- calibration(r[experiment=="null"])
  r <- merge(r,cuts[,.(bank,method,cutoff)],by=c("bank","method"),all.x=TRUE)
  stopifnot(nrow(r)==nrow(records))
  is_alt <- r$experiment=="alternative"
  idx <- is_alt & r$L==1 & is.finite(r$cutoff)
  hit <- with(r,as.integer(scan_usable & is.finite(qtl_p) & qtl_p < cutoff))
  stopifnot(all(r$tp[idx]==hit[idx]))
  r[projection==TRUE,':='(recall=tp/L,fdp=fp/pmax(tp+fp,1L))]
  ans <- list(records=r,cuts=cuts)
  if(any(jobs$kind=="single")) {
    d <- get_csv("single_effects")
    q <- jobs[kind=="single",.(id,parameter,percent,n,replicate)]
    stopifnot(!anyDuplicated(d$id),setequal(q$id,d$id))
    ans$single <- merge(d,q,by="id")
  }
  ans
}

write_evidence <- function(folder,jobs,r,single=NULL) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  put <- function(z,nm) fwrite(z,file.path(folder,paste0(nm,".csv")),na="NA")
  put(jobs,"jobs")
  keep <- c("id","method","n_valid","scan_usable","min_scan_p","qtl_p","qtl_rank","tp","fp","reference_af")
  for(key in setdiff(keep,names(r))) r[,(key):=NA_real_]
  put(r[,..keep],"scans")
  put(calibration(r[experiment=="null"]),"calibration")
  if(nrow(jobs[kind=="single"])) {
    cols <- c("id","marker","truth",d_methods)
    put(single[,..cols],"single_effects")
  }
}

summarise_scans <- function(jobs,path,out) {
  gather <- function(j,cut=NULL) lapply(seq_len(nrow(j)),function(i)collect_task(j[i],path,cut))
  null <- rbindlist(gather(jobs[experiment=="null"]))
  cuts <- calibration(null)
  if(any(!is.finite(cuts$cutoff))) warning("No usable null scans in at least one group. Calibrated values are missing.")
  alt <- gather(jobs[experiment=="alternative"],cuts)
  rec <- rbindlist(c(list(null),lapply(alt,"[[","records")),fill=TRUE)
  single <- rbindlist(lapply(alt,"[[","single"),fill=TRUE)
  fwrite(rec,file.path(path,"records.csv"))
  write_evidence(file.path(out,"replicates"),jobs,rec,single)
}

revise_parameter_spec <- function() {
  list(A = c(1e-4, 5), k = c(0.005, 5), t0_fraction = c(-0.5, 1.5),
       start_k_span = c(2, 8, 24), start_t0 = seq(-0.25, 1.25, by = 0.125),
       max_iterations = 100L, factr = 1e5, pgtol = 1e-9,
       rank_tol = 1e-8, boundary_tol = 1e-6, min_sample_fraction = 0.8)
}

revise_individual_logistic <- function(pheno, index, spec = revise_parameter_spec()) {
  pheno <- as.matrix(pheno)
  if (nrow(pheno) != length(index) || any(!is.finite(index)) ||
      any(diff(index) <= 0) || length(index) < 3L) {
    stop("Parameter fitting requires at least three strictly increasing, finite times.")
  }
  ids <- colnames(pheno)
  span <- diff(range(index))
  x <- (index - min(index)) / span
  lo <- c(spec$A[1L], spec$k[1L] * span, spec$t0_fraction[1L])
  hi <- c(spec$A[2L], spec$k[2L] * span, spec$t0_fraction[2L])
  starts <- expand.grid(rate = pmax(lo[2L], pmin(hi[2L], spec$start_k_span)),
                        center = spec$start_t0)
  template <- vapply(seq_len(nrow(starts)), function(j) {
    stats::plogis(starts$rate[j] * (x - starts$center[j]))
  }, numeric(length(x)))

  fit_one <- function(y) {
    ok <- is.finite(y)
    y <- y[ok]
    xx <- x[ok]
    invalid <- function(reason) c(A = NA, k = NA, t0 = NA, rss = NA,
                                  rank_ratio = NA, boundary = NA, status = reason)
    if (length(y) < 3L) return(invalid(1))
    if (diff(range(y)) <= 1e-10 * max(1, max(abs(y)))) return(invalid(2))
    base <- template[ok, , drop = FALSE]
    yy <- sum(y * y)
    sy <- as.numeric(crossprod(y, base))
    ss <- colSums(base * base)
    a <- pmin(hi[1L], pmax(lo[1L], sy / ss))
    initial_rss <- yy - 2 * a * sy + a^2 * ss
    best_start <- vapply(unique(starts$rate), function(rate) {
      eligible <- which(starts$rate == rate)
      eligible[which.min(initial_rss[eligible])]
    }, integer(1))

    previous <- NULL
    value <- NULL
    evaluate <- function(par) {
      if (!identical(par, previous)) {
        s <- stats::plogis(par[1L] * (xx - par[2L]))
        A <- pmin(hi[1L], pmax(lo[1L], sum(s * y) / sum(s * s)))
        error <- A * s - y
        d <- 2 * A * error * s * (1 - s)
        previous <<- par
        value <<- list(rss = sum(error^2), A = A,
                       grad = c(sum(d * (xx - par[2L])), -par[1L] * sum(d)))
      }
      value
    }
    best <- NULL
    for (j in best_start) {
      fit <- tryCatch(stats::optim(
        c(starts$rate[j], starts$center[j]), function(par) evaluate(par)$rss,
        function(par) evaluate(par)$grad, method = "L-BFGS-B", lower = lo[-1L],
        upper = hi[-1L], control = list(maxit = spec$max_iterations,
                                        factr = spec$factr, pgtol = spec$pgtol)
      ), error = function(e) NULL)
      if (is.null(fit) || fit$convergence != 0L || !is.finite(fit$value)) next
      if (!is.null(best) && fit$value >= best["rss"]) next
      p <- c(evaluate(fit$par)$A, fit$par)
      s <- stats::plogis(p[2L] * (xx - p[3L]))
      d <- p[1L] * s * (1 - s)
      jac <- cbind(s, d * (xx - p[3L]), -p[2L] * d)
      singular <- svd(jac, nu = 0L, nv = 0L)$d
      ratio <- min(singular) / max(singular)
      on_bound <- any(p - lo <= spec$boundary_tol * (hi - lo) |
                        hi - p <= spec$boundary_tol * (hi - lo))
      candidate <- c(A = p[1L], k = p[2L] / span, t0 = min(index) + span * p[3L],
                     rss = fit$value, rank_ratio = ratio, boundary = on_bound,
                     status = if (ratio > spec$rank_tol) 0 else 4)
      best <- candidate
    }
    if (is.null(best)) return(invalid(3))
    best
  }
  estimates <- as.data.frame(t(vapply(seq_len(ncol(pheno)),
                                      function(j) fit_one(pheno[, j]), numeric(7))))
  colnames(estimates) <- c("A", "k", "t0", "rss", "rank_ratio", "boundary", "status")
  estimates$id <- ids
  estimates$valid <- estimates$status == 0
  estimates$reason <- c("ok", "fewer_than_three_observations", "flat_response",
                         "optimizer_failure", "rank_deficient")[estimates$status + 1L]
  estimates$boundary <- as.logical(estimates$boundary)
  estimates
}

full_basis <- function(d){
  x <- d$q
  Y <- t(d$y)
  R <- qr.resid(qr(x),Y)
  C <- crossprod(R)/nrow(x)
  B <- solve(chol(C))
  H <- R %*% B
  ev <- eigen(crossprod(H,d$kin%*%H)/nrow(x),symmetric=TRUE)
  B <- B %*% ev$vectors
  stopifnot(ncol(B)==d$nt,qr(B)$rank==d$nt,
            max(abs(crossprod(B,C%*%B)-diag(d$nt)))<1e-8,
            max(abs(Y%*%B%*%solve(B)-Y))<1e-9)
  B
}

reconstruct_mv <- function(d,tab,log,assoc,B=diag(d$nt)){
  nt <- d$nt
  y <- t(d$y);n <- nrow(y)
  X <- d$q
  q <- qr(X)
  stopifnot(q$rank==ncol(X),n-q$rank>nt)
  G <- gemma_ml_matrix(log,"Vg",nt)
  E <- gemma_ml_matrix(log,"Ve",nt)
  gi <- min(eigen(G,symmetric=TRUE,only.values=TRUE)$values)
  ei <- min(eigen(E,symmetric=TRUE,only.values=TRUE)$values)
  if(gi < -6e-6*sqrt(sum(G^2)) || ei<=0)stop("Indefinite ML covariance at printed precision")
  R <- solve(chol(E))
  H <- eigen(crossprod(R,G%*%R),symmetric=TRUE)
  P <- R%*%H$vectors
  stopifnot(max(abs(crossprod(P,E%*%P)-diag(nt)))<1e-6)
  U <- qr.Q(q,complete=TRUE)[,-seq_len(q$rank),drop=FALSE]
  ev <- eigen(crossprod(U,d$kin%*%U),symmetric=TRUE)
  stopifnot(min(ev$values)>-1e-8)
  U <- U%*%ev$vectors
  y0 <- crossprod(U,y)%*%P
  den <- 1+outer(pmax(0,ev$values),H$values)
  K <- sweep(d$kin,1,rowMeans(d$kin),"-")
  K <- sweep(K,2,colMeans(K),"-")
  v <- eigen(K,symmetric=TRUE,only.values=TRUE)$values
  D <- 1+outer(pmax(0,v),H$values)
  stopifnot(all(den>0),all(D>0))
  quad <- sum(y0*y0/den)
  logdet <- n*2*sum(log(diag(chol(E))))+sum(log(D))
  ll <- -.5*(n*nt*log(2*pi)+logdet+quad)
  iid <- gemma_iid_ml(d)
  keep <- which(tab$converged&is.finite(tab$pval)&tab$pval>0)
  if(!length(keep))stop("No valid scores")
  m <- match(tab$marker[keep],d$markers)
  a <- match(tab$marker[keep],assoc$rs)
  stopifnot(!anyNA(m),!anyNA(a))
  gs <- d$g[m,,drop=FALSE]%*%U
  score <- gs%*%(y0/den)
  info <- (gs*gs)%*%(1/den)
  stopifnot(all(info>0))
  stat <- rowSums(score*score/info)
  logp <- pchisq(stat,nt,lower.tail=FALSE,log.p=TRUE)
  diff_p <- abs(exp(logp)-tab$pval[keep])
  diff_log10 <- abs(logp/log(10)-log10(tab$pval[keep]))
  A <- solve(P)
  betas <- (score/info)%*%A
  bfile <- as.matrix(tab[keep,paste0("beta_",seq_len(nt)),drop=FALSE])
  dbeta <- apply(abs(betas-bfile),1,max)/pmax(1,apply(abs(betas),1,max))
  tri <- upper.tri(E,diag=TRUE)
  rc <- which(tri,arr.ind=TRUE)
  nm <- paste0("Vbeta_",rc[,1],"_",rc[,2])
  sub <- unique(c(round(seq(1,length(keep),length.out=20L)),head(order(logp),20L)))
  dcov <- vapply(sub,function(i){
    cov0 <- crossprod(A,A/info[i,])
    cov1 <- as.numeric(unlist(assoc[a[i],nm,drop=FALSE],use.names=FALSE))
    max(abs(cov0[tri]-cov1))/max(1e-8,max(abs(cov0)))
  },numeric(1))
  errors <- c(max(diff_p),max(diff_log10),max(dbeta),max(dcov))
  ok <- all(is.finite(errors)) && all(errors<c(2e-4,5e-4,2e-4,5e-4)) &&
      is.finite(ll) && ll>=iid-max(.001,1e-5*abs(iid))
  IB <- solve(B)
  list(ok=ok,reason=if(ok)NA_character_ else "Independent score, covariance or ML feasibility check failed",
     n_checked=length(keep),n_Vbeta_checked=length(sub),min_eig_vg=gi,min_eig_ve=ei,
     loglik_iid=iid,loglik_rebuilt=ll,loglik_original=ll+n*as.numeric(determinant(B,logarithm=TRUE)$modulus),
     loglik_gain_vs_iid=ll-iid,scale_score=quad/(n*nt)-1,
     max_abs_p_diff=errors[1],max_log10p_diff=errors[2],max_beta_error=errors[3],max_vbeta_error=errors[4],
     checked_covariance_rows=tab$marker[keep[sub]],G_original=crossprod(IB,G%*%IB),E_original=crossprod(IB,E%*%IB))
}

em_scan <- function(sim,job,work_dir,timeout_sec){
  t <- gemma_clock()
  d <- gemma_prepare(sim)
  B <- full_basis(d)
  d$y <- t(t(d$y)%*%B)
  folder <- tempfile(paste0("g-",job$job_id,"-"),tmpdir=normalizePath(work_dir,winslash="/"))
  stopifnot(dir.create(folder))
  gemma_export(d,folder)
  saveRDS(B,file.path(folder,"basis.rds"))
  tt <- gemma_clock()
  cli <- gemma_run_cli(folder,d$nt,TRUE,timeout_sec,
               profile_args=c("-nri","0","-emp","0.0001","-emi","10000"))
  te <- gemma_clock()
  log <- gemma_read_log(folder,"gemma.log.txt")
  stdout <- gemma_read_log(folder,"stdout.log")
  stderr <- gemma_read_log(folder,"stderr.log")
  parsed <- gemma_output(folder,d,cli,stdout,stderr,log)
  status <- parsed$status
  chk <- list(ok=FALSE,reason=parsed$reason)
  tab <- parsed$scan
  tab$raw_p_score <- tab$pval
  if(status%in%c("ok","partial")){
    field <- function(nm)as.numeric(sub(".*= *","",grep(paste0("^## ",nm," *="),log,value=TRUE)))
    stopifnot(isTRUE(field("number of analyzed individuals")==ncol(d$y)),
              isTRUE(field("number of phenotypes")==d$nt))
    chk <- tryCatch(reconstruct_mv(d,tab,log,parsed$assoc,B),error=function(e)list(ok=FALSE,reason=conditionMessage(e)))
    if(isTRUE(chk$ok)){
      cols <- paste0("beta_",seq_len(d$nt))
      tab[,cols] <- as.matrix(tab[,cols,drop=FALSE])%*%solve(B)
    } else status <- "numerical_failure"
  }
  if(!isTRUE(chk$ok)){
    tab$pval <- tab$stat <- NA_real_
    tab$converged <- FALSE
    tab$invalid_reason <- chk$reason
  }
  chk0 <- chk[setdiff(names(chk),c("G_original","E_original","checked_covariance_rows"))]
  print(chk0)
  list(scan=tab,diagnostics=list(status=status,reason=chk$reason,exit_status=cli$status,
       n_effective=ncol(d$y),n_time=d$nt,n_valid=sum(tab$converged),n_output=parsed$n_output,
       test="GEMMA 0.98.5 multivariate score, all temporal dimensions, PX-EM only",
       args=cli$args,n_attempts=1L,selected_profile="full rank EM",null_check=chk,work_dir=folder,
       warning_lines=parsed$warnings,gemma_log=log,basis=B),
       timing=c(total_runtime_sec=gemma_clock()-t,export_runtime_sec=tt-t,process_runtime_sec=te-tt))
}

crop_panel <- function(key, inputs_dir) {
  file <- switch(key, height = "analysis_inputs_FPWW012_height.rds",
                 canopy = "analysis_inputs_FPWW012_canopy_cover_lop.rds",
                 "analysis_inputs_RiceCGM_RDP1_joint.rds")
  x <- readRDS(file.path(inputs_dir, file))
  m <- x$marker_map
  g <- as.matrix(x$geno)
  Q <- as.matrix(x$Q)
  K <- as.matrix(x$K)
  ids <- colnames(g)
  y1 <- y2 <- NULL
  if (key %in% c("height","canopy")) {
    y <- as.matrix(x$pheno)
    map <- data.frame(marker=m$marker_id, chr=as.character(m$chrom), pos=m$start)
    map$chr[!m$mapped] <- "Un"
    map$pos[!m$mapped] <- seq_len(sum(!m$mapped))
  } else {
    y1 <- as.matrix(x$pheno_control)/1e5
    y2 <- as.matrix(x$pheno_low_water)/1e5
    stopifnot(identical(dimnames(y1), dimnames(y2)))
    y <- switch(key, control=y1, lowwater=y2, joint=y2-y1, stop("Unknown panel: ", key))
    map <- data.frame(marker=m$marker_id, chr=as.character(m$chromosome), pos=m$position_bp)
  }
  stopifnot(identical(rownames(g), map$marker), !anyDuplicated(map$marker), !anyDuplicated(ids),
            identical(ids, colnames(y)), identical(ids, rownames(Q)), identical(ids, rownames(K)),
            identical(ids, colnames(K)), all(is.finite(g)), all(is.finite(y)),
            nrow(y) == length(x$index), min(g) >= 0, max(g) <= 2)
  list(panel=key, pheno=y, y1=y1, y2=y2, index=as.numeric(x$index), geno=g, Q=Q, K=K,
       marker_map=map, scenario="QK", qtl_id=character())
}

crop_scores <- function(d) {
  terms <- c("A","k","t0")
  spec <- revise_parameter_spec()
  if (d$panel == "canopy") {
    terms <- paste0("L",0:4)
    basis <- mixFunMap::lop_basis(d$index, degree=4L, scale_index=TRUE)
    est <- as.data.frame(t(qr.solve(basis, d$pheno)))
    names(est) <- terms
    est$id <- colnames(d$pheno)
    est$valid <- TRUE
  } else {
    if (d$panel != "height") spec$A[2] <- 20
    fit <- function(y) revise_individual_logistic(y, d$index, spec)
    if (d$panel == "joint") {
      control <- fit(d$y1)
      low <- fit(d$y2)
      stopifnot(identical(low$id, control$id))
      est <- low[terms] - control[terms]
      est$id <- low$id
      est$valid <- low$valid & control$valid
    } else est <- fit(d$pheno)
  }
  i <- est$valid
  stopifnot(identical(est$id, colnames(d$geno)), sum(i) >= ceiling(ncol(d$geno)*spec$min_sample_fraction),
            qr(cbind(1,d$Q[i,,drop=FALSE]))$rank == ncol(d$Q)+1L)
  scores <- revise_parameter_scores(est[i,,drop=FALSE], d$geno[,i,drop=FALSE],
                                    d$Q[i,,drop=FALSE], d$K[i,i,drop=FALSE], terms)
  if (any(scores$audit$n_valid == 0L)) stop("A parameter scan failed: ", paste(scores$audit$error, collapse=", "))
  scores
}

crop_scans <- function(key, inputs_dir) {
  d <- crop_panel(key, inputs_dir)

  rr <- revise_rr(d)$scan

  scores <- crop_scores(d)
  p <- scores$p
  pg <- pmin(1, ncol(p) * do.call(pmin, c(as.list(as.data.frame(p)), list(na.rm=TRUE))))
  pg[rowSums(is.finite(p)) == 0] <- NA_real_

  mv <- em_scan(d, list(job_id=key), tempdir(), 14400)
  if (!isTRUE(mv$diagnostics$null_check$ok)) stop("GEMMA check failed: ", mv$diagnostics$reason)
  ids <- rownames(d$geno)
  stopifnot(identical(ids, rr$marker), identical(ids, rownames(p)), identical(ids, mv$scan$marker),
            any(is.finite(rr$pval)), any(is.finite(mv$scan$pval)))
  result <- data.frame(marker=ids, rr=rr$pval, pg=pg, mv=mv$scan$pval, row.names=NULL)
  attr(result, "pg_components") <- p
  result
}

pending_tasks <- function(jobs,folder,mode,keep) {
  names <- paste0(jobs$id,".rds")
  needed <- if (mode=="data") rep(FALSE,nrow(jobs)) else
    !file.exists(file.path(folder,"scans",names))
  if (keep || mode=="data")
    needed <- needed | !file.exists(file.path(folder,"inputs",names))
  ix <- which(needed)
  ix[order(-jobs$n[ix],-jobs$T[ix],ix)]
}

initialize_worker <- function(lib,path) {
  .libPaths(lib)
  assign(".methods_only", TRUE, envir=.GlobalEnv)
  source(path,local=.GlobalEnv,encoding="UTF-8")
  assert_v3()
}

dispatch_task <- function(job,folder,mode,keep,run_id,abort) {
  if (file.exists(abort)) return(invisible(NULL))
  tryCatch(run_task(job,folder,mode,keep,run_id),error=function(e) {
    file.create(abort,showWarnings=FALSE)
    stop(job$id,": ",conditionMessage(e),call.=FALSE)
  })
}

dispatch_pending <- function(jobs,folder,mode,keep,workers,script_path,run_id) {
  ix <- pending_tasks(jobs,folder,mode,keep)
  workers <- min(workers,length(ix))
  message(length(ix)," of ",nrow(jobs)," datasets pending on ",workers," worker(s)")
  if (!length(ix)) return(invisible(NULL))
  if (mode!="data") dir.create(file.path(folder,"partial"),showWarnings=FALSE)
  vars <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS")
  previous <- Sys.getenv(vars,unset=NA_character_)
  on.exit({
    Sys.unsetenv(vars[is.na(previous)])
    old <- previous[!is.na(previous)]
    if (length(old)) do.call(Sys.setenv,as.list(old))
  },add=TRUE)
  do.call(Sys.setenv,as.list(setNames(rep("1",length(vars)),vars)))
  abort <- tempfile("halt-",tmpdir=folder)
  on.exit(unlink(abort),add=TRUE)
  todo <- lapply(ix,function(i) lapply(jobs,`[`,i))
  if (workers>1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,initialize_worker,.libPaths(),script_path)
    parallel::clusterApplyLB(cl,todo,dispatch_task,folder,mode,keep,run_id,abort)
  } else {
    lapply(todo,dispatch_task,folder,mode,keep,run_id,abort)
  }
  message(nrow(jobs),"/",nrow(jobs)," complete")
  invisible(NULL)
}

run_study <- function(script_path,mode,plate="all",workers=1L,b=300L,a=200L,
                      output,archive,design_file) {
  stopifnot(mode %in% c("plan","data","smoke","full","summarize"))
  checked <- function(x,limit) {
    n <- as.numeric(x)
    stopifnot(length(n)==1L,is.finite(n),n==floor(n),n>=1L,n<=limit)
    as.integer(n)
  }
  workers <- checked(workers,1024)
  b <- checked(b,300L)
  a <- checked(a,200L)
  script_path <- normalizePath(script_path,winslash="/")
  plate_list(plate)
  if(mode=="summarize") {
    out <- file.path(output,"retabulated")
    write_tables(read_evidence(file.path(archive,"replicates")),plate,out)
    message("Summaries from archived replicates saved in ",out)
    return(invisible(out))
  }
  if(mode=="smoke") a <- b <- 1L
  jobs <- planned_jobs(design_file,plate,b,a)
  if(mode=="smoke") {
    jobs <- switch(plate,
      FigureS3=jobs[kind=="single" & parameter=="A" & percent==15],
      FigureS1=jobs[scenario=="QK" & varied_factor=="baseline"],
      FigureS2=jobs[scenario=="QK" & varied_factor=="effect" & rho==.12],
      jobs[kind=="baseline" & scenario=="QK" & varied_factor=="effect" & rho==.15])
    stopifnot(nrow(jobs)==1L)
  }
  folder <- file.path(output,"runs",plate,paste0("null",b,"_alt",a),mode)
  dir.create(folder,showWarnings=FALSE,recursive=TRUE)
  folder <- normalizePath(folder,winslash="/",mustWork=TRUE)
  message(plate," / ",mode," -> ",folder)
  if(mode=="plan") {
    fwrite(jobs,file.path(folder,"jobs.csv"))
    message(nrow(jobs)," datasets. No data generated or models fitted.")
    return(invisible(folder))
  }
  version <- if (mode == "data") assert_v3() else check_six_dependencies()
  scripts <- c(script_path, design_file)
  key <- file.path(folder,"run.rds")
  signature <- list(plate=plate,mode=mode,scripts=unname(tools::md5sum(scripts)),ids=jobs$id,seeds=jobs$seed,
    R=as.character(getRversion()),mixFunMap=version,
    GMMAT=if(mode!="data")as.character(getNamespaceVersion(loadNamespace("GMMAT"))),
    gemma=Sys.getenv(c("GEMMA_PATH","GEMMA_WSL_DISTRO")))
  if(file.exists(key) && !identical(readRDS(key),signature))
    stop("Job list, simulation code or environment changed. Move the previous run directory aside before retrying.")
  if(!file.exists(key)) {
    if (any(lengths(lapply(file.path(folder,c("inputs","scans","partial")),
                           list.files,pattern="[.]rds$"))>0L))
      stop("Missing run.rds for existing results. Move the previous run directory aside before retrying.")
    commit_rds(signature,key)
  }
  run_id <- unname(tools::md5sum(key))
  if (is.na(run_id)) stop("Unable to fingerprint ",key)
  fwrite(jobs,file.path(folder,"jobs.csv"))
  writeLines(capture.output(sessionInfo()),file.path(folder,"session.txt"))
  keep <- mode %in% c("data","smoke") || Sys.getenv("SAVE_INPUTS")=="1"
  if(keep) dir.create(file.path(folder,"inputs"),showWarnings=FALSE)
  if(mode!="data") dir.create(file.path(folder,"scans"),showWarnings=FALSE)
  dispatch_pending(jobs,folder,mode,keep,workers,script_path,run_id)
  if(mode=="data") return(invisible(folder))
  if(mode=="smoke") {
    z <- readRDS(file.path(folder,"scans",paste0(jobs$id,".rds")))
    report <- data.table(method=six_names,n_valid=as.integer(colSums(is.finite(z$p))),
      usable=as.logical(z$usable),seconds=as.numeric(z$elapsed),reason=as.character(z$reason))
    fwrite(report,file.path(folder,"smoke.csv"))
    print(report)
    return(invisible(folder))
  }
  out <- file.path(folder,"tables")
  summarise_scans(jobs,folder,out)
  write_tables(read_evidence(file.path(out,"replicates")),plate,out)
  message("New results saved in ",out)
  invisible(out)
}

figure_style <- function() {
  label <- c(mixfunmap="mixFunMap",ordinary_funmap="Functional Mapping",
    minp_gmmat="Time-point GMMAT-minP",rr_gwas="RR-GWAS",
    parameter_gmmat_minp="Parameter GMMAT-minP",gemma_mvlmm="GEMMA mvLMM")
  named <- function(x) setNames(x,names(label))
  list(methods=names(label),labels=label,
       colours=named(c("#0065AD","#D55E00","#008969","#8450AB","#60544A","#C93270")),
       symbols=named(c(16L,17L,15L,23L,4L,25L)),
       lines=named(c("solid","44","1343","82","13","6222")),
       line_mm=named(c(.84,.59,.59,.59,.63,.59)),
       point_scale=named(c(1.28,1,1,1.04,1.03,.98)),
       scenarios=c(none="Neither Q nor K",Q="Q only",K="K only",QK="Q+K"))
}

figure_theme <- function() {
  theme_bw(base_size=11.5,base_family="sans")+
    theme(panel.grid.major=element_line(colour="#E3E8ED",linewidth=.25),
          panel.grid.minor=element_blank(),
          panel.border=element_rect(colour="#45505A",fill=NA,linewidth=.36),
          panel.spacing=grid::unit(5.5,"pt"),
          strip.background=element_blank(),
          strip.text=element_text(size=15.5,colour="black",margin=margin(2,0,5,0)),
          strip.text.y.right=element_text(angle=-90,size=13.5,margin=margin(0,3,0,6)),
          axis.text=element_text(size=12,colour="black"),
          axis.title=element_text(size=15,colour="black"),
          axis.title.x=element_text(margin=margin(t=7)),
          axis.title.y=element_text(margin=margin(r=6)),
          axis.ticks=element_line(colour="#343434",linewidth=.32),
          axis.ticks.length=grid::unit(2.6,"pt"),
          plot.title=element_text(hjust=.5,size=14.5,face="plain",margin=margin(b=5)),
          plot.tag=element_text(size=21.5,hjust=0,vjust=1,face="plain"),
          plot.tag.position=c(0,1),plot.tag.location="plot",
          plot.margin=margin(4,4,4,4),legend.position="none")
}

method_scales <- function(s=figure_style()) {
  args <- list(name=NULL,limits=s$methods,breaks=s$methods,labels=s$labels,drop=FALSE)
  list(do.call(scale_colour_manual,c(list(values=s$colours),args)),
       do.call(scale_shape_manual,c(list(values=s$symbols),args)),
       do.call(scale_linetype_manual,c(list(values=s$lines),args)))
}

method_key <- function(p) {
  s <- figure_style()
  guide <- guide_legend(nrow=2,byrow=TRUE,
    override.aes=list(size=unname(2.6*s$point_scale),linewidth=unname(s$line_mm),fill="white"))
  k <- p+guides(colour=guide,shape=guide_legend(nrow=2,byrow=TRUE),
                linetype=guide_legend(nrow=2,byrow=TRUE))+
    theme(legend.position="bottom",legend.text=element_text(size=11.5,colour="black"),
          legend.key.width=grid::unit(35,"pt"),legend.key.height=grid::unit(17,"pt"),
          legend.key.spacing.x=grid::unit(13,"pt"),legend.key.spacing.y=grid::unit(3,"pt"),
          legend.margin=margin(1,1,1,1),legend.box.margin=margin(0,0,0,0))
  gt <- ggplotGrob(k)
  i <- which(gt$layout$name %in% c("guide-box","guide-box-bottom") &
             !vapply(gt$grobs,inherits,logical(1),"zeroGrob"))
  stopifnot(length(i)==1L)
  wrap_elements(full=gt$grobs[[i]])
}

with_key <- function(body,example) {
  wrap_plots(wrap_elements(full=body),method_key(example),ncol=1,
             heights=grid::unit.c(grid::unit(1,"null"),grid::unit(45,"pt")))+
    plot_annotation(theme=theme(plot.margin=margin(4,8,5,6)))
}

save_figure <- function(outdir,plot,stem,height,width=8.5,formats=c("pdf","png","tiff")) {
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  paths <- file.path(outdir,paste0(stem,".",formats))
  render_one <- function(i) {
    ext <- formats[i]
    f <- tempfile("render-",tmpdir=outdir,fileext=paste0(".",ext))
    on.exit(unlink(f),add=TRUE)
    dev <- switch(ext,pdf=grDevices::cairo_pdf,png=ragg::agg_png,tiff=ragg::agg_tiff)
    args <- list(filename=f,plot=plot,width=width,height=height,units="in",bg="white",
                 device=dev,dpi=if(ext=="tiff") 600 else 480,limitsize=FALSE)
    if(ext=="tiff") args$compression <- "lzw"
    do.call(ggsave,args)
    if(!file.exists(f) || file.size(f)<5000) stop("Incomplete figure ",paths[i])
    if(!file.copy(f,paths[i],overwrite=TRUE)) stop("Cannot write ",paths[i])
  }
  for(i in seq_along(paths)) render_one(i)
  invisible(paths)
}

reference_rule <- function(y=.05,rank=FALSE) {
  geom_hline(yintercept=y,colour=if(rank)"#6B7280" else "#4B5563",
             linetype=if(rank)"dotted" else "dashed",linewidth=.45)
}

power_axis <- function() {
  scale_y_continuous(breaks=seq(0,1,.25),labels=sprintf("%.2f",seq(0,1,.25)),
                     limits=c(0,1),expand=expansion(mult=.048))
}

effect_axis <- function(ticks=c(.05,.10,.15)) {
  scale_x_continuous(breaks=ticks,labels=sprintf("%.2f",ticks),
                     limits=c(.036,.164),expand=c(0,0))
}

separate_close <- function(z,step,gap,display_y=z$estimate) {
  z$xpos <- z$x
  id <- match(z$method,figure_style()$methods)
  scope <- if(is.null(z$scenario)) rep(1L,nrow(z)) else z$scenario
  groups <- interaction(scope,z$x,drop=TRUE)
  for(j in split(which(is.finite(display_y)),groups[is.finite(display_y)])) {
    j <- j[order(display_y[j],id[j])]
    clusters <- cumsum(c(TRUE,diff(display_y[j])>gap))
    for(ix in split(j,clusters)) {
      if(length(ix)<2L) next
      slots <- seq_along(ix)-(length(ix)+1)/2
      ix <- ix[order(id[ix])]
      z$xpos[ix] <- z$x[ix]+step*slots[order(abs(slots),slots)]
    }
  }
  z
}

method_plot <- function(z,lines=TRUE,cap=0,point=1.9) {
  s <- figure_style()
  z <- as.data.frame(z)
  z$method <- factor(z$method,levels=s$methods)
  stopifnot(!anyNA(z$method),all(c("xpos","estimate","lo","hi") %in% names(z)))
  z$lo[!is.finite(z$estimate)] <- z$hi[!is.finite(z$estimate)] <- NA_real_
  z <- z[order(-as.integer(z$method)),]
  p <- ggplot(z,aes(x=xpos,y=estimate,group=-as.integer(method),colour=method,
                    shape=method,linetype=method))+method_scales(s)+figure_theme()
  if(cap>0) {
    p <- p+geom_linerange(aes(ymin=lo,ymax=hi),linetype=1,linewidth=.4,show.legend=FALSE,na.rm=TRUE)+
      geom_segment(aes(x=xpos-cap/2,xend=xpos+cap/2,y=lo,yend=lo),
                   linetype=1,linewidth=.39,show.legend=FALSE,na.rm=TRUE)+
      geom_segment(aes(x=xpos-cap/2,xend=xpos+cap/2,y=hi,yend=hi),
                   linetype=1,linewidth=.39,show.legend=FALSE,na.rm=TRUE)
  } else {
    p <- p+geom_linerange(aes(ymin=lo,ymax=hi),linetype=1,linewidth=.33,show.legend=FALSE,na.rm=TRUE)
  }
  if(lines) p <- p+geom_line(aes(x=x,linewidth=method),na.rm=TRUE)+
    scale_linewidth_manual(values=s$line_mm,guide="none")
  p+geom_point(aes(size=method),stroke=.71,fill="white",na.rm=TRUE)+
    scale_size_manual(values=point*s$point_scale,guide="none")+labs(x=NULL,y=NULL)
}

null_panel <- function(z,ticks) {
  z$xpos <- match(z$method,figure_style()$methods)
  p <- method_plot(z,lines=FALSE,cap=.21,point=2.18)+
    scale_x_continuous(limits=c(.4,6.6),breaks=1:6,expand=c(0,0))+
    scale_y_continuous(breaks=ticks,expand=expansion(mult=.05))+
    expand_limits(y=0)+labs(y="FWER")+
    theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())
  p$layers <- c(list(reference_rule()),p$layers)
  p
}

plot_baseline <- function(t,outdir,plate,formats) {
  s <- figure_style()
  tab <- as.data.frame(t$summary)
  tab$scenario <- factor(tab$scenario,levels=names(s$scenarios),labels=s$scenarios)
  stopifnot(!anyNA(tab$scenario),setequal(unique(tab$method),s$methods))
  values <- function(z,name) {
    z$estimate <- z[[name]]
    z$lo <- z[[paste0(name,"_lcl")]]
    z$hi <- z[[paste0(name,"_ucl")]]
    z
  }
  if(plate=="Figure2") {
    ranks <- as.data.frame(t$rank_intervals)
    alt <- as.data.frame(t$summary)
    eff <- alt[alt$experiment=="alternative",]
    key <- c("scenario","effect_scale","method","rank_median")
    stopifnot(nrow(eff)==120L,nrow(ranks)==120L,!anyDuplicated(ranks[key]),
              nrow(merge(eff,ranks,by=key))==120L)
    a <- values(tab[tab$experiment=="null",],"fwer")
    fx <- facet_grid(cols=vars(scenario))
    side <- theme(plot.margin=margin(4,3,4,16))
    A <- null_panel(a,seq(0,1,.10))+fx+labs(tag="A")+side
    b <- values(tab[tab$experiment=="alternative",],"adjusted_power")
    cdat <- as.data.frame(ranks)
    cdat$scenario <- factor(cdat$scenario,levels=names(s$scenarios),labels=s$scenarios)
    cdat$estimate <- cdat$rank_median
    cdat$lo <- cdat$rank_lcl
    cdat$hi <- cdat$rank_ucl
    series <- function(z,rank_axis=FALSE) {
      z$x <- z$effect_scale
      z <- if(rank_axis) separate_close(z,.00362,.075,log10(z$estimate)) else separate_close(z,.00425,.033)
      method_plot(z,point=if(rank_axis)1.54 else 1.9)+fx+effect_axis()+side+
        theme(strip.text=element_blank(),strip.background=element_blank())
    }
    B <- series(b)+power_axis()+labs(tag="B",y="Calibrated Power")
    C <- series(cdat,rank_axis=TRUE)+scale_y_log10(breaks=c(1,10,100),labels=c("1","10","100"),
          expand=expansion(mult=.055))+expand_limits(y=c(1,100))+
          labs(tag="C",x="Relative QTL effect",y="Median Rank")
    C$layers <- c(list(reference_rule(10,TRUE)),C$layers)
    body <- wrap_plots(A,B,C,ncol=1,heights=c(.98,1,1))
    return(save_figure(outdir,with_key(body,B),"Figure2",9.52,width=9.56,formats=formats))
  }
  fwer <- plate=="FigureS1"
  target <- if(fwer) "null" else "alternative"
  d <- values(tab[tab$experiment==target,],if(fwer)"fwer" else "adjusted_power")
  panels <- lapply(c("N","T","SNR"),function(k) {
    z <- d[d$varied_factor %in% c(k,"baseline","effect"),]
    stopifnot(nrow(z)==72L)
    z$x <- as.numeric(z[[switch(k,N="n",T="T",SNR="snr")]])
    z <- separate_close(z,diff(range(z$x))*.04,if(fwer).021 else .043)
    z$variable <- k
    z
  })
  grid <- do.call(rbind,panels)
  grid$variable <- factor(grid$variable,levels=c("N","T","SNR"),
                          labels=c("Sample size","Time points","SNR"))
  ticks <- function(lim) {
    if(max(lim)>30) seq(50,200,50) else if(max(lim)>10) seq(6,14,2) else 2:6
  }
  p <- method_plot(grid)+
    facet_grid(rows=vars(scenario),cols=vars(variable),scales="free_x",switch="x")+
    scale_x_continuous(breaks=ticks,expand=expansion(mult=.125))+
    labs(y=if(fwer)"FWER" else "Calibrated Power")+
    theme(panel.spacing.y=grid::unit(8,"pt"),strip.placement="outside",strip.text.x.bottom=element_text(size=14,margin=margin(2,0,2,0)),
          axis.title.y=element_text(size=16,margin=margin(r=6)))
  if(fwer) {
    p <- p+scale_y_continuous(breaks=seq(0,1,.1),expand=expansion(mult=.045))+expand_limits(y=0)
    p$layers <- c(list(reference_rule()),p$layers)
  } else p <- p+power_axis()
  save_figure(outdir,with_key(p,p),plate,9.28,formats=formats)
}

panel_data <- function(t,key,by,groups,effects=FALSE) {
  methods <- figure_style()$methods
  if(effects) methods <- methods[c(1,2,5)]
  z <- as.data.frame(t[[key]])
  keys <- c("method",by)
  if(!all(keys %in% names(z)) || !setequal(z$method,methods) ||
     anyNA(z[keys]) || anyDuplicated(z[keys]) ||
     any(table(factor(z$method,levels=methods))!=groups)) {
    stop("Incomplete or duplicated panel data in ",key)
  }
  if(key=="a_fwer") z$estimate <- z$nominal_fwer
  z$lo <- z$lcl
  z$hi <- z$ucl
  stopifnot(all(c("estimate","lo","hi") %in% names(z)))
  z
}

panel_text <- function(tag=NULL,title=NULL) {
  list(labs(tag=tag,title=title),
       theme(plot.tag=element_text(size=17.5),plot.margin=margin(7,5,5,5),
             axis.title=element_text(size=12.5),axis.text=element_text(size=10.5),
             plot.title=element_text(size=13.5,margin=margin(b=5))))
}

plot3 <- function(t,outdir,formats) {
  s <- figure_style()
  a <- panel_data(t,"a_fwer",character(),1)
  A <- null_panel(a,seq(0,1,.10))+panel_text("A")
  joint <- function(key,tag) {
    z <- panel_data(t,key,"rho",5)
    stopifnot(isTRUE(all.equal(sort(unique(z$rho)),c(.05,.08,.10,.12,.15))))
    z$x <- z$rho
    z <- separate_close(z,.00435,.038)
    method_plot(z)+power_axis()+effect_axis()+
      labs(x="Relative QTL effect",y="Calibrated Power")+panel_text(tag)
  }
  B <- joint("b_power","B")
  C <- joint("c_power","C")+labs(y=NULL)
  d <- panel_data(t,"de_recovery",c("L","metric"),6)
  f <- panel_data(t,"f_f1","L",3)
  stopifnot(all(f$metric=="f1"),all(f$lo>=0,na.rm=TRUE),all(f$hi<=1,na.rm=TRUE),
            all(f$n_denominator<=f$n_usable))
  d <- rbind(d,f[names(d)])
  d$step <- match(d$L,c(1,5,10))
  stopifnot(all(d$n==c(100,500,1000)[d$step]),setequal(d$metric,c("recall","fdr","f1")))
  recovery <- function(metric,tag,ylab,axis) {
    z <- d[d$metric==metric,]
    z$xpos <- z$step+(match(z$method,s$methods)-3.5)*.12
    method_plot(z,lines=FALSE,cap=.075,point=1.92)+
      scale_x_continuous(breaks=1:3,labels=c("1","5","10"),
                         limits=c(.49,3.51),expand=c(0,0))+
      axis+labs(x="Causal loci",y=ylab)+panel_text(tag)
  }
  D <- recovery("recall","D","Recall",power_axis())
  fdr_axis <- list(expand_limits(y=0),scale_y_continuous(
    breaks=function(y)pretty(y,4),expand=expansion(mult=.07)))
  E <- recovery("fdr","E","FDR",fdr_axis)
  Fpanel <- recovery("f1","F","F1 score",power_axis())+
    theme(axis.title.y=element_text(size=11.5,margin=margin(r=3)),
          plot.margin=margin(7,5,5,19),plot.tag.position=c(-.063,1))
  tick_padding <- c(pdf=3.26532421875,png=1.8970875,tiff=2.059695)
  paths <- lapply(formats,function(ext) {
    final <- Fpanel+theme(axis.text.x=element_text(margin=margin(t=2.3,b=unname(tick_padding[ext]))))
    body <- wrap_plots(A,B,C,D,E,final,ncol=3,byrow=TRUE,axis_titles="collect_x")
    save_figure(outdir,with_key(body,B),"Figure3",6.52,width=10,formats=ext)
  })
  if(length(paths)==1L) return(invisible(paths[[1L]]))
  invisible(unlist(paths))
}

plot_s3 <- function(t,outdir,formats) {
  power <- panel_data(t,"power",c("parameter","percent"),15)
  errors <- panel_data(t,"rmse",c("parameter","percent"),15,TRUE)
  labels <- list(A=expression("Increase in asymptote ("*italic(A)*")"),
                 k=expression("Increase in growth rate ("*italic(k)*")"),
                 t0=expression("Decrease in inflection time ("*italic(t)[0]*")"))
  rmse_limits <- function(k) {
    q <- errors[if(k=="k") errors$parameter=="k" else errors$parameter!="k",]
    hi <- max(c(q$estimate,q$hi,0),na.rm=TRUE)
    c(0,if(hi>0)hi else 1)
  }
  column <- function(parameter,top) {
    z <- if(top) power else errors
    z <- z[z$parameter==parameter,]
    pct <- if(parameter=="k") seq(20,100,20) else seq(5,25,5)
    stopifnot(setequal(z$percent,pct))
    xs <- pct
    z$x <- z$percent
    gap <- if(top) .032 else .033*rmse_limits(parameter)[2L]
    z <- separate_close(z,diff(range(xs))*.034,gap)
    p <- method_plot(z,point=2.0)+
      scale_x_continuous(breaks=xs,labels=as.character(xs),
                         limits=range(xs)+c(-.13,.13)*diff(range(xs)),expand=c(0,0))
    first <- parameter=="A"
    if(top) {
      p <- p+power_axis()+labs(y=if(first)"Calibrated Power")+
        panel_text(if(first)"A",labels[[parameter]])+
        theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
              plot.title=element_text(size=12.2))
    } else {
      p <- p+scale_y_continuous(limits=rmse_limits(parameter),expand=expansion(mult=.065))+
        labs(x="Relative QTL effect (%)",y=if(first)"Baseline-scaled RMSE (%)")+
        panel_text(if(first)"B")
    }
    if(first) p <- p+theme(plot.margin=margin(6,5,6,21),plot.tag.position=c(-.066,1))
    p
  }
  panels <- c(lapply(names(labels),column,top=TRUE),lapply(names(labels),column,top=FALSE))
  body <- wrap_plots(panels,ncol=3,byrow=TRUE,axis_titles="collect_x")
  save_figure(outdir,with_key(body,panels[[1L]]),"FigureS3",6.8,width=9.4,formats=formats)
}

draw_figure <- function(plate,tables,outdir,formats=c("pdf","png","tiff")) {
  stopifnot(length(plate)==1L,plate %in% c("Figure2","Figure3","FigureS1","FigureS2","FigureS3","FigureS4"),
            length(formats)>0L,all(formats %in% c("pdf","png","tiff")))
  if("pdf" %in% formats && !capabilities("cairo")) stop("PDF export requires Cairo support in R.")
  if(any(formats!="pdf") && !requireNamespace("ragg",quietly=TRUE)) stop("Install ragg for PNG or TIFF export.")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(),add=TRUE)
  switch(plate,Figure3=plot3(tables,outdir,formats),
         FigureS3=plot_s3(tables,outdir,formats),
         FigureS4=plot_s4(tables,outdir,formats),
         plot_baseline(tables,outdir,plate,formats))
}

benchmark_data <- function(t) {
  s <- figure_style()
  a <- as.data.table(t$performance)
  each <- as.data.table(t$measurements)
  keys <- c("method","N","M","T")
  stopifnot(nrow(a)==60L, nrow(each)==300L, !anyDuplicated(a,by=keys),
    !anyDuplicated(each,by=c("method","id")), setequal(a$method,s$methods),
    all(a$method_name==s$labels[a$method]), all(each$method_name==s$labels[each$method]),
    all(a$cap==8L), all(each$cap==8L), all(each$time_s>0), all(each$rss_mib>0),
    all(a$n==5L), all(a$n_time==5L), all(a$n_rss==5L))
  med <- each[,.(nr=.N,nok=sum(usable),seconds=median(time_s),mib=median(rss_mib)),by=keys]
  q <- merge(a,med,by=keys)
  stopifnot(nrow(q)==60L, all(q$nr==5L), all(q$nok==q$usable),
    all(q$nok>=0 & q$nok<=q$nr),
    max(abs(q$time_s-q$seconds))<1e-10,max(abs(q$rss_mib-q$mib))<1e-8)
  axes <- list(N=c(50L,100L,200L,300L),M=c(500L,1000L,2000L,3000L),T=c(6L,10L,14L,20L))
  sets <- list(N=a[M==500L & T==10L],M=a[N==100L & T==10L],T=a[N==100L & M==500L])
  for(k in names(sets)) {
    p <- sets[[k]]
    stopifnot(nrow(p)==24L, setequal(p[[k]],axes[[k]]),
              all(table(p[[k]],factor(p$method,levels=s$methods))==1L))
    p <- as.data.frame(p)
    p$x <- p[[k]]
    p$method <- factor(p$method,levels=s$methods)
    sets[[k]] <- p[order(-as.integer(p$method),p$x),]
  }
  sets
}

benchmark_panels <- function(t) {
  s <- figure_style()
  sets <- benchmark_data(t)
  xlab <- c("Population size (N)","Markers (M)","Time points (T)")
  sec <- unlist(lapply(sets,function(d) d$time_s))
  mib <- unlist(lapply(sets,function(d) d$rss_mib))
  time_range <- range(.006,145,sec*.9,sec*1.1)
  rss_max <- max(2750,ceiling(max(mib)*1.05/250)*250)
  panel <- function(j,top) {
    z <- sets[[j]]
    ticks <- sort(unique(z$x))
    span <- diff(range(ticks))
    z$estimate <- if(top) z$time_s else z$rss_mib
    shift <- c(mixfunmap=0,ordinary_funmap=0,minp_gmmat=0,rr_gwas=0,
               parameter_gmmat_minp=.045,gemma_mvlmm=-.045)
    z$xpos <- z$x+unname(shift[as.character(z$method)])*span
    time_ticks <- c(.01,.03,.1,.3,1,3,10,30,100)
    yaxis <- if(top) {
      scale_y_log10(breaks=time_ticks,labels=c("0.01","0.03","0.1","0.3","1","3","10","30","100"),
                    limits=time_range,expand=c(0,0))
    } else {
      scale_y_continuous(breaks=seq(0,rss_max,if(rss_max>4000) 1000 else 500),labels=scales::label_comma(accuracy=1),
                         limits=c(0,rss_max),expand=c(0,0))
    }
    first <- j==1L
    ggplot(z,aes(x=x,y=estimate,colour=method,shape=method,linetype=method,
                 group=-as.integer(method)))+
      geom_line(aes(x=xpos,linewidth=method))+
      geom_point(aes(x=xpos,size=method),stroke=.74,fill="white")+
      method_scales(s)+
      scale_linewidth_manual(values=s$line_mm*.91,guide="none")+
      scale_size_manual(values=s$point_scale*2.10,guide="none")+
      scale_x_continuous(breaks=ticks,labels=scales::label_comma(accuracy=1),
                         limits=range(ticks)+c(-.096,.096)*span,expand=c(0,0))+
      yaxis+
      labs(x=if(!top)xlab[j],y=if(first)if(top)"Wall time (s, log scale)" else "Peak RSS (MiB)",
           tag=if(first)if(top)"A" else "B")+
      figure_theme()+
      theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour="#DDE5EB",linewidth=.31),
            panel.border=element_rect(colour="#96AAB9",fill=NA,linewidth=.36),
            axis.title=element_text(size=13.5),axis.text=element_text(size=10.8),
            axis.text.x=if(top)element_blank() else element_text(margin=margin(t=3)),
            axis.ticks.x=if(top)element_blank() else element_line(colour="#647E8D",linewidth=.28),
            axis.ticks.y=element_line(colour="#647E8D",linewidth=.28),
            plot.margin=margin(6,6,6,if(first)21 else 5),
            plot.tag=element_text(size=18,face="bold",colour="#17394D"),
            plot.tag.position=c(-.065,1))
  }
  c(lapply(1:3,panel,top=TRUE),lapply(1:3,panel,top=FALSE))
}

plot_s4 <- function(t,outdir,formats) {
  panels <- benchmark_panels(t)
  body <- wrap_plots(panels,ncol=3,byrow=TRUE,heights=c(1,1))
  figure <- wrap_plots(method_key(panels[[1L]]),wrap_elements(full=body),ncol=1,
           heights=grid::unit.c(grid::unit(47,"pt"),grid::unit(1,"null")))+
    plot_annotation(theme=theme(plot.margin=margin(6,8,6,6)))
  save_figure(outdir,figure,"FigureS4",7.30,width=10.15,formats=formats)
}

plot_files <- list(Figure2 = c("summary", "rank_intervals"),
                   Figure3 = c("a_fwer", "b_power", "c_power", "de_recovery", "f_f1"),
                   FigureS1 = "summary", FigureS2 = "summary",
                   FigureS3 = c("power", "rmse"), FigureS4 = c("performance", "measurements"))

plot_saved <- function(folder, figures, out, formats) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
  tables <- lapply(plot_files[figures], function(nms) setNames(vector("list", length(nms)), nms))
  for (fig in figures) for (nm in plot_files[[fig]]) {
    path <- file.path(folder, fig, paste0(nm, ".csv"))
    if (!file.exists(path)) stop("Missing figure data: ", path, ". No simulation started.")
    tables[[fig]][[nm]] <- fread(path, na.strings = c("", "NA"))
  }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (fig in figures) {
    draw_figure(fig, tables[[fig]], out, formats)
    message(fig, " -> ", out)
  }
  invisible(out)
}

planned_jobs <- function(design_file, plate, b, a) {
  design <- fread(design_file, na.strings = "NA")
  spec <- design_plan(plate)
  stopifnot(!anyDuplicated(design$design), all(spec$design %in% design$design))
  d <- design[match(spec$design, design)]
  if (!isTRUE(all.equal(d[, names(spec), with = FALSE][, projection := NULL],
                        copy(spec)[, projection := NULL], check.attributes = FALSE)))
    stop("Design cells do not match the selected experiment.")
  d[, projection := spec$projection]
  d[, count := pmin(replicates, fifelse(experiment == "null", b, a))]
  jobs <- d[, .(replicate = seq_len(count), seed = seed_offset + seq_len(count)), by = names(spec)]
  jobs[, id := sprintf("%s_r%04d", design, replicate)]
  jobs
}

check_simulation <- function(archive, design_file) {
  planned <- planned_jobs(design_file, "all", 300L, 200L)
  jobs <- fread(file.path(archive, "replicates", "jobs.csv"), na.strings = "NA")
  stopifnot(nrow(jobs) == 23500L, sum(jobs$experiment == "null") == 9300L,
            isTRUE(all.equal(planned, jobs[match(planned$id, id)], check.attributes = FALSE)))
  evidence <- read_evidence(file.path(archive, "replicates"))
  stopifnot(nrow(evidence$records) == 141000L, nrow(evidence$cuts) == 186L,
            nrow(evidence$single) == 3000L)
  compare_table <- function(expected, actual, label) {
    key <- intersect(c("id", "scenario", "effect_scale", "experiment", "n", "T", "snr",
                       "rho", "L", "method", "metric", "parameter", "percent", "bank"),
                     names(expected))
    stopifnot(setequal(names(expected), names(actual)), nrow(expected) == nrow(actual))
    setcolorder(actual, names(expected))
    setorderv(expected, key)
    setorderv(actual, key)
    diff <- all.equal(as.data.frame(expected), as.data.frame(actual),
                      tolerance = 1e-10, check.attributes = FALSE)
    if (!isTRUE(diff)) stop(label, " differs from saved data: ", paste(diff, collapse = " / "))
  }
  compare_table(fread(file.path(archive, "replicates", "calibration.csv")), copy(evidence$cuts), "Calibration")
  for (fig in study_plates) {
    vals <- switch(fig, Figure3 = figure3_tables(evidence), FigureS3 = figureS3_tables(evidence),
                   baseline_tables(evidence, fig))
    for (nm in names(vals)) {
      path <- file.path(archive, fig, paste0(nm, ".csv"))
      compare_table(fread(path, na.strings = c("NA","")), vals[[nm]], path)
    }
    message(fig, " checked against replicate records.")
  }
  benchmark_data(lapply(setNames(plot_files$FigureS4, plot_files$FigureS4),
                         function(nm) fread(file.path(archive, "FigureS4", paste0(nm, ".csv")))))
  message("Simulation checks passed.")
  invisible(TRUE)
}

simulation_main <- function(script, args) {
  root <- dirname(script)
  design_file <- file.path(root, "inputs", "simulation", "design.csv")
  archive <- file.path(root, "results", "simulation")
  output <- file.path(root, "results", "rerun", "simulation")
  action <- if (length(args) && !startsWith(args[1], "--")) args[1] else "plot"
  flags <- if (length(args) && !startsWith(args[1], "--")) args[-1] else args
  keys <- sub("=.*", "", flags)
  allowed <- c("plot", "check", "plan", "summarize", "data", "smoke", "full")
  if (!action %in% allowed || anyDuplicated(keys) ||
      any(!grepl("^--(rerun|figure=.+|out=.+|formats=.+|(null|alt|cores)=[1-9][0-9]*)$", flags)))
    stop("See README.md for modes and flags. Available modes: ", paste(allowed, collapse = ", "))
  opt <- function(key, default) if (key %in% keys) sub("^[^=]+=", "", flags[match(key,keys)]) else default
  plate <- opt("--figure", "all")
  if (!plate %in% c("all", names(plot_files))) stop("Unknown figure: ", plate)
  rerun <- "--rerun" %in% flags
  if (rerun && action != "plot") stop("--rerun only selects the tables read by plot mode.")
  if (plate == "FigureS4" && (rerun || action != "plot"))
    stop("FigureS4 is a separate, archived eight-core benchmark. Use plot --figure=FigureS4.")
  if (action == "check") return(check_simulation(archive, design_file))
  b <- as.integer(opt("--null", 300L))
  a <- as.integer(opt("--alt", 200L))
  stopifnot(b %in% 1:300, a %in% 1:200)
  formats <- unique(strsplit(opt("--formats", "pdf"), ",", fixed = TRUE)[[1]])
  stopifnot(length(formats) > 0, all(formats %in% c("pdf","png","tiff")))
  if (action != "plot") {
    folder <- run_study(script, action, plate, opt("--cores", 1L), b, a, output,
                        archive, design_file)
    if (!action %in% c("summarize", "full")) return(invisible(folder))
  } else if (rerun) {
    folder <- file.path(output, "runs", plate, paste0("null",b,"_alt",a), "full", "tables")
  } else {
    folder <- archive
  }
  figures <- if (plate != "all") plate else if (action == "plot" && !rerun) names(plot_files) else study_plates
  plot_saved(folder, figures, opt("--out", file.path(folder,"redrawn")), formats)
}

if (!isTRUE(get0(".methods_only", inherits = FALSE))) {
  script_path <- local({
    files <- unlist(lapply(sys.frames(), function(f) f$ofile))
    cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
    path <- if (length(files)) tail(files, 1L) else if (length(cli)) cli[1] else "01_simulation.R"
    normalizePath(path, winslash = "/", mustWork = TRUE)
  })
  simulation_main(script_path, if (sys.nframe() == 0L) commandArgs(TRUE) else character())
}
