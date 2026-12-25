trait <- "wheat_height"

options(stringsAsFactors = FALSE)
script_dir <- local({
  files <- unlist(lapply(sys.frames(), function(f) f$ofile))
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  path <- if (length(files)) tail(files, 1L) else cli
  if (length(path)) dirname(normalizePath(path[1L], winslash = "/")) else getwd()
})
flags <- if (sys.nframe() == 0L) commandArgs(trailingOnly = TRUE) else character()
mode <- "plot"
if (length(flags) && !startsWith(flags[1], "--")) {
  mode <- tolower(flags[1])
  flags <- flags[-1]
}
if (!mode %in% c("plot", "check", "full") ||
    any(!grepl("^--(rerun|cores=[1-9][0-9]*|out=.+)$", flags)) ||
    ("--rerun" %in% flags && mode != "plot"))
  stop("Use plot [--rerun] [--out=DIR], check, or full [--cores=N] [--out=DIR].")
option_value <- function(key, default) {
  prefix <- paste0("--", key, "=")
  x <- flags[startsWith(flags, prefix)]
  if (length(x) > 1L) stop("Duplicate option --", key)
  if (length(x)) substring(x, nchar(prefix) + 1L) else default
}
cores <- as.integer(option_value("cores", 1L))
inputs_dir <- file.path(script_dir, "inputs", trait)
official_dir <- file.path(script_dir, "results", trait)
is_official <- mode != "full" && !"--rerun" %in% flags
results_dir <- if (is_official) official_dir else file.path(script_dir, "results", "rerun", trait)
figure_dir <- option_value("out", file.path(results_dir, "redrawn"))
if (mode != "check") {
  if (mode == "plot" && !dir.exists(results_dir)) stop("Missing results in ", results_dir)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  figure_dir <- normalizePath(figure_dir, winslash = "/", mustWork = TRUE)
}
if (mode == "full") {
  methods_env <- new.env(parent = globalenv())
  methods_env$.methods_only <- TRUE
  source(file.path(script_dir, "01_simulation.R"), local = methods_env, encoding = "UTF-8")
  methods_env$check_six_dependencies()
  extra_scans <- methods_env$crop_scans
}

dat <- file.path(results_dir, "source_data")
scans <- file.path(results_dir, "scans")
chromosomes <- paste0("chr", rep(1:7, each = 3), c("A", "B", "D"))
years <- 2016:2018
tmk <- paste0("RAC875_rep_c105718_", c(304, 585, 672))
tmk_labels <- c("TMK1 (4B)", "TMK1 (4D)", "TMK1 (4B)")
focal <- c(tmk[1:2], "Kukri_c31546_66", "wsnp_Ex_c7168_12311649")
loci <- c(tmk_labels[1:2], "SPS1", "bHLH089")
significant <- 0.05 / 3270
suggestive <- 1 / 18583

write_gz <- function(x, path) {
  con <- gzfile(path, "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

write_src <- function(x, file) write.csv(x, file.path(dat, file), row.names = FALSE, na = "")
read_src <- function(file) read.csv(file.path(dat, file), check.names = FALSE)

read_panels <- function() {
  baseline <- readRDS(file.path(inputs_dir, "analysis_inputs_FPWW012_height.rds"))
  hard <- readRDS(file.path(inputs_dir, "analysis_inputs_FPWW012_height_ordinary3class_v2.rds"))
  stopifnot(identical(baseline$pheno, hard$pheno), identical(baseline$index, hard$index),
            identical(dimnames(baseline$geno), dimnames(hard$geno_hardcall)),
            all(hard$geno_hardcall %in% c(0:2, NA)))
  baseline$hardcall <- hard$geno_hardcall
  baseline$dates <- as.Date("2016-04-11") + baseline$index
  validation <- readRDS(file.path(inputs_dir, "panel_303.rds"))
  panels <- list("2016" = baseline)
  for (year in 2017:2018) {
    p <- validation
    x <- read.csv(file.path(inputs_dir, paste0(year, "_height_full_panel.csv")), check.names = FALSE)
    p$dates <- as.Date(x$date)
    p$index <- as.numeric(p$dates - p$dates[1])
    p$pheno <- as.matrix(x[, -1, drop = FALSE])
    rownames(p$pheno) <- p$index
    panels[[as.character(year)]] <- p
  }
  for (i in seq_along(panels)) {
    p <- panels[[i]]
    ids <- colnames(p$pheno)
    mm <- p$marker_map
    mm$chrom[mm$chrom == ""] <- NA_character_
    p$map <- data.frame(marker = mm$marker_id, chr = mm$chrom, pos = mm$start,
                        mapped = is.finite(mm$start) & !is.na(mm$chrom))
    stopifnot(nrow(p$geno) == c(18583, 18557, 18557)[i], !anyDuplicated(ids),
              length(ids) == c(307, 303, 303)[i], nrow(p$pheno) == c(22, 18, 29)[i],
              length(p$index) == nrow(p$pheno), all(diff(p$index) > 0),
              identical(ids, colnames(p$geno)), identical(ids, rownames(p$Q)),
              identical(ids, rownames(p$K)), identical(ids, colnames(p$K)),
              all(is.finite(p$geno)), all(is.finite(p$pheno)), all(p$pheno >= 0),
              ncol(p$Q) == 5L, isSymmetric(p$K), all(is.finite(p$Q)),
              identical(rownames(p$geno), p$map$marker), !anyDuplicated(p$map$marker),
              all(c(focal, tmk) %in% p$map$marker))
    panels[[i]] <- p
  }
  j <- match(validation$marker_map$marker_id, baseline$marker_map$marker_id)
  shared <- !is.na(j)
  stopifnot(sum(shared) == 18554L, all(colnames(validation$geno) %in% colnames(baseline$geno)))
  for (allele in c("allele_1", "allele_2"))
    stopifnot(all(validation$marker_map[[allele]][shared] == baseline$marker_map[[allele]][j[shared]]))
  panels
}

fit_height <- function(p, year) {
  fit <- mixFunMap::fit_mixfunmap(
    pheno = p$pheno, index = p$index, Q = p$Q, K = p$K, mean = mixFunMap::mean_logistic(),
    residual = "sad1", engine = "auto", fix_tau3 = FALSE,
    max_outer = 60L, max_reml_optim = 150L, tol_theta = .01, reml_every = 1L
  )
  if (!isTRUE(fit$usable)) stop("Unusable null model for ", year)
  saveRDS(fit, file.path(scans, paste0(year, "_null.rds")))
  b <- as.matrix(mixFunMap::scan_mixfunmap(
    fit, geno = p$geno, test = "wald", cores = cores, max_outer_snp = 12L, tol_theta = .025
  )$beta)
  valid <- function(x) is.finite(x[, "pval"]) & x[, "pval"] > 0 & x[, "pval"] <= 1 &
    x[, "converged"] > 0 & x[, "outer_converged"] > 0
  stopifnot(identical(rownames(b), p$map$marker))
  retry <- !valid(b) | is.na(valid(b))
  if (any(retry)) {
    repaired <- as.matrix(mixFunMap::scan_mixfunmap(
      fit, geno = p$geno[retry, , drop = FALSE], test = "wald", cores = cores,
      max_outer_snp = 40L, tol_theta = .01
    )$beta)
    stopifnot(identical(rownames(repaired), rownames(b)[retry]))
    b[retry, colnames(repaired)] <- repaired
  }
  scan <- data.frame(p$map, stat = b[, "wald3df"], df = 3L, pval = b[, "pval"],
                     converged = b[, "converged"] > 0, outer_converged = b[, "outer_converged"] > 0,
                     retried = retry, b[, c("betaA", "betaK", "betaT0")], valid = valid(b))
  write_gz(scan, file.path(scans, paste0(year, "_scan.tsv.gz")))
  if (!isTRUE(all(scan$valid))) stop("Inspect the ", year, " scan for failed markers.")

  g <- p$geno[focal, , drop = FALSE]
  if (year == 2016L) hc <- p$hardcall[focal, , drop = FALSE] else {
    hc <- g
    hc[!(hc %in% 0:2)] <- NA_real_
  }
  cv <- mixFunMap::estimate_genotype_curves(
    list(fit_null = fit, beta = b, optimization = "auto"),
    geno = g, snp = focal, hardcall = hc, background = "refit",
    max_outer_snp = 40L, tol_theta = .01
  )
  effect <- mixFunMap::estimate_genetic_sd(cv, method = "conditional", weights = "observed")
  if (year == 2016L)
    saveRDS(list(markers = focal, genotype_curves = cv, genetic_sd = effect),
            file.path(scans, "fip1_top4_interpretability.rds"))
  list(scan = scan, curves = cv$curves, effects = effect$curve)
}

fm_block <- function(block, pheno, index, null_fit) {
  mixFunMap::scan_ordinary_funmap(
    pheno = pheno, geno = block$geno, index = index, marker_map = block$map,
    null_fit = null_fit, genetic_model = "genotypic", genotype_levels = 0:2,
    missing_genotype = "omit", sparse_group = "omit", min_group_n = 5L,
    maxit = 300L, reltol = 1e-8
  )
}

run_fm <- function(p) {
  null_fit <- mixFunMap::fit_ordinary_funmap(p$pheno, p$index, maxit = 300L, reltol = 1e-8)
  rows <- seq_len(nrow(p$hardcall))
  blocks <- lapply(split(rows, ceiling(rows / 128)), function(i) {
    list(geno = p$hardcall[i, , drop = FALSE], map = p$map[i, c("marker", "chr", "pos")])
  })
  if (cores > 1L) {
    cl <- parallel::makeCluster(min(cores, length(blocks)))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(paths) { .libPaths(paths); TRUE }, .libPaths())
    tab <- parallel::parLapplyLB(cl, blocks, fm_block, pheno = p$pheno, index = p$index,
                                null_fit = null_fit, chunk.size = 1L)
  } else tab <- lapply(blocks, fm_block, pheno = p$pheno, index = p$index, null_fit = null_fit)
  fm <- do.call(rbind, tab)
  write_gz(fm, file.path(scans, "ordinary_funmap_results.tsv.gz"))
  stopifnot(identical(fm$marker, p$map$marker), all(fm$converged))
  fm
}

run_tp <- function(p) {
  tp <- mixFunMap::scan_minp_gmmat(
    pheno = p$pheno, geno = p$geno, index = p$index, Q = p$Q, K = p$K,
    marker_map = p$map[, c("marker", "chr", "pos")], correction = "bonferroni",
    maxiter = 200L, tol = 1e-5, primary_optimizer = "AI", fallback_optimizer = "Brent",
    verbose = FALSE, ncores = cores
  )
  write_gz(tp, file.path(scans, "minp_results.tsv.gz"))
  stopifnot(identical(tp$marker, p$map$marker), all(tp$n_index_valid == 22L))
  tp
}

prune_chr <- function(z, cutoff, win = 50L, step = 5L) {
  m <- ncol(z)
  keep <- rep(TRUE, m)
  for (start in seq.int(1L, max(1L, m - 1L), by = step)) {
    idx <- start:min(m, start + win - 1L)
    idx <- idx[keep[idx]]
    if (length(idx) < 2L) next
    corr <- crossprod(z[, idx, drop = FALSE]) / (nrow(z) - 1L)
    for (a in seq_len(length(idx) - 1L)) {
      if (!keep[idx[a]]) next
      b <- (a + 1L):length(idx)
      drop <- b[keep[idx[b]] & corr[a, b]^2 > cutoff]
      keep[idx[drop]] <- FALSE
    }
  }
  sum(keep)
}

height_thresholds <- function(p) {
  grid <- c(.2, .5, .8)
  M <- nrow(p$geno)
  counts <- vapply(chromosomes, function(chr) {
    ii <- which(p$map$chr == chr)
    ii <- ii[order(p$map$pos[ii])]
    z <- scale(t(p$geno[ii, , drop = FALSE]))
    vapply(grid, function(x) prune_chr(z, x), integer(1))
  }, integer(length(grid)))
  effective <- as.integer(rowSums(counts))
  stopifnot(.05 / effective[1] == significant, 1 / M == suggestive)
  rec <- function(label, n, alpha) list(label = label, M_eff = n, threshold = alpha / n)
  thresholds <- list(bonferroni = rec(sprintf("Bonferroni (0.05/%d)", M), M, .05),
                     suggestive = rec(sprintf("Suggestive (1/%d)", M), M, 1))
  for (i in seq_along(grid)) {
    value <- format(grid[i], decimal.mark = ".")
    label <- sprintf("M_eff LD-prune r2=%s (0.05/%d)", value, effective[i])
    thresholds[[paste0("meff_r2_", value)]] <- rec(label, effective[i], .05)
  }
  list(M = M, primary_r2 = .2, r2_grid = grid, thresholds = thresholds)
}

write_2016 <- function(mix, fm, tp, extra) {
  stopifnot(identical(mix$marker, fm$marker), identical(mix$marker, tp$marker),
            !anyDuplicated(extra$marker), setequal(mix$marker, extra$marker))
  extra <- extra[match(mix$marker, extra$marker), ]
  z <- data.frame(mix[, c("marker", "chr", "pos", "mapped")],
                  mix = mix$pval, fm = fm$pval, tp = tp$pval,
                  rr = extra$rr, pg = extra$pg, mv = extra$mv)
  z$mapped <- z$mapped & z$chr %in% chromosomes
  write_gz(z, file.path(dat, "height_2016.tsv.gz"))
  lambda <- function(stat, df) median(stat) / qchisq(.5, df)
  audit <- data.frame(
    method = c("mix", "fm", "tp", "rr", "pg", "mv"),
    label = c("mixFunMap", "Functional Mapping", "Time-point GMMAT-minP",
              "RR-GWAS", "Parameter GMMAT-minP", "GEMMA mvLMM"),
    source = c("mix", "fm", "tp", "rr", "pg", "mv"),
    lambda = c(lambda(mix$stat, 3), lambda(fm$stat[fm$df == 3], 3), NA,
               lambda(qchisq(z$rr, 3, lower.tail = FALSE), 3), NA,
               lambda(qchisq(z$mv, 22, lower.tail = FALSE), 22)),
    n_qq = nrow(z), n_mapped = sum(z$mapped)
  )
  for (i in seq_len(nrow(audit))) {
    p <- z[[audit$method[i]]]
    audit$sig[i] <- sum(p < significant)
    audit$suggestive_only[i] <- sum(p >= significant & p < suggestive)
    audit$peak[i] <- z$marker[which.min(p)]
    audit$min_p[i] <- min(p)
  }
  write_src(audit, "methods.csv")
  tables <- list(mixfunmap = mix, ordinary_funmap = fm, minp = tp)
  combined <- lapply(names(tables), function(key) {
    x <- tables[[key]]
    data.frame(mix[, c("marker", "chr", "pos", "mapped")], pval = x$pval,
               converged = x$converged,
               outer_converged = if (key == "mixfunmap") x$outer_converged else NA,
               method = key, valid = is.finite(x$pval) & x$pval > 0 & x$pval <= 1 & x$converged)
  })
  write_gz(do.call(rbind, combined), file.path(scans, "three_method_results.tsv.gz"))
  hits <- match(audit$peak[1:3], z$marker)
  summary <- data.frame(method = names(tables), n_markers_requested = nrow(z),
                        n_valid = vapply(combined, function(x) sum(x$valid), integer(1)),
                        lambda_gc = audit$lambda[1:3], top_marker = z$marker[hits],
                        top_chr = z$chr[hits], top_pos = z$pos[hits], top_p = audit$min_p[1:3],
                        n_genomewide_significant = audit$sig[1:3], genomewide_alpha = significant)
  summary$valid_fraction <- summary$n_valid / nrow(z)
  write.table(summary, file.path(scans, "method_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

write_years <- function(panels, estimates) {
  associations <- traits <- leads <- curves <- effects <- counts <- list()
  for (i in seq_along(panels)) {
    year <- years[i]
    p <- panels[[i]]
    m <- estimates[[i]]$scan
    calendar <- function(t) as.character(p$dates[match(t, p$index)])
    if (year == 2016L) {
      obs <- data.frame(day = p$index, date = p$dates, p$pheno, check.names = FALSE)
      write_gz(obs, file.path(dat, "phenotype_height_FPWW012_matrix.tsv.gz"))
    } else {
      traits[[i - 1L]] <- data.frame(year, date = p$dates, day = p$index,
                                     mean_m = rowMeans(p$pheno), p$pheno, check.names = FALSE)
    }
    keep <- m$mapped & m$chr %in% chromosomes & is.finite(m$pos)
    associations[[i]] <- data.frame(
      year, marker = m$marker, chr = m$chr, pos_bp = m$pos, plotted = keep, p = m$pval,
      rank = rank(m$pval, ties.method = "min"), tmk1 = tmk_labels[match(m$marker, tmk)]
    )
    ids <- match(tmk, m$marker)
    leads[[i]] <- data.frame(
      associations[[i]][ids, ], A_m = m$betaA[ids], K = m$betaK[ids], T0_days = m$betaT0[ids],
      significance = ifelse(m$pval[ids] < significant, "significant",
                            ifelse(m$pval[ids] < suggestive, "suggestive", "below")),
      used_for_curves = tmk %in% focal
    )
    counts[[i]] <- data.frame(year, n = ncol(p$pheno), dates = nrow(p$pheno),
                              snp_n = nrow(m), snp_plotted = sum(keep),
                              sig = sum(m$pval < significant),
                              sug_only = sum(m$pval >= significant & m$pval < suggestive),
                              lambda = median(m$stat) / qchisq(.5, 3))
    cv <- estimates[[i]]$curves
    gsd <- estimates[[i]]$effects
    ann <- p$marker_map[match(cv$marker, p$marker_map$marker_id), ]
    geno <- paste0(ifelse(cv$genotype == 2, ann$allele_2, ann$allele_1),
                   ifelse(cv$genotype == 0, ann$allele_1, ann$allele_2))
    curves[[i]] <- data.frame(year, locus = loci[match(cv$marker, focal)], marker = cv$marker,
                              day = cv$index, date = calendar(cv$index), dose = cv$genotype,
                              genotype = geno, n_called = cv$n_genotype,
                              weight = cv$weight, fit_m = cv$fitted)
    effects[[i]] <- data.frame(year, locus = loci[match(gsd$marker, focal)], marker = gsd$marker,
                               day = gsd$index, date = calendar(gsd$index),
                               genetic_sd_m = gsd$genetic_sd)
  }
  all <- do.call(rbind, associations)
  overlap <- unique(all[all$p < suggestive, c("marker", "chr", "pos_bp")])
  names(overlap)[3] <- "pos"
  for (i in seq_along(years)) {
    a <- associations[[i]]
    at <- match(overlap$marker, a$marker)
    overlap[[paste0("pval_", years[i])]] <- a$p[at]
    overlap[[paste0("rank_", years[i])]] <- a$rank[at]
  }
  overlap$pass_years <- rowSums(overlap[paste0("pval_", years)] < suggestive, na.rm = TRUE)
  overlap$recurrent <- overlap$pass_years >= 2
  overlap$locus <- c(loci, tmk_labels[3])[match(overlap$marker, c(focal, tmk[3]))]
  overlap$curve_marker <- overlap$marker %in% focal
  write_src(overlap[order(-overlap$pass_years, overlap$rank_2016), ], "B_overlap.csv")
  write_src(do.call(rbind, traits), "A_observed_height_m.csv")
  write_gz(all, file.path(dat, "B_associations.tsv.gz"))
  write_src(do.call(rbind, leads), "B_TMK1.csv")
  write_src(do.call(rbind, curves), "C_genotype_means_m.csv")
  write_src(do.call(rbind, effects), "D_genetic_sd_m.csv")
  write_src(do.call(rbind, counts), "annual_counts.csv")
}

run_height <- function() {
  dir.create(scans, showWarnings = FALSE, recursive = TRUE)
  dir.create(dat, showWarnings = FALSE, recursive = TRUE)
  old <- options(mixFunMap.reml_workers = cores)
  on.exit(options(old))
  panels <- read_panels()
  saveRDS(height_thresholds(panels[[1]]), file.path(scans, "thresholds.rds"))
  extra <- extra_scans("height", inputs_dir)
  estimates <- Map(fit_height, panels, years)
  write_years(panels, estimates)
  tp <- run_tp(panels[[1]])
  fm <- run_fm(panels[[1]])
  write_2016(estimates[[1]]$scan, fm, tp, extra)
}

check_results <- function() {
  z <- read.delim(file.path(dat, "height_2016.tsv.gz"))
  info <- read_src("methods.csv")
  stopifnot(identical(info$method, c("mix", "fm", "tp", "rr", "pg", "mv")),
            nrow(z) == 18583L, !anyDuplicated(z$marker), sum(z$mapped) == 16503L,
            all(info$n_qq == nrow(z)), all(info$n_mapped == sum(z$mapped)),
            identical(which(is.na(info$lambda)), c(3L, 5L)))
  for (i in 1:6) {
    p <- z[[info$method[i]]]
    stopifnot(all(is.finite(p) & p > 0 & p <= 1), sum(p < significant) == info$sig[i],
              sum(p < suggestive) == info$sig[i] + info$suggestive_only[i],
              z$marker[which.min(p)] == info$peak[i], abs(min(p) / info$min_p[i] - 1) < 1e-10)
  }
  if (mode != "check") return(invisible(NULL))
  panels <- read_panels()
  all <- read.delim(file.path(dat, "B_associations.tsv.gz"))
  observed <- read_src("A_observed_height_m.csv")
  annual <- read_src("annual_counts.csv")
  ref <- read.delim(file.path(scans, "three_method_results.tsv.gz"))
  stopifnot(all(ref$valid), identical(panels[[1]]$map$marker, z$marker),
            all(info$sig == c(3, 2685, 0, 0, 0, 1)),
            all(info$suggestive_only == c(12, 594, 1, 3, 0, 4)),
            file.exists(file.path(dat, "wheat_original.tif")))
  for (i in 1:3) {
    r <- ref[ref$method == c("mixfunmap", "ordinary_funmap", "minp")[i], ]
    stopifnot(identical(z$marker, r$marker), max(abs(z[[info$method[i]]] - r$pval)) < 1e-12)
    a <- all[all$year == years[i], ]
    m <- read.delim(file.path(scans, paste0(years[i], "_scan.tsv.gz")))
    stopifnot(identical(a$marker, m$marker), identical(m$marker, panels[[i]]$map$marker),
              all(a$rank == rank(m$pval, ties.method = "min")),
              max(abs(a$p - m$pval)) < 1e-12, sum(a$plotted) == annual$snp_plotted[i],
              sum(a$p < significant) == annual$sig[i],
              sum(a$p < suggestive) == annual$sig[i] + annual$sug_only[i])
    h <- if (i == 1L) read.delim(file.path(dat, "phenotype_height_FPWW012_matrix.tsv.gz"),
                                  check.names = FALSE)[, -(1:2)] else
      observed[observed$year == years[i], -(1:4)]
    stopifnot(identical(names(h), colnames(panels[[i]]$pheno)),
              max(abs(as.matrix(h) - panels[[i]]$pheno)) < 1e-12)
  }
  for (key in c("fm", "tp")) {
    raw_file <- if (key == "fm") "ordinary_funmap_results.tsv.gz" else "minp_results.tsv.gz"
    scan <- read.delim(file.path(scans, raw_file))
    stopifnot(identical(scan$marker, z$marker), max(abs(scan$pval - z[[key]])) < 1e-12)
  }
  cuts <- readRDS(file.path(scans, "thresholds.rds"))
  stopifnot(cuts$thresholds$meff_r2_0.2$threshold == significant,
            cuts$thresholds$suggestive$threshold == suggestive)
  hits <- read_src("B_overlap.csv")
  stopifnot(nrow(hits) == 17L, setequal(hits$marker[hits$recurrent], tmk),
            nrow(read_src("B_TMK1.csv")) == 9L,
            nrow(read_src("C_genotype_means_m.csv")) == 690L,
            nrow(read_src("D_genetic_sd_m.csv")) == 276L,
            all(file.exists(file.path(results_dir, "figures", c("Figure4.pdf", "FigureS5.pdf", "FigureS6.pdf")))))
  message("Checks passed.")
}

plot_height_2016 <- function() {
  font <- "Arial"
  z <- read.delim(file.path(dat, "height_2016.tsv.gz"))
  info <- read_src("methods.csv")
  F4W <- 5500; F4H <- 6597; px <- 4.4
  tile <- c(left=2940,top=341,right=5330,bottom=1780)
  tw <- unname(tile[3]-tile[1]); th <- unname(tile[4]-tile[2])
  cols <- c("#0065AD","#D55E00","#008969","#8450AB","#60544A","#C93270")
  marks <- c(16L,17L,15L,23L,4L,25L)
  ordered <- setNames(lapply(info$method,function(m) {
   p <- sort(z[[m]])
   list(x=-log10((seq_along(p)-.5)/length(p)),y=-log10(p))
  }),info$method)
  qq <- function(scale) {
   txt <- function(x,y,label,size,col="black",align=.5) {
     grid.text(label,x,y,default.units="native",hjust=align,vjust=.5,
               gp=gpar(fontfamily=font,fontsize=size*scale,col=col))
   }
   seg <- function(x,y,x2,y2,col="#E5E7EB",wid=1.2,sty=1){
     grid.segments(x,y,x2,y2,default.units="native",
                   gp=gpar(col=col,lwd=wid*scale*96/72,lty=sty,lineend="butt"))
   }
   frame <- function(x,y,w,h,edge=NA,fill=NA,stroke=1.15) {
     grid.rect(x+w/2,y+h/2,default.units="native",width=unit(w*scale,"bigpts"),
               height=unit(h*scale,"bigpts"),gp=gpar(col=edge,fill=fill,lwd=stroke*scale*96/72))
   }
   glyph <- function(x,y,sz,opacity=1) {
     color <- adjustcolor(cols[1],alpha.f=opacity)
     grid.points(unit(x,"native"),unit(y,"native"),pch=marks[1],size=unit(sz*scale,"bigpts"),
                 gp=gpar(col=color,fill=color))
   }
   left <- 3102/px; right <- 5292/px; top <- 366/px; bottom <- 1739/px
   X <- function(v)(3199.5+436.45*v)/px
   Y <- function(v)bottom-(bottom-top)*(.045+v*.91/5.5)
   frame(tile[1]/px,tile[2]/px,tw/px,th/px,fill="white")
   yt <- 0:5
   seg(left,Y(yt),right,Y(yt))
   seg(X(0:4),top,X(0:4),bottom)
   seg(X(0),Y(0),right,Y((5292-3199.5)/436.45),"#333333",1.75,"43")
   q <- ordered$mix
   stopifnot(length(q$x)==info$n_qq[1],max(X(q$x))<right,min(Y(q$y))>top)
   glyph(X(q$x),Y(q$y),7.2,.78)
   frame(left+7,top+1,261,36,fill="white")
   glyph(left+22,top+20,14.5)
   txt(left+37,top+20,sprintf("%s (\u03bb = %.3f)",info$label[1],info$lambda[1]),
       21.4,align=0)
   frame(left,top,right-left,bottom-top,"#383838",stroke=1.25)
   seg(left-5.1,Y(yt),left,Y(yt),"#383838",1.19)
   txt(left-10,Y(yt),as.character(yt),23.7,align=1)
   seg(X(0:4),bottom,X(0:4),bottom+5,"#383838",1.19)
  }
  draw4 <- function(original=NULL,part=FALSE) {
   grid.newpage()
   w <- if(part)tw else F4W
   h <- if(part)th else F4H
   x <- if(part)tile[1] else 0
   y <- if(part)tile[2] else 0
   if(!is.null(original))grid.raster(original,x=.5,y=.5,width=unit(1,"npc"),height=unit(1,"npc"),interpolate=TRUE)
   pushViewport(viewport(xscale=(x+c(0,w))/px,yscale=(y+c(h,0))/px))
   qq(dev.size("in")[1]*72*px/w)
   popViewport()
  }
  template <- function() {
   base <- tiff::readTIFF(file.path(dat,"wheat_original.tif"),native=TRUE)
   stopifnot(all(dim(base)==c(F4H,F4W)))
   for(row in tile[2]:(tile[4]-1)) base[row*F4W+seq.int(tile[1]+1,tile[3])] <- -1L
   base
  }
  draw6a <- function(){
   txt(1.8,4.4,"A",14.5,adj=0)
   panel <- function(x,y,w,h,edge=axiscol,fill=NA,stroke=.17) {
     grid.rect(x+w/2,y+h/2,default.units="native",width=unit(w,"mm"),height=unit(h,"mm"),
               gp=gpar(col=edge,fill=fill,lwd=lw(stroke)))
   }
   symbol <- function(x,y,j,key=FALSE) {
     color <- adjustcolor(cols[j],alpha.f=if(key)1 else .68)
     size <- if(key)c(NA,6.8,5.5,7.3,5.6,7.8) else c(NA,1.60,2.12,3.12,2.48,3.38)
     grid.points(unit(x,"native"),unit(y,"native"),pch=marks[j],size=unit(size[j],"bigpts"),
                 gp=gpar(col=color,fill=if(j%in%c(4,6))NA else color,
                         lwd=lw(if(key).24 else if(j==2).08 else .16)))
   }
   label <- function(j){
     if(is.na(info$lambda[j]))return(info$label[j])
     sprintf("%s (\u03bb = %.3f)",info$label[j],info$lambda[j])
   }
   axes <- function(x,y,w,h,yt,ids,inset=FALSE){
     xt <- if(inset)c(0,2,4) else 0:4
     ticksize <- if(inset)7.0 else 9.0
     ticklen <- if(inset).65 else .92
     xmax <- 4.65
     Xq <- function(v)x+w*(.034+.932*v/xmax)
     Yq <- function(v)y+h*(.952-.904*v/max(yt))
     segment(x,Yq(yt),x+w,Yq(yt),"#E3E6EA",if(inset).115 else .16)
     segment(Xq(xt),y,Xq(xt),y+h,"#E3E6EA",if(inset).115 else .16)
     segment(x-ticklen,Yq(yt),x,Yq(yt),width=.15)
     txt(x-ticklen-.68,Yq(yt),as.character(yt),ticksize,adj=1)
     segment(Xq(xt),y+h,Xq(xt),y+h+ticklen,width=.15)
     txt(Xq(xt),y+h+if(inset)2.10 else 2.87,as.character(xt),ticksize)
     segment(Xq(0),Yq(0),Xq(xmax),Yq(xmax),axiscol,if(inset).15 else .23,"43")
     for(j in ids){
       q <- ordered[[info$method[j]]]
       stopifnot(length(q$x)==info$n_qq[j],max(q$x)<xmax,max(q$y)<max(yt))
       xx <- Xq(q$x); yy <- Yq(q$y)
       if(!inset){
         for(rect in list(fmBox,keyBox))
           stopifnot(all(xx>rect[1]+rect[3]+.9 | yy>rect[2]+rect[4]+.9))
       }
       symbol(xx,yy,j)
     }
     panel(x,y,w,h,stroke=if(inset).145 else .18)
   }
   x <- 14; y <- 4.8; w <- 163; h <- 58.4
   fmBox <- c(x+.15,y+.15,56.1,32.5)
   keyBox <- c(70,y+.15,52,22.6)
   axes(x,y,w,h,0:7,c(3,5,4,6))
   txt(4.7,y+h/2,expression(Observed~-log[10](italic(P))),10.8,rot=90)
   txt(x+w/2,y+h+7.35,expression(Expected~-log[10](italic(P))),10.8)
   for(rect in list(fmBox,keyBox))panel(rect[1],rect[2],rect[3],rect[4],NA,"white")
   axes(22.7,12.4,44,21.2,seq(0,20,5),2,TRUE)
   symbol(21.15,8.8,2,TRUE)
   txt(23.9,8.8,label(2),9.1,adj=0)
   for(j in 3:6) {
     ky <- 8.8+(j-3)*5.1
     symbol(75.3,ky,j,TRUE)
     txt(78.25,ky,label(j),9.1,adj=0)
   }
  }
  cw <- 183; ringHeight <- 186; qqHeight <- 74; ch <- qqHeight+ringHeight
  cc <- paste0("chr",rep(1:7,each=3),c("A","B","D"))
  subcols <- c(A="#1F78B4",B="#FF7F00",D="#6A3D9A")
  zz <- z[z$mapped,]
  chrlen <- as.double(tapply(zz$pos,zz$chr,max)[cc])
  ix <- match(zz$chr,cc)
  stopifnot(nrow(zz)==16503L,all(is.finite(ix)),all(zz$pos>0),all(is.finite(chrlen)))
  gap <- sum(chrlen)*.012
  gstart <- c(0,cumsum(head(chrlen,-1)+gap))
  glen <- sum(chrlen)+gap*20
  opening <- 24.5
  theta <- function(bp) opening+(360-2*opening)*bp/glen
  ang <- theta(gstart[ix]+zz$pos)
  starts <- theta(gstart); ends <- theta(gstart+chrlen)
  mid <- (starts+ends)/2
  ptcol <- unname(subcols[substring(zz$chr,5)])
  stopifnot(all(!is.na(ptcol)),all(ang>=opening & ang<=360-opening+1e-6))
  fmcol <- "#D62728"; sugcol <- "#73777B"; axiscol <- "#343941"
  thr <- -log10(c(.05/3270,1/18583))
  track <- 2:6
  rmax <- c(20,7,7,7,7)
  depth <- c(15.95,10.65,10.65,10.65,10.65)
  outer <- 80.85-c(0,cumsum(head(depth,-1)+c(2.98,1.87,1.87,1.87)))
  inner <- outer-depth
  cx <- cw/2; cy <- 84.8
  X <- function(r,t)cx+r*sin(t*pi/180)
  Y <- function(r,t)cy-r*cos(t*pi/180)
  lw <- function(mm)mm*96/25.4
  txt <- function(x,y,lab,sz,rot=0,adj=.5,col="black"){
   grid.text(lab,x,y,hjust=adj,vjust=.5,rot=rot,default.units="native",
             gp=gpar(fontfamily=font,fontsize=sz,col=col,lineheight=.96))
  }
  segment <- function(x,y,x1,y1,col=axiscol,width=.16,lty=1){
   grid.segments(x,y,x1,y1,default.units="native",gp=gpar(col=col,lwd=lw(width),lineend="butt",lty=lty))
  }
  arc <- function(r,t0=opening,t1=360-opening,col="black",width=.15,lty=1) {
   t <- seq(t0,t1,length.out=ceiling((t1-t0)*3)+1L)
   grid.lines(X(r,t),Y(r,t),default.units="native",gp=gpar(col=col,lwd=lw(width),lty=lty,lineend="butt",linejoin="round"))
  }
  dot <- function(x,y,r,fill,edge=NA,stroke=.12){
   grid.circle(x,y,r=unit(r,"mm"),default.units="native",gp=gpar(col=edge,fill=fill,lwd=lw(stroke)))
  }
  ring <- function(k){
   i <- track[k]
   p <- zz[[info$method[i]]]
   h <- -log10(p)
   radius <- function(val) outer[k]-val*depth[k]/rmax[k]
   stopifnot(max(h)<rmax[k],max(thr)<rmax[k],min(h)>=0,
             abs(min(p)/info$min_p[i]-1)<1e-10,min(radius(h))>=inner[k])
   arc(outer[k],col="#9CA3AF",width=.165)
   sz <- c(.178,.176,.169,.155,.133)[k]
   dot(X(radius(h),ang),Y(radius(h),ang),sz,ptcol)
   arc(radius(thr[2]),col=sugcol,width=.165,lty="14")
   arc(radius(thr[1]),col=fmcol,width=.18,lty="53")
   pass <- which(h>thr[2])
   if(k>1 && length(pass)){
     rr <- radius(h[pass])
     dot(X(rr,ang[pass]),Y(rr,ang[pass]),.415,fmcol,"white",.085)
   }
   a <- 21.6
   u <- if(k==1)seq(0,20,5) else c(0,2,4,6)
   ri <- radius(u)
   segment(X(outer[k],a),Y(outer[k],a),X(inner[k],a),Y(inner[k],a),width=.21)
   segment(X(ri,a),Y(ri,a),X(ri,a)-.66,Y(ri,a)-.23,width=.16)
   txt(X(ri,a)-1.04,Y(ri,a)-.31,as.character(u),6.6,adj=1,col=axiscol)
   lab <- c("Functional Mapping","Time-point GMMAT-minP","RR-GWAS","Parameter\nGMMAT-minP","GEMMA\nmvLMM")[k]
   txt(cx-1.75,cy-mean(c(outer[k],inner[k]))-ifelse(k==5,.85,0),lab,
       c(9.15,8.9,9.15,8.7,8.05)[k])
  }
  draw6b <- function(){
   pushViewport(viewport(x=.5,y=0,just=c("center","bottom"),
                         width=unit(cw,"mm"),height=unit(ringHeight,"mm"),
                         xscale=c(0,cw),yscale=c(ringHeight,0)))
   txt(1.8,4.4,"B",14.5,adj=0)
   for(k in 1:5)ring(k)
   for(j in seq_along(cc)){
     arc(83.0,starts[j],ends[j],width=1.92)
     rot <- -mid[j]+ifelse(mid[j]>90 & mid[j]<270,180,0)
     txt(X(86.9,mid[j]),Y(86.9,mid[j]),sub("chr","Chr",cc[j]),9.15,rot=rot)
   }
   txt(cx,cy,expression(-log[10](italic(P))),10.2)
   ly <- 179.9
   txt(28.15,ly,"Subgenome",9.35,adj=0)
   for(j in 1:3) {
      x <- 50.05+10.0*(j-1)
      dot(x,ly,1.02,subcols[j])
      txt(x+2.25,ly,names(subcols)[j],9.4,adj=0)
   }
   segment(93.45,ly,101.65,ly,fmcol,.30,"53")
   txt(103.05,ly,"Bonferroni",9.35,adj=0)
   segment(128.75,ly,136.95,ly,sugcol,.31,"14")
   txt(138.35,ly,"Suggestive",9.35,adj=0)
   popViewport()
  }
  draw6 <- function(){
   grid.newpage()
   pushViewport(viewport(width=unit(cw,"mm"),height=unit(ch,"mm"),xscale=c(0,cw),yscale=c(ch,0)))
   draw6a()
   draw6b()
   popViewport()
  }
  if (is_official) {
    base <- template()
    cairo_pdf(file.path(figure_dir, "Figure4.pdf"), width = 183/25.4, height = 183*F4H/F4W/25.4,
              family = font, bg = "white", fallback_resolution = 600)
    tryCatch(draw4(base), finally = dev.off())
  }
  cairo_pdf(file.path(figure_dir, "FigureS6.pdf"), width = cw/25.4, height = ch/25.4,
            family = font, bg = "white", fallback_resolution = 600)
  tryCatch(draw6(), finally = dev.off())
}

plot_height_years <- function() {
  ph <- read_src("A_observed_height_m.csv")
  s <- read.delim(file.path(dat,"B_associations.tsv.gz"),stringsAsFactors=FALSE)
  s <- s[s$plotted,]
  cg <- read_src("C_genotype_means_m.csv")
  gs <- read_src("D_genetic_sd_m.csv")
  lead <- read_src("B_TMK1.csv")
  chr <- paste0(rep(1:7,each=3),c("A","B","D"))
  s$cn <- match(sub("^chr","",s$chr),chr)
  maxbp <- as.double(tapply(s$pos_bp,s$cn,max))
  offset <- c(0,head(cumsum(maxbp),-1L))
  s$xx <- (offset[s$cn]+s$pos_bp)/sum(maxbp)
  s$yy <- -log10(s$p)
  s$col <- rep(c("#1F78B4","#FF7F00","#6A3D9A"),7)[s$cn]
  stopifnot(nrow(ph)==47, ncol(ph)==307,identical(as.integer(table(s$year)),c(16503L,16478L,16478L)),all(is.finite(s$xx)),
   nrow(lead)==9L,all(is.finite(s$yy)),all(s$yy>=0),nrow(cg)==690L,nrow(gs)==276L,all(is.finite(gs$genetic_sd_m)))
  W <- 183; H <- 238; L <- 15.2; R <- W-2; span <- R-L; font <- "Arial"
  gridcol <- "#E3E6EA"; border <- "#343434"; strip <- "#F3F4F6"
  blue <- "#0072B2"; amber <- "#E69F00"; green <- "#009E73"; purple <- "#7B2CBF"
  red <- "#D62728"; gray <- "#7F7F7F"; guides <- "#6B7280"
  yrcols <- c(blue,"#D55E00",green)
  types <- c("solid","16","63")
  keys <- read_src("B_overlap.csv")
  if (is_official) stopifnot(setequal(keys$marker[keys$recurrent], lead$marker), sum(keys$recurrent) == 3L)
  genes <- c("TMK1 (4B)","TMK1 (4D)","SPS1","bHLH089")
  stopifnot(setequal(genes,cg$locus),setequal(genes,gs$locus))
  lw <- function(mm)mm*96/25.4
  ln <- function(x,y,u,v,col=border,w=.16,lt=1){
   grid.segments(x,y,u,v,default.units="native",gp=gpar(col=col,lwd=lw(w),lty=lt,lineend="butt"))
  }
  tr <- function(x,y,col,w=.5,id=NULL){
   grid.polyline(x,y,id=id,default.units="native",gp=gpar(col=col,lwd=lw(w),lineend="round",linejoin="round"))
  }
  box2 <- function(x,y,w,h,col=border,fill=NA,line=.16){
   grid.rect(x+w/2,y+h/2,width=unit(w,"mm"),height=unit(h,"mm"),gp=gpar(col=col,fill=fill,lwd=lw(line)),default.units="native")
  }
  tx <- function(lab,x,y,size=8,adj=.5,col="black",face=1,rot=0){
   grid.text(lab,x,y,just=c(adj,.5),rot=rot,default.units="native",
     gp=gpar(fontfamily=font,fontface=face,fontsize=size,col=col))
  }
  dot <- function(x,y,r,fill,col=NA,width=.14){
   grid.circle(x,y,r=unit(r,"mm"),default.units="native",gp=gpar(fill=fill,col=col,lwd=lw(width)))
  }
  letter <- function(k,y) tx(k,1.05,y,15.4,0)
  band <- function(lab,x,y,w,h,sz=8.8){
   box2(x,y,w,h,"#C9CED4",strip,.13);tx(lab,x+w/2,y+h/2+.03,sz)
  }
  axes <- function(x,y,w,h,xr,yr,xt,yt,xlab=xt,ylab=yt,drawx=TRUE,drawy=TRUE,
                   xsize=8.0,ysize=8.5,gridx=xt,gridy=yt){
   X <- function(a)x+w*(a-xr[1])/diff(xr)
   Y <- function(a)y+h-h*(a-yr[1])/diff(yr)
   ln(X(gridx),y,X(gridx),y+h,gridcol,.145)
   ln(x,Y(gridy),x+w,Y(gridy),gridcol,.145)
   finish <- function(){
    box2(x,y,w,h,line=.18)
    if(drawy){ln(x-.83,Y(yt),x,Y(yt),border,.17);tx(ylab,x-1.27,Y(yt),ysize,1)}
    if(drawx){ln(X(xt),y+h,X(xt),y+h+.82,border,.17);tx(xlab,X(xt),y+h+2.9,xsize)}
   }
   list(x=X,y=Y,end=finish)
  }
  drawA <- function(){
   letter("A",3.95)
   w <- (span-3.2)/2
   y <- 7.25; h <- 39.4
   tx("Plant height (m)",3.65,y+h/2,11.35,rot=90)
   for(i in 1:2){
      year <- 2016+i
      z <- ph[ph$year==year,]
      xx <- as.matrix(z[,-(1:4)])
      stopifnot(max(abs(rowMeans(xx)-z$mean_m))<1e-10)
      x <- L+(w+3.2)*(i-1)
      band(as.character(year),x,1.55,w,5.7,9.6)
      a <- axes(x,y,w,h,c(-2,94),c(-.018,1.14),seq(0,90,15),seq(0,1,.2),
           ylab=c("0","0.2","0.4","0.6","0.8","1.0"),drawy=i==1,xsize=8.9,ysize=9.05)
      tr(rep(a$x(z$day),ncol(xx)),a$y(c(xx)),adjustcolor("#9CA3AF",.25),.145,
         rep(seq_len(ncol(xx)),each=nrow(xx)))
      tr(a$x(z$day),a$y(z$mean_m),blue,.56)
      a$end()
   }
   tx("Time (days)",(L+R)/2,54.9,11.35)
  }

  drawB <- function(){
   letter("B",58.25)
   h <- 25.4; top <- 60.4; gap <- 1.7
   ymid <- top+(3*h+2*gap)/2
   mid <- (offset+maxbp/2)/sum(maxbp)
   cut <- -log10(c(.05/3270,1/18583))
   tx(expression(-log[10](italic(P))),3.7,ymid,11.5,rot=90)
   for(i in 1:3){
     year <- 2015+i
     y <- top+(i-1)*(h+gap)
     a <- axes(L,y,span,h,c(-.004,1.004),c(-.28, max(8.8, max(s$yy) + .45)),mid,c(0,2,4,6,8),
        xlab=chr,drawx=i==3,xsize=7.25,ysize=7.85)
     z <- s[s$year==year,]
     dot(a$x(z$xx),a$y(z$yy),.25,z$col)
     ln(L,a$y(cut),R,a$y(cut),c(red,gray),.28,"53")
     tx(as.character(year),L+2.0,y+3.55,9.3,0)
     if(i==1){
       ypos <- y+3.55
       box2(R-45.6,y+1,45.25,5.1,NA,"white")
       ln(R-45.1,ypos,R-39.28,ypos,red,.28,"53")
       tx("Bonferroni",R-38.4,ypos,8.15,0)
       ln(R-23.2,ypos,R-17.38,ypos,gray,.28,"53")
       tx("Suggestive",R-16.5,ypos,8.15,0)
     }
     for(t in c("4B","4D")){
       q <- z[z$chr==paste0("chr",t) & z$marker%in%keys$marker[keys$recurrent],]
       q <- q[q$marker %in% tmk, , drop = FALSE]
       if (!nrow(q)) next
       q <- q[order(q$p),]
       x0 <- a$x(q$xx[1]); y0 <- a$y(q$yy[1])
       left <- t=="4B";side <- if(left)-1 else 1
       anchor <- x0+side*5.15
       lvl <- min(y+5.0,y0-.9)
       ln(anchor,lvl,x0,y0,guides,.18)
       tx(paste0("TMK1 (",t,")"),anchor+side*.62,lvl,8.2,if(left)1 else 0)
       dot(a$x(q$xx),a$y(q$yy),.53,ifelse(q$p<1/18583,red,"white"),red,.24)
     }
     a$end()
   }
   tx("Chromosome",(L+R)/2,top+3*h+2*gap+7.65,11.35)
  }

  drawCD <- function(){
   top <- 158.2; labelH <- 5.6; codeH <- 5.55
   y1 <- top+labelH+codeH; h1 <- 27.5; y2 <- y1+h1+2.8; h2 <- 26.5
   letter("C",top+1.3);letter("D",y2-1.22)
   tx("Plant height (m)",3.75,y1+h1/2-.55,9.6,rot=90)
   tx("Genetic effect",3.75,y2+h2/2+.65,9.6,rot=90)
   gap <- 2.35; w <- (span-gap*3)/4
   for(i in 1:3){
     lx <- (L+R)/2 + (i-2)*25 - 9.5
     ln(lx,top-3.8,lx+8.1,top-3.8,yrcols[i],.65)
     tx(as.character(2015+i),lx+9.6,top-3.8,9.05,0)
   }
   for(j in 1:4){
      gene <- genes[j]
      x <- L+(j-1)*(w+gap)
      band(gene,x,top,w,labelH,9.05)
      z <- cg[cg$locus==gene,]
      doses <- sort(unique(z$dose))
      for(k in seq_along(doses)){
         code <- doses[k]
         lab <- unique(z$genotype[z$dose==code])
         stopifnot(length(lab)==1L)
         xk <- x+w/2+(k-(length(doses)+1)/2)*12.65
         ky <- top+labelH+codeH/2
         ln(xk-5.45,ky,xk+.2,ky,"#222222",.34,types[code+1])
         tx(lab,xk+1.05,ky,7.45,0)
      }
      a <- axes(x,y1,w,h1,c(-4,108),c(-.026,1.096),c(0,50,100),seq(0,1,.2),
          ylab=c("0","0.2","0.4","0.6","0.8","1.0"),drawy=j==1,drawx=FALSE,ysize=8.1)
      for(i in 1:3){
         for(k in doses){
           u <- z[z$year==2015+i & z$dose==k,]
           stopifnot(nrow(u)==c(22,18,29)[i])
           grid.lines(a$x(u$day),a$y(u$fit_m),default.units="native",
              gp=gpar(col=yrcols[i],lwd=lw(if(k==1).32 else .405),lty=types[k+1],lineend=if(k==1)"round" else "butt",linejoin="round"))
         }
      }
      a$end()
      b <- axes(x,y2,w,h2,c(-4,108),c(-.00145, max(.03565, 1.04 * max(gs$genetic_sd_m))),c(0,50,100),c(0,.01,.02,.03),
             ylab=c("0","0.01","0.02","0.03"),drawy=j==1,xsize=8.45,ysize=8.1)
      ln(x,b$y(0),x+w,b$y(0),"#9CA3AF",.2,"42")
      for(i in 1:3){
         u <- gs[gs$locus==gene & gs$year==2015+i,]
         tr(b$x(u$day),b$y(u$genetic_sd_m),yrcols[i],.59)
      }
      b$end()
   }
   tx("Time (days)",(L+R)/2,y2+h2+7.6,11.35)
  }
  draw_fresh4 <- function() {
    obs <- read.delim(file.path(dat, "phenotype_height_FPWW012_matrix.tsv.gz"), check.names = FALSE)
    info <- read_src("methods.csv")
    scan <- read.delim(file.path(dat, "height_2016.tsv.gz"))
    cairo_pdf(file.path(figure_dir, "Figure4.pdf"), width = W / 25.4,
              height = 220 / 25.4, family = font, bg = "white")
    on.exit(dev.off())
    grid.newpage()
    pushViewport(viewport(width = unit(W, "mm"), height = unit(220, "mm"),
                          xscale = c(0, W), yscale = c(220, 0), gp = gpar(fontfamily = font)))
    letter("A", 5)
    mat <- as.matrix(obs[, -(1:2)])
    a <- axes(L, 7, 75, 45, c(-3, 105), c(.06, max(mat) * 1.03),
              seq(0, 100, 25), seq(.2, 1.3, .2))
    tr(rep(a$x(obs$day), ncol(mat)), a$y(c(mat)), adjustcolor("#9CA3AF", .25), .145,
       rep(seq_len(ncol(mat)), each = nrow(mat)))
    tr(a$x(obs$day), a$y(rowMeans(mat)), blue, .56)
    a$end()
    tx("Time (days)", L + 37.5, 61, 10.4)
    tx("Plant height (m)", 4.2, 29.5, 10.4, rot = 90)

    tx("B", 94, 5, 15.4, 0)
    y <- -log10(sort(scan$mix))
    x <- -log10((seq_along(y) - .5)/length(y))
    ymax <- max(5.6, ceiling(max(y) + .1))
    b <- axes(106, 7, R - 106, 45, c(-.2, 4.8), c(-.2, ymax), 0:4, 0:floor(ymax))
    ln(b$x(0), b$y(0), b$x(4.8), b$y(4.8), border, .23, "43")
    dot(b$x(x), b$y(y), .36, adjustcolor(blue, .78))
    tx(sprintf("mixFunMap (\u03bb = %.3f)", info$lambda[1]), 109, 10.5, 9, 0)
    b$end()
    tx(expression(Expected~-log[10](italic(P))), (R + 106) / 2, 61, 10.4)
    tx(expression(Observed~-log[10](italic(P))), 96, 29.5, 10.4, rot = 90)

    letter("C", 66)
    z <- s[s$year == 2016, ]
    mid <- (offset + maxbp / 2) / sum(maxbp)
    cmax <- max(7, ceiling(max(z$yy)) + 1.5)
    a <- axes(L, 69, span, 53, c(-.004, 1.004), c(-.28, cmax), mid, seq(0, cmax, 2),
              xlab = chr, xsize = 7.25)
    dot(a$x(z$xx), a$y(z$yy), .26, z$col)
    ln(L, a$y(-log10(c(significant, suggestive))), R, a$y(-log10(c(significant, suggestive))),
       c(red, gray), .28, "53")
    ln(c(R - 50, R - 25), 66, c(R - 44, R - 19), 66, c(red, gray), .3, "53")
    tx("Bonferroni", R - 43, 66, 8.5, 0)
    tx("Suggestive", R - 18, 66, 8.5, 0)
    hits <- z[match(focal, z$marker), ]
    for (i in 1:4) {
      xx <- a$x(hits$xx[i])
      yy <- a$y(hits$yy[i])
      side <- c(-1, 1, -1, 1)[i]
      ln(xx, yy, xx + 4 * side, yy - 6, guides, .2)
      tx(loci[i], xx + 4.5 * side, yy - 6, 8.1, if (side > 0) 0 else 1)
      dot(xx, yy, .56, red)
    }
    a$end()
    tx("Chromosome", (L + R) / 2, 130.5, 10.4)
    tx(expression(-log[10](italic(P))), 4.2, 95.5, 10.4, rot = 90)

    letter("D", 135)
    letter("E", 175)
    gap <- 2.35
    w <- (span - 3 * gap) / 4
    for (i in 1:4) {
      z <- cg[cg$year == 2016 & cg$marker == focal[i], ]
      x0 <- L + (w + gap) * (i - 1)
      band(loci[i], x0, 135, w, 5.5, 9.2)
      a <- axes(x0, 140.5, w, 31, c(-3, 128), c(.13, 1.17), c(0, 50, 100),
                seq(.2, 1, .2), drawx = FALSE, drawy = i == 1)
      ends <- z[z$day == max(z$day), ]
      ends <- ends[order(ends$fit_m), ]
      lab <- ends$fit_m
      for (j in seq_along(lab)[-1]) lab[j] <- max(lab[j], lab[j - 1] + .108)
      lab <- lab - max(0, max(lab) - 1.1)
      for (j in seq_along(lab)) {
        u <- z[z$dose == ends$dose[j], ]
        col <- c(blue, amber, green)[ends$dose[j] + 1]
        tr(a$x(u$day), a$y(u$fit_m), col, .54)
        tx(ends$genotype[j], a$x(105), a$y(lab[j]), 7.4, 0, col = col)
      }
      a$end()
      u <- gs[gs$year == 2016 & gs$marker == focal[i], ]
      upper <- max(.032, max(gs$genetic_sd_m) * 1.03)
      b <- axes(x0, 173.5, w, 31, c(-3, 128), c(-.001, upper), c(0, 50, 100),
                seq(0, upper, .01), drawy = i == 1)
      tr(b$x(u$day), b$y(u$genetic_sd_m), purple, .54)
      b$end()
    }
    tx("Plant height (m)", 4.2, 156, 9.5, rot = 90)
    tx("Genetic effect", 4.2, 189, 9.5, rot = 90)
    tx("Time (days)", (L + R) / 2, 214, 10.4)
    popViewport()
  }
  if (!is_official) draw_fresh4()
  cairo_pdf(file.path(figure_dir, "FigureS5.pdf"), width = W/25.4, height = H/25.4,
            family = font, bg = "white", fallback_resolution = 600)
  on.exit(dev.off())
  grid.newpage()
  pushViewport(viewport(width = unit(W,"mm"), height = unit(H,"mm"),
                        xscale = c(0,W), yscale = c(H,0), gp = gpar(fontfamily = font)))
  drawA()
  drawB()
  drawCD()
  popViewport()
}

if (mode != "check") {
  if (!capabilities("cairo")) stop("Cairo PDF support is required.")
  if (is_official && !requireNamespace("tiff", quietly = TRUE)) stop("Install tiff to redraw Figure 4.")
  suppressPackageStartupMessages(library(grid))
}
if (mode == "full") run_height()
check_results()
if (mode != "check") {
  plot_height_2016()
  plot_height_years()
  message("Figures 4, S5 and S6 written to ", figure_dir)
}
