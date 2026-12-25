trait <- "rice"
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

M <- 33697L
alpha <- .05 / 6904
sug <- 1 / M
task <- c("control", "lowwater", "joint")
scan_names <- c("Control", "LowWater", "GxE")
method <- c("fm", "tp", "rr", "pg", "mv")
method_names <- c("Functional Mapping", "Time-point GMMAT-minP", "RR-GWAS",
                  "Parameter GMMAT-minP", "GEMMA mvLMM")
scan_paths <- c("control/mixed_logistic_scan.tsv.gz",
                "lowwater/mixed_logistic_scan.tsv.gz", "gxe/parameter_gxe_scan.tsv.gz")
pheno_paths <- paste0("phenotype_", scan_names[1:2], "_mean_matrix.tsv.gz")
fm_paths <- paste0(task[1:2], "_fm/ordinary_logistic_scan.tsv.gz")
tp_paths <- c(paste0(task[1:2], "_minp/minp_gmmat_scan.tsv.gz"),
              "gxe/difference_minp_scan.tsv.gz")
annotation_path <- file.path(results_dir, "three_scans_Meff_locus_annotation_msu7.csv")
src <- file.path(results_dir, "FigureS7")
read_table <- function(name)
  read.delim(file.path(results_dir, name), check.names = FALSE, quote = "", comment.char = "")
save_table <- function(x, name) {
  path <- file.path(results_dir, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  f <- gzfile(path, "wt")
  on.exit(close(f))
  write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE)
}

lambda_gc <- function(p, df = 3L)
  median(qchisq(p, df, lower.tail = FALSE), na.rm = TRUE) / qchisq(.5, df)

load_inputs <- function() {
  x <- readRDS(file.path(inputs_dir, "analysis_inputs_RiceCGM_RDP1_joint.rds"))
  ids <- colnames(x$geno)
  stopifnot(identical(dim(x$geno), c(M, 349L)), !anyDuplicated(ids),
            identical(rownames(x$geno), x$marker_map$marker_id),
            !anyDuplicated(rownames(x$geno)), all(is.finite(x$geno)),
            min(x$geno) >= 0, max(x$geno) <= 2, identical(x$index, 0:20),
            identical(dim(x$pheno_control), c(21L, 349L)),
            identical(dimnames(x$pheno_control), dimnames(x$pheno_low_water)),
            identical(colnames(x$pheno_control), ids), ncol(x$Q) == 5L,
            identical(rownames(x$Q), ids), identical(rownames(x$K), ids),
            identical(colnames(x$K), ids), all(is.finite(x$pheno_control)),
            all(is.finite(x$pheno_low_water)), all(is.finite(x$K)), all(is.finite(x$Q)))
  x$labels <- read.csv(file.path(inputs_dir, "msu7_marker_labels.csv"))
  stopifnot(!anyDuplicated(x$labels$lead), all(x$labels$lead %in% rownames(x$geno)))
  x
}

rice_loci <- function(scans, labels) {
  loci <- lapply(seq_along(scans), function(i) {
    z <- scans[[i]]
    h <- z[which(is.finite(z$pval) & z$pval < sug), ]
    if (!nrow(h)) return(NULL)
    h <- h[order(as.integer(h$chr), h$pos), ]
    cl <- cumsum(c(TRUE, diff(as.integer(h$chr)) != 0 | diff(h$pos) > 5e5))
    do.call(rbind, lapply(split(seq_len(nrow(h)), cl), function(idx) {
      k <- idx[which.min(h$pval[idx])]
      data.frame(scan = scan_names[i], locus = sprintf("%s-L%02d", substr(scan_names[i], 1, 2), cl[k]),
                 chr = as.integer(h$chr[k]), start = min(h$pos[idx]), end = max(h$pos[idx]),
                 n_snp = length(idx), tier = if (h$pval[k] < alpha) "significant(Meff)" else "suggestive(1/M)",
                 lead = h$marker[k], p = h$pval[k],
                 closest_gene = labels$closest_gene[match(h$marker[k], labels$lead)])
    }))
  })
  z <- do.call(rbind, loci)
  if (is.null(z)) return(data.frame(scan = character(), locus = character(), chr = integer(),
    start = integer(), end = integer(), n_snp = integer(), tier = character(),
    lead = character(), p = numeric(), closest_gene = character()))
  z
}

fm_batch <- function(batch, y, index, null) {
  as.data.frame(mixFunMap::scan_ordinary_funmap(
    pheno = y, geno = batch$geno, index = index, marker_map = batch$map,
    null_fit = null, genetic_model = "additive", maxit = 300L, reltol = 1e-8))
}

rice_fm <- function(y, geno, index, map, workers) {
  null <- mixFunMap::fit_ordinary_funmap(y, index, maxit = 300L, reltol = 1e-8)
  if (workers == 1L) return(fm_batch(list(geno = geno, map = map), y, index, null))
  rows <- seq_len(nrow(geno))
  batches <- lapply(split(rows, ceiling(rows / 80L)), function(i)
    list(geno = geno[i, , drop = FALSE], map = map[i, , drop = FALSE]))
  pool <- parallel::makePSOCKcluster(min(workers, length(batches)))
  on.exit(parallel::stopCluster(pool))
  parallel::clusterCall(pool, .libPaths, .libPaths())
  tab <- parallel::parLapplyLB(pool, batches, fm_batch, y = y, index = index, null = null)
  do.call(rbind, unname(tab))
}

rice_mix <- function(x, y, i, map) {
  index <- as.numeric(x$index)
  if (i < 3L) {
    fit <- mixFunMap::fit_mixfunmap(
      pheno = y[[i]], index = index, Q = x$Q, K = x$K, geno = x$geno,
      mean = mixFunMap::mean_logistic(), engine = "henderson",
      max_outer = 100L, max_reml_optim = 100L, tol_theta = 1e-4,
      tol_curve = 1e-4, verbose = FALSE)
    stopifnot(isTRUE(fit$converged), isTRUE(fit$usable))
    z <- mixFunMap::scan_mixfunmap(fit, geno = x$geno, test = "wald", cores = cores,
                                 max_outer_snp = 6L, tol_theta = .1)
  } else {
    fit <- mixFunMap::fit_mixfunmap_joint(
      pheno_env1 = y[[1]], pheno_env2 = y[[2]], index = index,
      Q = x$Q, K = x$K, mean = mixFunMap::mean_logistic(),
      cov_model = "correlated", kinship_cov = "diagonal", phi_mode = "fixed_one",
      engine = "henderson", include_intercept = TRUE,
      max_outer = 200L, max_reml_optim = 150L, tol_theta = 1e-4, tol_curve = 1e-4,
      tol_ml = 1e-7, damp_alpha = .2, verbose = FALSE)
    stopifnot(isTRUE(fit$converged), isTRUE(fit$usable))
    z <- mixFunMap::scan_mixfunmap(
      fit, geno = x$geno / 2, test = "parameter_gxe", genetic_model = "additive",
      genotype_levels = c(0, 1), gxe_statistics = "wald", primary_gxe = "wald",
      cores = cores, max_outer_snp = 60L, tol_parameter = 1e-4, tol_ml = 1e-7,
      tol_curve = 1e-4, retry_failed_alt = TRUE, return_curves = FALSE, verbose = FALSE)
  }
  stopifnot(identical(rownames(z$beta), map$marker))
  b <- as.data.frame(z$beta, check.names = FALSE)
  if (i == 3L) b$pval <- b$wald_pval
  cbind(map, b)
}

fm_log <- function(fm) -pchisq(fm$stat, fm$df, lower.tail = FALSE, log.p = TRUE) / log(10)

build_s7 <- function(map, entries) {
  z <- map
  summaries <- components <- list()
  for (i in seq_along(task)) {
    panel <- task[i]
    sc <- entries[[i]]
    stopifnot(identical(sc$tp$marker, map$marker), identical(sc$extra$marker, map$marker))
    if (i < 3L) stopifnot(identical(sc$fm$marker, map$marker))
    for (j in seq_along(method)) {
      id <- method[j]
      if (i == 3L && id == "fm") next
      v <- switch(id, fm = fm_log(sc$fm), tp = -log10(sc$tp$pval),
                  -log10(sc$extra[[id]]))
      if (length(v) != nrow(map) || any(!is.finite(v)) || any(v < 0))
        stop("Incomplete comparator scan for ", panel, " (", id, ").")
      z[[paste0(panel, "_", id)]] <- v
      df <- switch(id, fm = 3L, rr = 3L, mv = 21L, NA_integer_)
      count <- NA_integer_
      lambda <- lo <- hi <- NA_real_
      if (id %in% c("tp", "pg")) {
        mat <- if (id == "tp") attr(sc$tp, "p_by_index") else attr(sc$extra, "pg_components")
        keys <- if (id == "tp") paste0("time_", 0:20) else
          paste0(if (i == 3L) "delta_" else "", c("A", "k", "t0"))
        count <- length(keys)
        stopifnot(identical(dim(mat), c(nrow(map), count)), all(is.finite(mat)),
                  all(mat > 0 & mat <= 1))
        recovered <- pmin(1, count * do.call(pmin, as.list(as.data.frame(mat))))
        stopifnot(max(abs(recovered - 10^(-v))) < 1e-10)
        values <- apply(mat, 2, lambda_gc, df = 1L)
        lo <- min(values)
        hi <- max(values)
        components[[length(components) + 1L]] <- data.frame(
          panel, id, component = keys, df = 1L, n = nrow(map), lambda = unname(values))
      } else {
        lambda <- median(qchisq(-v * log(10), df, lower.tail = FALSE, log.p = TRUE)) / qchisq(.5, df)
      }
      summaries[[length(summaries) + 1L]] <- data.frame(
        panel, method = method_names[j], id, source = c("fm_log10p","minp_p","rr_p","param_p","gemma_em_p")[j],
        n = length(v), df, lambda, component_n = count, lambda_min = lo, lambda_max = hi,
        significant = sum(v > -log10(alpha)), suggestive_only = sum(v > -log10(sug) & v <= -log10(alpha)),
        lead = z$marker[which.max(v)], max_neglog10_p = max(v), cutoff = alpha, suggestive = sug)
    }
  }
  save_table(z, "FigureS7/rice_neglog10_p.tsv.gz")
  write.csv(do.call(rbind, summaries), file.path(src, "method_summary.csv"), row.names = FALSE, na = "")
  write.csv(do.call(rbind, components), file.path(src, "component_lambda.csv"), row.names = FALSE)
}

run_analysis <- function() {
  prev <- options(mixFunMap.reml_workers = cores)
  on.exit(options(prev))
  x <- load_inputs()
  dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
  m <- x$marker_map
  map <- data.frame(marker = m$marker_id, chr = as.integer(m$chromosome), pos = m$position_bp)
  y <- list(x$pheno_control, x$pheno_low_water)
  for (i in 1:2) save_table(data.frame(experiment = "mean_of_E1_E2_E3", day = x$index,
                                     y[[i]], check.names = FALSE), pheno_paths[i])
  y <- lapply(y, function(p) p / 1e5)
  y[[3]] <- y[[2]] - y[[1]]
  index <- as.numeric(x$index)
  scans <- list()
  for (i in seq_along(task)) {

    b <- rice_mix(x, y, i, map)
    save_table(b, scan_paths[i])
    scans[[i]] <- b
    if (i < 3L) {
      summary <- data.frame(method = "mixed_logistic_qk", markers_scanned = nrow(b),
        valid_p_values = sum(is.finite(b$pval)), lambda_gc = lambda_gc(b$pval))
      name <- file.path(task[i], "method_summary.tsv")
    } else {
      summary <- data.frame(component = "parameter_gxe", markers = nrow(b),
        valid = sum(is.finite(b$pval)), lambda_calibration = lambda_gc(b$pval))
      name <- "gxe/analysis_gate_summary.tsv"
    }
    write.table(summary, file.path(results_dir, name), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  write.csv(rice_loci(scans, x$labels), annotation_path, row.names = FALSE)
  entries <- list()
  for (i in seq_along(task)) {

    extra <- extra_scans(task[i], inputs_dir)
    tp <- mixFunMap::scan_minp_gmmat(
      pheno = y[[i]], geno = x$geno, index = index, Q = x$Q, K = x$K, marker_map = map,
      correction = "bonferroni", maxiter = 200L, tol = 1e-5, primary_optimizer = "AI",
      fallback_optimizer = "Brent", verbose = FALSE, ncores = min(cores, length(index)))
    save_table(tp, tp_paths[i])
    fm <- NULL
    if (i < 3L) {
      fm <- rice_fm(y[[i]], x$geno, index, map, cores)
      save_table(fm, fm_paths[i])
    }
    entries[[i]] <- list(fm = fm, tp = tp, extra = extra)
  }
  build_s7(map, entries)
}

if (mode == "full") run_analysis()

scans <- lapply(scan_paths, read_table)
scans[[3]]$pval <- scans[[3]]$wald_pval
map <- scans[[1]][c("marker", "chr", "pos")]
stopifnot(nrow(map) == M, !anyDuplicated(map$marker), all(map$chr %in% 1:12), all(map$pos > 0))
for (z in scans) {
  stopifnot(identical(map, z[names(map)]), sum(is.finite(z$pval)) > 0L,
            all(is.na(z$pval) | (z$pval > 0 & z$pval <= 1)))
}
lambdas <- vapply(scans, function(z) lambda_gc(z$pval), numeric(1))
gate <- read_table("gxe/analysis_gate_summary.tsv")
reported <- c(read_table("control/method_summary.tsv")$lambda_gc,
              read_table("lowwater/method_summary.tsv")$lambda_gc,
              gate$lambda_calibration[gate$component == "parameter_gxe"])
stopifnot(length(reported) == 3L, max(abs(lambdas - reported)) < 1e-8)
pheno <- lapply(pheno_paths, function(p) {
  y <- read_table(p)
  stopifnot(identical(y$day, 0:20), ncol(y) == 351L)
  as.matrix(y[, -(1:2)]) / 1e5
})
annotation <- read.csv(annotation_path, fileEncoding = "UTF-8-BOM")
stopifnot(identical(colnames(pheno[[1]]), colnames(pheno[[2]])),
          all(is.finite(unlist(pheno))), all(annotation$lead %in% map$marker))
if (is_official) {
  stopifnot(sum(is.finite(scans[[3]]$pval)) == M - 1L,
            all(round(lambdas, 2) == c(1.07, .91, .81)), nrow(annotation) == 63L)
}

d <- read.delim(file.path(src,"rice_neglog10_p.tsv.gz"),stringsAsFactors=FALSE)
summary_table <- read.csv(file.path(src,"method_summary.csv"),stringsAsFactors=FALSE)
ttl <- c("Control","Low water","G \u00d7 E")
short <- c("FM","TP","RR","PG","MV")
long <- c("Functional Mapping (FM)","Time-point GMMAT-minP (TP)","RR-GWAS (RR)",
          "Parameter GMMAT-minP (PG)","GEMMA mvLMM (MV)")
methodcol <- c("#D55E00","#008969","#8450AB","#60544A","#C93270")
shape <- c(17,15,23,4,25)
parts <- read.csv(file.path(src,"component_lambda.csv"),stringsAsFactors=FALSE)
chrcol <- c("#4E9BD0","#F2C12E","#5D51A5","#6B7F39","#D9488B","#E2670E",
            "#B47BB3","#66C2A5","#9E2B25","#3D8B87","#E7298A","#8C6D4F")
stopifnot(nrow(d)==M, !anyDuplicated(d$marker),all(d$chr%in%1:12),all(d$pos>0),
          nrow(summary_table)==14L, nrow(parts)==72L, ncol(d)==17L, all(abs(summary_table$cutoff/alpha-1)<1e-10),
          all(abs(summary_table$suggestive/sug-1)<1e-10))
probs <- function(i,j)d[[paste0(task[i],"_",method[j])]]
scan <- function(i,j)summary_table[summary_table$panel==task[i]&summary_table$id==method[j],]
for(i in 1:3)for(j in seq_along(method)){
 if(i==3 && j==1)next
 z <- probs(i,j)
 ok <- is.finite(z)
 row <- scan(i,j)
 if(j%in%c(2,4)){
   comp <- parts[parts$panel==task[i]&parts$id==method[j],]
   stopifnot(is.na(row$lambda),nrow(comp)==row$component_n,all(comp$df==1),
      all(comp$n==M),abs(min(comp$lambda)-row$lambda_min)<1e-10,abs(max(comp$lambda)-row$lambda_max)<1e-10)
 }else{
   lam <- median(qchisq(-z*log(10),row$df,lower.tail=FALSE,log.p=TRUE))/qchisq(.5,row$df)
   stopifnot(abs(lam-row$lambda)<1e-8)
 }
 stopifnot(nrow(row)==1L, all(z[ok]>=0),sum(ok)==row$n, sum(ok)==M,
           d$marker[which.max(z)]==row$lead,abs(max(z[ok])-row$max_neglog10_p)<1e-9,
           sum(z[ok] > -log10(alpha))==row$significant,
           sum(z[ok] > -log10(sug))==row$significant+row$suggestive_only)
}

if (mode == "check") {
  x <- load_inputs()
  stopifnot(identical(map, d[names(map)]), identical(map$marker, rownames(x$geno)),
            all(map$pos == x$marker_map$position_bp), all(map$chr == x$marker_map$chromosome),
            identical(colnames(pheno[[1]]), colnames(x$geno)),
            max(abs(pheno[[1]] - x$pheno_control / 1e5)) < 1e-12,
            max(abs(pheno[[2]] - x$pheno_low_water / 1e5)) < 1e-12,
            all(file.exists(file.path(results_dir, "figures", c("Figure5.tif", "FigureS7.pdf")))))
  rebuilt <- rice_loci(scans, x$labels)
  stopifnot(isTRUE(all.equal(rebuilt, annotation[names(rebuilt)], check.attributes = FALSE)))
  for (i in 1:3) {
    tp <- read_table(tp_paths[i])
    stopifnot(identical(tp$marker, map$marker), max(abs(-log10(tp$pval) - probs(i, 2))) < 1e-10)
    if (i < 3L) {
      fm <- read_table(fm_paths[i])
      stopifnot(identical(fm$marker, map$marker), max(abs(fm_log(fm) - probs(i, 1))) < 1e-9)
    }
  }
  message("Checks passed.")
}

suppressPackageStartupMessages(library(grid))
font <- "Arial"
CW <- 183; CH <- 139.5
ink <- "#303338"; gray <- "#70757A"; red <- "#D62728"; gridcol <- "#E3E6EA"
lw <- function(mm)mm*96/25.4
tx <- function(x,y,label,size=8,adj=.5,col="black",rot=0){
 grid.text(label,x,y,hjust=adj,vjust=.5,rot=rot,default.units="native",
           gp=gpar(fontfamily=font,fontsize=size,col=col,lineheight=1.04))
}

segment <- function(x,y,u,v,col=ink,width=.15,lty=1){
 grid.segments(x,y,u,v,default.units="native",gp=gpar(col=col,lwd=lw(width),lty=lty,lineend="butt"))
}

box <- function(x,y,w,h,edge=ink,fill=NA,width=.16){
 grid.rect(x+w/2,y+h/2,width=unit(w,"mm"),height=unit(h,"mm"),default.units="native",
  gp=gpar(col=edge,fill=fill,lwd=lw(width)))
}

point <- function(x,y,r,color,edge=NA,stroke=.1){
 grid.circle(x,y,r=unit(r,"mm"),default.units="native",gp=gpar(col=edge,fill=color,lwd=lw(stroke)))
}

task_col <- c("#0072B2", "#D55E00", "#009E73")
draw5 <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, 183), yscale = c(217.3, 0)))
  tx(c(7, 94, 7, 94, 7), c(8, 8, 73, 73, 146), LETTERS[1:5], 15)
  axes <- function(x, y, w, h, xat, yat, xlabel, ylabel, xtitle, ytitle, xsize = 9) {
    segment(xat, y, xat, y + h, gridcol)
    segment(x, yat, x + w, yat, gridcol)
    box(x, y, w, h)
    segment(xat, y + h, xat, y + h + .8)
    segment(x - .8, yat, x, yat)
    tx(xat, y + h + 3, xlabel, xsize)
    tx(x - 1.4, yat, ylabel, 9, 1)
    tx(x + w / 2, y + h + 7.8, xtitle, 11.5)
    tx(x - if (x == 103) 8.6 else 10, y + h / 2, ytitle, 11.5, rot = 90)
  }

  X <- function(day) 20 + day * 3.35
  Y <- function(v) 55 - v * 4.55
  yt <- c(0, 2.5, 5, 7.5)
  axes(17, 11, 73, 47, X(0:4 * 5), Y(yt), 0:4 * 5, sprintf("%.1f", yt),
       "Time (days)", "Shoot area (\u00d710\u2075)")
  for (i in 1:2) {
    z <- pheno[[i]]
    grid.polyline(rep(X(0:20), ncol(z)), Y(as.vector(z)), id.lengths = rep(21L, ncol(z)),
      default.units = "native", gp = gpar(col = adjustcolor(c("#6BAED6", "#F08A3C")[i], .35),
                                         lwd = lw(.11)))
  }
  for (i in 1:2) {
    grid.lines(X(0:20), Y(rowMeans(pheno[[i]])), default.units = "native",
               gp = gpar(col = task_col[i], lwd = lw(.69)))
    segment(21, 11 + i*5, 25, 11 + i*5, task_col[i], .72)
    tx(27, 11 + i*5, ttl[i], 8, 0)
  }

  top <- max(12, ceiling(max(vapply(scans, function(z) -log10(min(z$pval, na.rm = TRUE)), 0))))
  X <- function(v) 106 + 14.1 * v
  Y <- function(v) 56 - 45 * v / top
  yt <- if (top == 12) 0:3 * 3 else pretty(c(0, top), n = 4)
  yt <- yt[yt < top]
  axes(103, 11, 75, 47, X(0:5), Y(yt), 0:5, yt,
       expression(Expected~~-log[10](italic(P))), expression(Observed~~-log[10](italic(P))))
  segment(X(-.15), Y(-.15), X(5.1), Y(5.1), ink, .24, "43")
  for (i in 1:3) {
    p <- sort(scans[[i]]$pval, na.last = NA)
    point(X(-log10((seq_along(p) - .5)/length(p))), Y(-log10(p)), .29, adjustcolor(task_col[i], .53))
    point(108, 11 + i*5, .65, task_col[i])
    tx(111, 11 + i*5, sprintf("%s (\u03bb = %.2f)", c(ttl[1:2], "G \u00d7 E (Plasticity)")[i], lambdas[i]), 8, 0)
  }

  venn <- function(tier) {
    a <- annotation[annotation$tier == tier, ]
    a <- a[order(a$chr, a$start), ]
    mask <- integer(nrow(a))
    group <- 0L
    for (k in seq_len(nrow(a))) {
      if (k == 1L || a$chr[k] != a$chr[k-1L] || a$start[k] > right) {
        group <- group + 1L
        right <- a$end[k]
      }
      right <- max(right, a$end[k])
      mask[group] <- bitwOr(mask[group], 2^(match(a$scan[k], scan_names) - 1L))
    }
    c(tabulate(mask, 7)[c(1, 2, 4, 3, 5, 6, 7)], tabulate(match(a$scan, scan_names), 3))
  }
  sig <- venn("significant(Meff)")
  suggest <- venn("suggestive(1/M)")
  counts <- paste(sig, "|", suggest)
  tx(53, 73, "Bonferroni  |  Suggestive", 10.5)
  for (i in 1:3) {
    point(c(42, 62, 52)[i], c(98, 98, 115)[i], 16.7, adjustcolor(task_col[i], .35), task_col[i], .46)
    tx(c(28, 76, 52)[i], c(78.5, 78.5, 137)[i],
       paste0(c(ttl[1:2], "G \u00d7 E (Plasticity)")[i], " (", counts[7+i], ")"),
       9.4, col = task_col[i])
  }
  tx(c(39, 65, 52, 52, 44, 60, 52), c(96, 96, 121, 94, 111, 111, 104),
     counts[1:7], 9.5, col = ifelse((sig + suggest)[1:7] > 0, ink, "#777777"))

  cx <- 139
  cy <- 106
  rx <- function(r, a) cx + r * sin(a*pi/180)
  ry <- function(r, a) cy - r * cos(a*pi/180)
  arc <- function(r, a = opening, b = 360 - opening, col = ink, width = .15, style = 1) {
    t <- seq(a, b, length.out = max(18, ceiling(3 * (b - a))))
    grid.lines(rx(r, t), ry(r, t), default.units = "native",
               gp = gpar(col = col, lwd = lw(width), lty = style, lineend = "butt"))
  }
  for (j in 1:12) {
    arc(33.8, theta(starts[j]), theta(ends[j]), "black", 1.45)
    tx(rx(36.5, mid[j]), ry(36.5, mid[j]), paste0("Chr", j), 6.5,
       rot = -mid[j] + ifelse(mid[j] > 90 && mid[j] < 270, 180, 0))
  }
  for (i in 1:2) {
    z <- -log10(scans[[i]]$pval)
    top <- max(6, ceiling(max(z, na.rm = TRUE)))
    r <- function(v) c(32, 16.8)[i] - c(13.5, 10.4)[i] * v/top
    arc(r(0), col = "#939BA7")
    point(rx(r(z), ang), ry(r(z), ang), .15, color)
    arc(r(-log10(sug)), col = gray, width = .15, style = "14")
    arc(r(-log10(alpha)), col = red, width = .17, style = "53")
    k <- match(annotation$lead[annotation$scan == scan_names[i]], map$marker)
    if (length(k)) point(rx(r(z[k]), ang[k]), ry(r(z[k]), ang[k]), .37, red)
    tx(cx, if (i == 1) cy - 26 else cy, ttl[i], 7.4)
  }

  sc <- scans[[3]]
  left <- c(0, cumsum(head(span, -1)))
  X <- function(bp) 15 + 158 * bp / sum(span)
  top <- max(8, ceiling(-log10(min(sc$pval, na.rm = TRUE))) + 2)
  Y <- function(v) 202 - 56 * v / top
  yt <- if (top == 12) 0:3 * 3 else pretty(c(0, top), n = 4)
  yt <- yt[yt < top]
  axes(14, 145.5, 160, 59, X(left + span/2), Y(yt), paste0("Chr", 1:12), yt,
       "Chromosome", expression(-log[10](italic(P))), xsize = 6.5)
  ok <- is.finite(sc$pval)
  xx <- X(left[sc$chr] + sc$pos)
  yy <- Y(-log10(sc$pval))
  point(xx[ok], yy[ok], .31, c("#1F78B4", "#FF7F00")[2L - sc$chr[ok] %% 2L])
  for (i in 1:2) {
    line <- Y(-log10(c(alpha, sug)[i]))
    segment(14, line, 174, line, c(red, gray)[i], .27, "43")
    xpos <- 126 + (i-1)*21
    segment(xpos, 149, xpos+5, 149, c(red, gray)[i], .27, "43")
    tx(xpos + 6, 149, c("Bonferroni", "Suggestive")[i], 7.5, 0)
  }
  a <- annotation[annotation$scan == "GxE", ]
  gene <- sub("\\(.*$", "", a$closest_gene)
  short_label <- c(LOC_Os01g08700 = "GIGANTEA", LOC_Os01g50700 = "Dehydrin",
                   LOC_Os05g40810 = "BRCA1 C-term", LOC_Os05g48700 = "GA2ox")
  label <- ifelse(is.na(gene), a$lead, ifelse(gene %in% names(short_label), short_label[gene], gene))
  k <- match(a$lead, sc$marker)
  used_x <- used_y <- numeric()
  for (j in seq_along(k)) {
    x <- xx[k[j]]
    y <- yy[k[j]]
    u <- max(27, min(161, x))
    candidates <- y + c(-4, -8, 4, 8, -12, 12, 16)
    avail <- candidates[candidates > 151 & candidates < 196 &
      vapply(candidates, function(v) !any(abs(u-used_x) < 25 & abs(v-used_y) < 3.5), TRUE)]
    v <- if (length(avail)) avail[1] else y - 4
    if (is_official) {
      u <- x + c(12.5, 9, 11, 0, -5, -6, 6, -6, 6)[j]
      v <- y + c(4.9, -3.6, -6.5, 5.2, -4, -3.5, -4, -4, 4.7)[j]
    }
    used_x <- c(used_x, u)
    used_y <- c(used_y, v)
    segment(x, y, u, v - sign(v-y)*1.5, "#88929F", .13)
    point(x, y, .58, red)
    tx(u, v, label[j], 7)
  }
  popViewport()
}

save_pdf <- function(name, width, height, draw_fun) {
  path <- file.path(figure_dir, name)
  cairo_pdf(path, width = width/25.4, height = height/25.4, family = font,
            bg = "white", fallback_resolution = 600)
  tryCatch(draw_fun(), finally = dev.off())
  message("Wrote ", path)
}

sym <- function(x,y,j,scale=1,legend=FALSE){
 color <- adjustcolor(methodcol[j],alpha.f=if(legend)1 else .61)
 grid.points(unit(x,"native"),unit(y,"native"),pch=shape[j],size=unit(scale*c(1.60,1.40,1.79,1.34,1.95)[j],"pt"),
    gp=gpar(col=color,fill=if(j%in%c(3,5))NA else color,lwd=lw(if(legend).245 else .092)))
}
span <- as.numeric(tapply(d$pos,factor(d$chr,levels=1:12),max))
gap <- .012*sum(span)
starts <- c(0,cumsum(head(span,-1)+gap)); ends <- starts+span
opening <- 19
theta <- function(bp)opening+(360-2*opening)*bp/max(ends)
ang <- theta(starts[d$chr]+d$pos)
mid <- theta((starts+ends)/2)
stopifnot(all(ang>=opening-1e-6 & ang<=360-opening+1e-6))
cosine <- cos(ang*pi/180); sine <- sin(ang*pi/180)
color <- chrcol[d$chr]
FMlim <- pmax(c(425, 200), 25 * ceiling(c(max(d$control_fm), max(d$lowwater_fm)) / 25))
other_lim <- max(6, ceiling(max(summary_table$max_neglog10_p[summary_table$id != "fm"])))
indices <- seq_len(M)
ring <- function(cx,cy,i){
 ax <- function(r,t)cx+r*sin(t*pi/180)
 ay <- function(r,t)cy-r*cos(t*pi/180)
 arc <- function(radius,from=opening,to=360-opening,color="black",width=.13,style=1){
  t <- seq(from,to,length.out=max(12,ceiling((to-from)*2.5)))
  grid.lines(ax(radius,t),ay(radius,t),default.units="native",
             gp=gpar(col=color,lwd=lw(width),lty=style,lineend="butt"))
 }
 for(k in 1:12){
    arc(26.4,theta(starts[k]),theta(ends[k]),width=.87)
    rot <- -mid[k]+ifelse(mid[k]>90 & mid[k]<270,180,0)
    tx(ax(28.30,mid[k]),ay(28.30,mid[k]),paste0("Chr",k),6.5,rot=rot)
 }
 ids <- if(i==3)2:5 else 1:5
 start <- 25.2
 dep <- if(i==3)rep(4.37,4) else c(4.1,rep(3.30,4))
 pad <- (start-5.2-sum(dep))/(length(dep)-1)
 for(k in seq_along(ids)){
    j <- ids[k]; z <- probs(i,j)
    domain <- if(j==1)FMlim[i] else other_lim
    r <- function(v)start-dep[k]*v/domain
    stopifnot(all(is.finite(z)),min(z)>=0,max(z)<=domain)
    arc(start,color="#99A1AA",width=.09)
    rr <- r(z)
    xx <- cx+rr*sine; yy <- cy-rr*cosine
    point(xx[indices],yy[indices],if(k==1).082 else .073,color[indices])
    if(j!=1){
      arc(r(-log10(sug)),color=gray,width=.107,style="14")
      arc(r(-log10(alpha)),color=red,width=.128,style="53")
      h <- which(z > -log10(sug))
      if(length(h))point(xx[h],yy[h],.27,red,"white",.05)
    }
    tx(cx,cy-r(domain/2),short[j],6.55)
    start <- start-dep[k]-pad
 }
 tx(cx,cy+.16,expression(-log[10](italic(P))),6.0)
}

qq <- function(x,y,w,h,i) {
 top <- other_lim
 step <- 1
 Y <- function(z)y+h*(.956-.908*z/top)
 X <- function(z)x+w*(.045+.91*z/5)
 tick <- seq(0,top,by=step)
 segment(x,Y(tick),x+w,Y(tick),gridcol,.128)
 segment(X(0:5),y,X(0:5),y+h,gridcol,.128)
 segment(x-.68,Y(tick),x,Y(tick),ink,.153)
 tx(x-1.15,Y(tick),as.character(tick),7.3,1)
 segment(X(0:5),y+h,X(0:5),y+h+.67,ink,.153)
 tx(X(0:5),y+h+2.27,as.character(0:5),7.3)
 segment(X(0),Y(0),X(5),Y(5),"#333333",.20,"43")
 plot_one <- function(j,f,g,scale=1){
   obs <- sort(probs(i,j),decreasing=TRUE,na.last=NA)
   n <- length(obs)
   stopifnot(max(obs)<=if(j==1)FMlim[i] else top)
   u <- seq_along(obs)
   expected <- -log10((u-.5)/n)

   sym(f(expected[u]),g(obs[u]),j,scale)
 }
 for(j in c(2,4,3,5))plot_one(j,X,Y,1.03)
 box(x+.16,y+.17,20.45,16.55,NA,"white")
 for(j in 2:5){
   sm <- scan(i,j)
   ky <- y+2.62+(j-2)*3.92
   sym(x+2.09,ky,j,3.06,TRUE)
   tx(x+3.96,ky,short[j],7.05,0)
   if(is.finite(sm$lambda))tx(x+9.20,ky,sprintf("\u03bb = %.3f",sm$lambda),7.05,0)
 }
 if(i<3){
    iw <- 16.3; ih <- 10.1
    x0 <- x+w-iw-1.75; y0 <- y+h-ih-3.45
    XF <- function(v)x0+iw*(.036+.93*v/5)
    YF <- function(v)y0+ih*(.94-.88*v/FMlim[i])
    box(x0-5.10,y0-.65,iw+6.50,ih+3.87,NA,"white")
    box(x0-3.42,y0-3.52,iw+4.51,3.16,NA,"white")
    yi <- c(0,100,200)*(if(i==1)2 else 1)
    segment(XF(c(0,2,4)),y0,XF(c(0,2,4)),y0+ih,gridcol,.1)
    segment(x0,YF(yi),x0+iw,YF(yi),gridcol,.1)
    tx(x0-.72,YF(yi),as.character(yi),5.75,1)
    tx(XF(c(0,2,4)),y0+ih+1.5,c("0","2","4"),5.75)
    segment(XF(0),YF(0),XF(5),YF(5),ink,.125,"33")
    plot_one(1,XF,YF,.61)
    box(x0,y0,iw,ih,ink,NA,.125)
    sym(x0-2.10,y0-2.10,1,3.0,TRUE)
    tx(x0-.48,y0-2.10,sprintf("FM  \u03bb = %.3f",scan(i,1)$lambda),6.60,0)
 }
 box(x,y,w,h,ink,NA,.165)
}

draw_s7 <- function(){
 grid.newpage()
 pushViewport(viewport(width=unit(CW,"mm"),height=unit(CH,"mm"),xscale=c(0,CW),yscale=c(CH,0)))
 centers <- c(30.9,91.5,152.1)
 for(i in 1:3){
    cx <- centers[i]
    tx(cx-29.75,3.43,LETTERS[i],12.5,0)
    tx(cx,3.85,ttl[i],9.7)
    ring(cx,34.2,i)
 }
 ly <- 67.30
 segment(27.2,ly,33.8,ly,red,.225,"53");tx(34.9,ly,"Bonferroni",7.7,0)
 segment(52.6,ly,59.2,ly,gray,.25,"14");tx(60.3,ly,"Suggestive",7.7,0)
 segment(79.1,ly-1.46,79.1,ly+1.46,"#A7AFB7",.14)
 tx(84.5,ly,"Ring scales",7.7,0)
 tx(101.7,ly,sprintf("FM (A) 0\u2013%d     FM (B) 0\u2013%d     Others 0\u2013%d",FMlim[1],FMlim[2],other_lim),7.7,0)
 top <- 74.35; h <- 46.7; w <- 51.95
 for(i in 1:3){
   cx <- centers[i]
   tx(cx-29.75,72.15,LETTERS[i+3],12.5,0)
   qq(cx-23.20,top,w,h,i)
 }
 tx(2.40,top+h/2,expression(Observed~~-log[10](italic(P))),8.85,rot=90)
 tx(CW/2,127.85,expression(Expected~~-log[10](italic(P))),8.85)
 fs <- 7.55
 lens <- vapply(long,function(txt)convertWidth(grobWidth(textGrob(txt,gp=gpar(fontfamily=font,fontsize=fs))),"mm",valueOnly=TRUE),0.)
 keywidth <- 3.45+lens
 sp <- (CW-6-sum(keywidth))/4
 stopifnot(sp>1.5)
 xx <- 4.12+c(0,cumsum(head(keywidth,-1)+sp))
 for(j in seq_along(long)){
   sym(xx[j],134.93,j,3.36,TRUE)
   tx(xx[j]+1.96,134.93,long[j],fs,0)
 }
 popViewport()
}
if (mode != "check") {
  save_pdf("Figure5.pdf", 183, 217.3, draw5)
  save_pdf("FigureS7.pdf", CW, CH, draw_s7)
}
