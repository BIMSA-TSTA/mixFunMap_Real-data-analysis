trait <- "wheat_canopy_cover"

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

chromosomes <- paste0("chr", rep(1:7, each = 3), c("A", "B", "D"))
thresholds <- c(Bonferroni = .05 / 3270, Suggestive = 1 / 18583)
markers <- c("RFL_Contig2772_1693" = "AO2 (5B)", "BS00064448_51" = "FRO2 (2B)",
             "Tdurum_contig42092_348" = "AIG1 (1B)", "wsnp_Ex_c6548_11355524" = "WRKY2 (5B)")
pheno_file <- "phenotype_canopy_cover_FPWW012_matrix.tsv.gz"
curve_file <- "fip1_cc_top4_interpretability.rds"
scan_files <- c(mix = "mixfunmap_lop_results.tsv.gz",
                fm = "comparators/ordinary_funmap_lop4_results.tsv.gz",
                tp = "comparators/minp_gmmat_results.tsv.gz")
dat <- file.path(results_dir, "source_data")

read_inputs <- function() {
  d <- readRDS(file.path(inputs_dir, "analysis_inputs_FPWW012_canopy_cover_lop.rds"))
  d$hard <- readRDS(file.path(inputs_dir, "geno_hardcall.rds"))
  d$annotations <- read.csv(file.path(inputs_dir, "marker_annotations.csv"))
  d$map <- with(d$marker_map, data.frame(marker = marker_id, chr = chrom,
                                         pos = as.numeric(start), mapped = mapped))
  ids <- colnames(d$pheno)
  stopifnot(identical(dim(d$pheno), c(39L, 307L)), length(d$index) == 39L,
            all(is.finite(d$pheno)), all(diff(d$index) > 0), !anyDuplicated(ids),
            identical(colnames(d$geno), ids), identical(rownames(d$Q), ids),
            identical(rownames(d$K), ids), identical(colnames(d$K), ids),
            identical(dimnames(d$geno), dimnames(d$hard)),
            identical(d$map$marker, rownames(d$geno)), nrow(d$map) == 18583L,
            !anyDuplicated(d$map$marker), all(names(markers) %in% d$map$marker),
            all(d$annotations$top_marker %in% d$map$marker))
  d
}

write_tsv <- function(x, name) {
  path <- file.path(results_dir, name)
  con <- if (endsWith(name, ".gz")) gzfile(path, "wt") else file(path, "wt")
  on.exit(close(con))
  write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

ordinary_lop <- function(pheno, hard, map, B) {
  n <- nrow(pheno)
  profile <- function(phi, retain = FALSE) {
    L <- diag(n)
    for (i in 2:n) L[i, 1:(i-1L)] <- phi^(i - seq_len(i-1L))
    R <- tcrossprod(L)
    chol_R <- chol(R)
    Bw <- forwardsolve(t(chol_R), B)
    Yw <- forwardsolve(t(chol_R), pheno)
    beta <- chol2inv(chol(crossprod(Bw))) %*% crossprod(Bw, rowMeans(Yw))
    gamma2 <- mean((Yw - drop(Bw %*% beta))^2)
    if (!retain)
      return(0.5 * (length(pheno) * (log(2*pi) + log(gamma2) + 1) +
                    ncol(pheno) * 2 * sum(log(diag(chol_R)))))
    sigma_chol <- chol(gamma2 * R)
    Bw <- forwardsolve(t(sigma_chol), B)
    Yw <- forwardsolve(t(sigma_chol), pheno)
    list(Bw = Bw, Yw = Yw, info_inv = chol2inv(chol(crossprod(Bw))))
  }
  phi <- optimize(profile, c(1e-4, .98), tol = .Machine$double.eps^.35)$minimum
  null <- profile(phi, TRUE)
  sse <- function(y) {
    b <- null$info_inv %*% crossprod(null$Bw, rowMeans(y))
    sum((y - drop(null$Bw %*% b))^2)
  }
  tests <- t(vapply(seq_len(nrow(hard)), function(i) {
    g <- hard[i, ]
    groups <- (0:2)[tabulate(g + 1L, nbins = 3L) >= 5L]
    if (length(groups) < 2L) stop("Too few genotype groups for ", map$marker[i])
    pooled <- sse(null$Yw[, g %in% groups, drop = FALSE])
    separate <- sum(vapply(groups, function(h)
      sse(null$Yw[, which(g == h), drop = FALSE]), numeric(1L)))
    c(stat = max(0, pooled - separate), df = 5L * (length(groups) - 1L))
  }, numeric(2L)))
  p <- pchisq(tests[, "stat"], tests[, "df"], lower.tail = FALSE)
  data.frame(map, tests, pval = p, converged = is.finite(p))
}

save_figure_data <- function(mix, fm, tp, extra) {
  stopifnot(identical(mix$marker, fm$marker), identical(mix$marker, tp$marker),
            identical(mix$marker, extra$marker))
  z <- data.frame(mix[c("marker", "chr", "pos", "mapped")], mix = mix$pval,
                  fm = fm$pval, tp = tp$pval, rr = extra$rr, pg = extra$pg,
                  mv = extra$mv, fm_df = fm$df)
  z$chr[z$chr == ""] <- NA_character_
  z$mapped <- z$mapped & z$chr %in% chromosomes
  key <- c("mix", "fm", "tp", "rr", "pg", "mv")
  label <- c("mixFunMap", "Functional Mapping", "Time-point GMMAT-minP",
             "RR-GWAS", "Parameter GMMAT-minP", "GEMMA mvLMM")
  df <- c(5L, 5L, NA_integer_, 3L, NA_integer_, 39L)
  info <- data.frame(method = key, label = label, source = key, lambda_df = df,
                     lambda = NA_real_, lambda_n = NA_integer_, n_qq = nrow(z),
                     n_mapped = sum(z$mapped))
  for (i in seq_along(key)) {
    p <- z[[key[i]]]
    if (!all(is.finite(p) & p > 0 & p <= 1)) stop("Invalid P values for ", key[i])
    if (is.finite(df[i])) {
      u <- if (key[i] == "fm") p[z$fm_df == df[i]] else p
      info$lambda_n[i] <- length(u)
      info$lambda[i] <- median(qchisq(u, df[i], lower.tail = FALSE)) / qchisq(.5, df[i])
    }
    sig <- p < thresholds[1]
    sug <- p < thresholds[2] & !sig
    info$sig[i] <- sum(sig)
    info$suggestive_only[i] <- sum(sug)
    info$mapped_sig[i] <- sum(z$mapped & sig)
    info$mapped_suggestive_only[i] <- sum(z$mapped & sug)
    info$peak[i] <- z$marker[which.min(p)]
    info$min_p[i] <- min(p)
  }
  write_tsv(z, "source_data/canopy.tsv.gz")
  write.csv(info, file.path(dat, "methods.csv"), row.names = FALSE, na = "")
  invisible(info)
}

run_analysis <- function() {
  prev <- options(mixFunMap.reml_workers = getOption("mixFunMap.reml_workers", cores))
  on.exit(options(prev))
  dir.create(dat, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(results_dir, "comparators"), showWarnings = FALSE)
  d <- read_inputs()
  write_tsv(data.frame(day = d$index, date = d$dates, d$pheno, check.names = FALSE),
            pheno_file)

  fit <- mixFunMap::fit_mixfunmap(
    pheno = d$pheno, index = d$index, Q = d$Q, K = d$K,
    mean = mixFunMap::mean_lop(degree = "auto", criterion = "BIC",
                                degree_candidates = 2:6, scale_index = TRUE),
    engine = "auto", fix_tau3 = FALSE, fast = FALSE, max_outer = 80L,
    max_reml_optim = 200L, tol_theta = .01, reml_every = 1L, verbose = FALSE
  )
  if (!isTRUE(fit$usable)) stop("The canopy-cover null model was unusable.")
  write_tsv(fit$mean$model_selection, "lop_degree_selection.tsv")
  if (fit$mean$degree != 4L) stop("Canopy BIC selection differs from the study design.")
  B <- mixFunMap::lop_basis(d$index, 4L, scale_index = TRUE)
  mu <- drop(B %*% fit$mean$init(d$pheno, d$index))
  observed <- rowMeans(d$pheno)
  write_tsv(data.frame(date = d$dates, day = d$index, observed_mean = observed,
                       fitted_lop = mu, residual = observed - mu),
            "lop_population_mean_fit.tsv")

  scan <- mixFunMap::scan_mixfunmap(fit, geno = d$geno, test = "wald", cores = cores,
                                    max_outer_snp = 15L, tol_theta = .02)
  beta <- as.matrix(scan$beta)[d$map$marker, , drop = FALSE]
  retry <- !is.finite(beta[, "pval"]) | beta[, "pval"] <= 0 | beta[, "pval"] > 1 |
           beta[, "converged"] <= 0 | beta[, "outer_converged"] <= 0
  if (any(retry)) {
    second <- mixFunMap::scan_mixfunmap(fit, geno = d$geno[retry, , drop = FALSE],
                                        test = "wald", cores = cores,
                                        max_outer_snp = 45L, tol_theta = .01)
    beta[rownames(second$beta), colnames(second$beta)] <- second$beta
    scan$beta[rownames(second$beta), colnames(second$beta)] <- second$beta
  }
  mix <- data.frame(d$map, stat = beta[, "wald5df"], df = 5L, pval = beta[, "pval"],
                    converged = beta[, "converged"] > 0,
                    outer_converged = beta[, "outer_converged"] > 0,
                    beta[, paste0("betaL", 0:4), drop = FALSE])
  write_tsv(mix, scan_files["mix"])
  if (!all(mix$converged & mix$outer_converged)) stop("Unconverged mixFunMap scans.")
  curves <- mixFunMap::estimate_genotype_curves(
    scan = scan, geno = d$geno, hardcall = d$hard, snp = names(markers),
    background = "refit", max_outer_snp = 40L, tol_theta = .01,
    verbose = FALSE, retain_individual = TRUE
  )
  gsd <- mixFunMap::estimate_genetic_sd(curves, method = "conditional", weights = "observed")
  saveRDS(list(markers = names(markers), genotype_curves = curves, genetic_sd = gsd),
          file.path(results_dir, curve_file), compress = "xz")
  ann <- d$annotations
  k <- match(ann$top_marker, mix$marker)
  ann$chr <- mix$chr[k]
  ann$top_pos <- mix$pos[k]
  ann$top_p <- mix$pval[k]
  write.csv(ann, file.path(results_dir, "region_annotation.csv"), row.names = FALSE)

  fm <- ordinary_lop(d$pheno, d$hard, d$map, B)
  write_tsv(fm, scan_files["fm"])
  tp <- as.data.frame(mixFunMap::scan_minp_gmmat(
    pheno = d$pheno, geno = d$geno, index = d$index, Q = d$Q, K = d$K,
    marker_map = d$map[c("marker", "chr", "pos")], correction = "bonferroni",
    maxiter = 200L, tol = 1e-5, primary_optimizer = "AI", fallback_optimizer = "Brent",
    verbose = FALSE, ncores = cores
  ))
  tp$mapped <- d$map$mapped
  write_tsv(tp, scan_files["tp"])

  extra <- extra_scans("canopy", inputs_dir)
  info <- save_figure_data(mix, fm, tp, extra)
  write_tsv(data.frame(dataset = "FIP1_FPWW012_canopy_cover_lop_v1", criterion = "BIC",
                       selected_degree = 4, test_df = 5, n_samples = ncol(d$pheno),
                       n_time_points = nrow(d$pheno), n_markers_scanned = nrow(mix),
                       lambda_gc = info$lambda[1], top_marker = info$peak[1],
                       top_p = info$min_p[1], genomewide_alpha = unname(thresholds[1]),
                       n_bonferroni_significant = info$sig[1]), "analysis_summary.tsv")
  message("Analysis tables saved in ", results_dir)
}

check_archive <- function(z, info) {
  d <- read_inputs()
  ph <- read.delim(file.path(results_dir, pheno_file), check.names = FALSE)
  selection <- read.delim(file.path(results_dir, "lop_degree_selection.tsv"))
  means <- read.delim(file.path(results_dir, "lop_population_mean_fit.tsv"))
  top <- readRDS(file.path(results_dir, curve_file))
  stopifnot(identical(names(ph)[-(1:2)], colnames(d$pheno)),
            all(ph$day == d$index), all(as.Date(ph$date) == d$dates),
            max(abs(as.matrix(ph[, -(1:2)]) - d$pheno)) < 1e-12,
            max(abs(means$observed_mean - rowMeans(d$pheno))) < 1e-12,
            selection$degree[which.min(selection$BIC)] == 4L,
            identical(top$markers, names(markers)), identical(z$marker, d$map$marker),
            identical(z$mapped, d$map$mapped & d$map$chr %in% chromosomes),
            all(file.exists(file.path(results_dir, "figures", c("Figure6.pdf","FigureS8.pdf")))),
            sum(z$tp == 1) == 12880L, sum(z$pg == 1) == 8695L,
            all(info$sig == c(12, 345, 0, 0, 0, 0)),
            all(round(info$lambda[c(1,2,4,6)], 3) == c(.907, 1.250, .948, .865)))
  for (key in names(scan_files)) {
    scan <- read.delim(file.path(results_dir, scan_files[key]))
    stopifnot(identical(scan$marker, z$marker), all(scan$converged),
              identical(scan$chr, d$map$chr), all.equal(scan$pos, d$map$pos),
              max(abs(scan$pval - z[[key]])) < 1e-12)
    if (key == "tp")
      stopifnot(all(scan$n_index_valid == 39L),
                max(abs(pmin(1, 39 * scan$min_p_raw) - scan$pval)) < 1e-12)
    if (key == "fm") stopifnot(all(scan$df == z$fm_df))
  }
  message("Checks passed.")
}

if (mode == "full") run_analysis()

suppressPackageStartupMessages(library(grid))
font <- "Arial"
z <- read.delim(file.path(dat, "canopy.tsv.gz"))
info <- read.csv(file.path(dat, "methods.csv"))
stopifnot(identical(info$method, c("mix","fm","tp","rr","pg","mv")),
          nrow(z) == 18583L, !anyDuplicated(z$marker), sum(z$mapped) == 16503L,
          sum(z$fm_df == 5L) == 17885L, sum(z$fm_df == 10L) == 698L,
          all(info$n_qq == nrow(z)), all(info$n_mapped == sum(z$mapped)),
          identical(which(is.na(info$lambda)), c(3L, 5L)))
for (i in seq_len(nrow(info))) {
  p <- z[[info$method[i]]]
  df <- info$lambda_df[i]
  if (is.finite(df)) {
    u <- if (info$method[i] == "fm") p[z$fm_df == df] else p
    lam <- median(qchisq(u, df, lower.tail = FALSE)) / qchisq(.5, df)
    stopifnot(length(u) == info$lambda_n[i], abs(lam - info$lambda[i]) < 1e-9)
  }
  sig <- p < thresholds[1]
  sug <- p < thresholds[2] & !sig
  stopifnot(all(is.finite(p) & p > 0 & p <= 1), sum(sig) == info$sig[i],
            sum(sug) == info$suggestive_only[i], sum(z$mapped & sig) == info$mapped_sig[i],
            sum(z$mapped & sug) == info$mapped_suggestive_only[i],
            z$marker[which.min(p)] == info$peak[i], abs(min(p)/info$min_p[i] - 1) < 1e-10)
}

fm_limit <- max(20, 5 * (floor(-log10(info$min_p[2])/5) + 1))
other_limit <- max(7, floor(-log10(min(info$min_p[3:6]))) + 1)
F6W <- 5000; F6H <- 6095; px <- 4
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
 left <- 2856.5/px; right <- 4916/px; top <- 291.5/px; bottom <- 1583.5/px
 X <- function(v)(2948.4+410.53*v)/px
 ceiling_y <- max(8, 4 * ceiling(max(ordered$mix$y) / 4))
 Y <- function(v)bottom-(bottom-top)*(.045+v*.91/ceiling_y)
 yt <- seq(0,ceiling_y,length.out=5)
 seg(left,Y(yt),right,Y(yt))
 seg(X(0:4),top,X(0:4),bottom)
 seg(X(0),Y(0),right,Y((4916-2948.4)/410.53),"#333333",1.75,"43")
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

draw8a <- function(){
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
     if(!inset && is_official){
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
 axes(x,y,w,h,0:other_limit,c(3,5,4,6))
 txt(4.7,y+h/2,expression(Observed~-log[10](italic(P))),10.8,rot=90)
 txt(x+w/2,y+h+7.35,expression(Expected~-log[10](italic(P))),10.8)
 for(rect in list(fmBox,keyBox))panel(rect[1],rect[2],rect[3],rect[4],NA,"white")
 axes(22.7,12.4,44,21.2,seq(0,fm_limit,5),2,TRUE)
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
thr <- -log10(thresholds)
track <- 2:6
rmax <- c(fm_limit, rep(other_limit, 4))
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
           min(radius(h))>=inner[k])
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
 u <- if(k==1)seq(0,fm_limit,5) else seq(0,other_limit,2)
 ri <- radius(u)
 segment(X(outer[k],a),Y(outer[k],a),X(inner[k],a),Y(inner[k],a),width=.21)
 segment(X(ri,a),Y(ri,a),X(ri,a)-.66,Y(ri,a)-.23,width=.16)
 txt(X(ri,a)-1.04,Y(ri,a)-.31,as.character(u),6.6,adj=1,col=axiscol)
 lab <- c("Functional Mapping","Time-point GMMAT-minP","RR-GWAS","Parameter\nGMMAT-minP","GEMMA\nmvLMM")[k]
 txt(cx-1.75,cy-mean(c(outer[k],inner[k]))-ifelse(k==5,.85,0),lab,
     c(9.15,8.9,9.15,8.7,8.05)[k])
}

draw8b <- function(){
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

draw8 <- function(){
 grid.newpage()
 pushViewport(viewport(width=unit(cw,"mm"),height=unit(ch,"mm"),xscale=c(0,cw),yscale=c(ch,0)))
 draw8a()
 draw8b()
 popViewport()
}

draw6 <- function() {
  ph <- read.delim(file.path(results_dir, pheno_file), check.names = FALSE)
  obs <- as.matrix(ph[, -(1:2)])
  fit <- read.delim(file.path(results_dir, "lop_population_mean_fit.tsv"))
  bic <- read.delim(file.path(results_dir, "lop_degree_selection.tsv"))
  ann <- read.csv(file.path(results_dir, "region_annotation.csv"))
  effects <- readRDS(file.path(results_dir, curve_file))
  means <- effects$genotype_curves$curves
  sd <- effects$genetic_sd$curve
  stopifnot(identical(ph$day, fit$day), ncol(obs) == 307L, nrow(obs) == 39L,
            identical(effects$markers, names(markers)), sum(bic$selected) == 1L,
            bic$selected[which.min(bic$BIC)], all(is.finite(obs)))

  grid.newpage()
  pushViewport(viewport(xscale = c(0, F6W), yscale = c(F6H, 0)))
  on.exit(popViewport())
  scale <- dev.size("in")[1] * 72 / F6W
  stroke <- function(width) width * scale * 96 / 72
  text6 <- function(x, y, label, size, rot = 0, h = .5, col = "black", face = 1) {
    grid.text(label, x, y, rot = rot, hjust = h, vjust = .5, default.units = "native",
              gp = gpar(fontfamily = font, fontsize = size * scale, col = col, fontface = face))
  }
  line6 <- function(x, y, x1, y1, col = "#E5E7EB", width = 4.8, style = 1) {
    grid.segments(x, y, x1, y1, default.units = "native",
                  gp = gpar(col = col, lwd = stroke(width), lty = style, lineend = "butt"))
  }
  curve6 <- function(x, y, col, width, n = length(x)) {
    grid.polyline(x, y, id.lengths = rep(n, length(y) / n), default.units = "native",
                  gp = gpar(col = col, lwd = stroke(width), lineend = "butt", linejoin = "round"))
  }
  box6 <- function(l, t, r, b, width = 7.5, frame = "#333333", fill = NA) {
    grid.rect((l + r) / 2, (t + b) / 2, r - l, b - t, default.units = "native",
              gp = gpar(col = frame, fill = fill, lwd = stroke(width)))
  }
  point6 <- function(x, y, r, fill) {
    grid.circle(x, y, r = unit(r * scale, "bigpts"), default.units = "native",
                gp = gpar(col = NA, fill = fill))
  }
  ticks6 <- function(left, bottom, xt, yt, xl, yl, sx, sy, xpad = 25, ypad = 41) {
    if (length(xt)) {
      line6(xt, bottom, xt, bottom + 20, "#333333", 7.4)
      text6(xt, bottom + .55 * sx + xpad, xl, sx)
    }
    if (length(yt)) {
      line6(left - 20, yt, left, yt, "#333333", 7.4)
      text6(left - ypad, yt - 1, yl, sy, h = 1)
    }
  }
  project <- function(v, low, high, padding = .05) {
    limits <- range(v) + c(-1, 1) * padding * diff(range(v))
    function(x) low + (high - low) * (x - limits[1]) / diff(limits)
  }

  text6(192, 247, "A", 174)
  time <- project(ph$day, 520, 2552)
  ycover <- project(range(obs, fit$fitted_lop, 0), 1577.3, 285.5)
  tx <- c(0, 100, 200)
  ty <- seq(0, 1, .25)
  line6(time(tx), 288, time(tx), 1576.5)
  line6(522, ycover(ty), 2550, ycover(ty))
  line6(522, ycover(0), 2550, ycover(0), "#9CA3AF", 8.1, "44")
  curve6(rep(time(ph$day), ncol(obs)), ycover(as.vector(obs)),
         adjustcolor("#9CA3AF", alpha.f = .25), 5.05, nrow(obs))
  curve6(time(fit$day), ycover(fit$fitted_lop), "#0072B2", 18.25)
  box6(522, 288, 2550, 1576.5, 4.2)
  ticks6(522, 1576.5, time(tx), ycover(ty), tx, sprintf("%.2f", ty), 104, 104)
  text6(176, 946, "Canopy cover", 124, 90)
  text6(1806, 1778, "Days after sowing", 124)

  deg <- project(bic$degree, 685.5, 1295)
  score <- project(bic$BIC, 776.5, 331)
  bx <- deg(bic$degree)
  by <- score(bic$BIC)
  best <- which(bic$selected)
  box6(562, 313, 1329, 905, 3, "#9CA3AF", "white")
  line6(bx[best], 775.5, bx[best], 332.5, "#D62728", 7.1, "44")
  curve6(bx, by, "#374151", 10.1)
  point6(bx, by, 16.5, "#374151")
  point6(bx[best], by[best], 22.5, "#D62728")
  box6(687, 332.5, 1293, 775.5, 3.2)
  line6(bx, 775.5, bx, 792, "#333333", 6)
  text6(bx, 834, bic$degree, 66)
  text6(611, 553, "BIC", 76, 90)

  text6(2718, 193, "B", 174)
  text6(2948.4 + 410.53 * (0:4), 1659, 0:4, 96)
  text6(3945, 1779, expression(Expected~symbol("-")*"log("*italic(p)*")"), 123)
  text6(2659, 947, expression(Observed~symbol("-")*"log("*italic(p)*")"), 123, 90)
  pushViewport(viewport(xscale = c(0,F6W) / px, yscale = c(F6H,0) / px))
  qq(scale * px)
  popViewport()

  text6(182, 1882, "C", 174)
  starts <- c(0, cumsum(head(chrlen, -1L)))
  pos <- starts[ix] + zz$pos
  lp <- -log10(zz$mix)
  genome <- project(pos, 500.5, 4959, .005)
  significance <- project(c(0, max(lp, thr) * 1.35), 3633.5, 1907)
  centers <- genome(starts + chrlen / 2)
  breaks <- seq(0, max(lp, thr) * 1.35 * 1.05, by = 2.5)
  line6(centers, 1907, centers, 3633.5)
  line6(500.5, significance(breaks), 4959, significance(breaks))
  point6(genome(pos), significance(lp), 10.32, ptcol)
  threshold_col <- c("#D62728", "#7F7F7F")
  line6(500.5, significance(thr), 4959, significance(thr), threshold_col, 9.835, "44")

  labels <- data.frame(
    gene = c("1A02G311900", "1A02G425000", "1B02G129200", "1B02G307500", "1B02G457600",
             "2A02G098100", "2B02G041600", "2B02G414300", "2B02G514900", "2D02G355200",
             "3A02G453200", "3B02G149200", "4B02G029300", "5A02G015600", "5A02G428800",
             "5B02G257300", "5B02G430100", "6A02G123800", "6B02G052900", "7B02G316600"),
    name = c("bZIP23", "", "AIG1", "SNX2B", "SLP2", "CaM1", "", "FRO2", "", "DAO5",
             "ATG18a", "", "", "", "", "WRKY2", "AO2", "", "SKIP4", ""),
    dx = c(-15,224,16,122,152,405,-215,-159,-210,191,-199,237,443,-215,-113,119,-136,225,166,-148),
    dy = c(53,292,-92,210,-67,142,-79,-75,64,78,-73,243,227,-79,88,-64,57,-82,68,172),
    lead_x = c(0,211,15,117,95,291,-85,-104,-31,132,-45,214,45,-85,-72,49,-77,92,89,-134),
    lead_y = c(0,241,-49,159,-24,129,-36,-31,12,26,-50,191,213,-36,36,-21,5,-39,17,120)
  )
  hit <- match(ann$top_marker, zz$marker)
  offset <- labels[match(ann$gene, paste0("TraesCS", labels$gene)), ]
  stopifnot(!anyNA(hit), !anyNA(offset), !anyDuplicated(hit))
  keep <- lp[hit] > thr[2]
  ax <- genome(pos[hit[keep]])
  ay <- significance(lp[hit[keep]])
  layout <- offset[keep, ]
  if (length(ax)) {
    line6(ax, ay, ax + layout$lead_x, ay + layout$lead_y, "#6B7280", 4.9)
    point6(ax, ay, 17.2, "#D62728")
    text6(ax + layout$dx, ay + layout$dy - 5,
          ifelse(nzchar(layout$name), layout$name, ann$gene[keep]), 73.5, col = "#111111")
  }
  box6(500.5, 1907, 4959, 3633.5)
  ticks6(500.5, 3633.5, centers, significance(breaks), substring(chromosomes, 4),
         sprintf("%.1f", breaks), 64.5, 101.5, xpad = 29.5, ypad = 37.5)
  text6(217, 2662, expression(symbol("-")*"log("*italic(p)*")"), 123, 90)
  text6(2664, 3829, "Chromosome", 124)
  box6(3543, 1962, 4948, 2140, frame = NA, fill = "white")
  line6(c(3595,4237), 2035, c(3750,4392), 2035, threshold_col, 11.1, "44")
  text6(c(3990,4646), 2034, names(thresholds), 82)

  text6(224, 4015, "D", 174)
  text6(237, 4875, "E", 174)
  text6(340, 4452, "Canopy cover", 111, 90)
  text6(340, 5419, "Genetic effect", 111, 90)
  text6(2516, 5954, "Days after sowing", 124)
  line_cols <- c("#0072B2", "#E69F00", "#009E73")
  bases <- list(c("CC","CA","AA"), c("AA","AG","GG"),
                c("AA","AG","GG"), c("GG","GT","TT"))
  ymax <- max(means$index)
  dy <- project(means$fitted, 4893, 4098)
  ey <- project(c(0, sd$genetic_sd), 5724, 4930)
  tx <- seq(0, 300, 100)
  yt <- seq(0, .6, .2)
  st <- seq(0, .03, .01)
  for (j in seq_along(markers)) {
    l <- 687.5 + (j - 1) * 1046.1
    r <- l + 1006.9
    day <- function(x) l + (r - l + 3) * (.01 + x / (1.06 * ymax)) / 1.25 - 1.9
    line6(day(tx), 4099.5, day(tx), 4891.5)
    line6(day(tx), 4930.5, day(tx), 5723.5)
    line6(l, dy(yt), r, dy(yt))
    line6(l, ey(st), r, ey(st))
    line6(l, ey(0), r, ey(0), "#9CA3AF", 6.55, "44")
    d <- means[means$marker == names(markers)[j], ]
    e <- sd[sd$marker == names(markers)[j], ]
    levels <- sort(unique(d$genotype))
    stopifnot(nrow(e) == nrow(ph), all(levels %in% 0:2))
    for (g in levels) {
      u <- d[d$genotype == g, ]
      curve6(day(u$index), dy(u$fitted), line_cols[g + 1], 16.85)
    }
    label_y <- min(means$fitted) + diff(range(means$fitted)) * (.04 + .075 * (seq_along(levels) - 1))
    text6(day(1.06 * ymax), dy(label_y) - 3, bases[[j]][levels+1], 69.8, h = 0,
          col = line_cols[levels+1], face = 2)
    curve6(day(e$index), ey(e$genetic_sd), "#7B2CBF", 17.0)
    box6(l, 4099.5, r, 4891.5)
    box6(l, 4930.5, r, 5723.5)
    box6(l, 4009.5, r, 4096.5, 4.3, "#D1D5DB", "#F3F4F6")
    text6((l+r)/2, 4052, markers[j], 78.8)
    ticks6(l, 5723.5, day(tx), NULL, tx, NULL, 96.4, 96.4, xpad = 20.5)
  }
  ticks6(687.5, 4891.5, NULL, dy(yt), NULL, sprintf("%.1f", yt), 96.4, 96.4, ypad = 35.5)
  ticks6(687.5, 5723.5, NULL, ey(st), NULL, sprintf("%.2f", st), 96.4, 96.4, ypad = 35.5)
}

if (mode == "check") {
  check_archive(z, info)
} else {
  cairo_pdf(file.path(figure_dir, "Figure6.pdf"), width = 183/25.4,
            height = 183*F6H/F6W/25.4, family = font, bg = "white",
            fallback_resolution = 600)
  tryCatch(draw6(), finally = dev.off())
  cairo_pdf(file.path(figure_dir, "FigureS8.pdf"), width = cw/25.4, height = ch/25.4,
            family = font, bg = "white", fallback_resolution = 600)
  tryCatch(draw8(), finally = dev.off())
  message("Figure 6 and Figure S8 saved in ", figure_dir)
}
