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
            file.exists(file.path(dat, "canopy_original.tif")),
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
tile <- c(left=2719,top=276,right=4940,bottom=1617)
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
 left <- 2856.5/px; right <- 4916/px; top <- 291.5/px; bottom <- 1583.5/px
 X <- function(v)(2948.4+410.53*v)/px
 Y <- function(v)bottom-(bottom-top)*(.045+v*.91/8)
 frame(tile[1]/px,tile[2]/px,tw/px,th/px,fill="white")
 yt <- seq(0,8,2)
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

draw6 <- function(original,interpolate=TRUE) {
 grid.newpage()
 grid.raster(original,x=.5,y=.5,width=unit(1,"npc"),height=unit(1,"npc"),interpolate=interpolate)
 pushViewport(viewport(xscale=c(0,F6W)/px,yscale=c(F6H,0)/px))
 qq(dev.size("in")[1]*72*px/F6W)
 popViewport()
}

template <- function() {
 base <- tiff::readTIFF(file.path(dat,"canopy_original.tif"),native=TRUE)
 stopifnot(all(dim(base)==c(F6H,F6W)))
 for(row in tile[2]:(tile[4]-1)) base[row*F6W+seq.int(tile[1]+1,tile[3])] <- -1L
 base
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

draw_new_figure6 <- function() {
  suppressPackageStartupMessages(library(ggplot2))
  suppressPackageStartupMessages(library(patchwork))
  tab <- read.delim(file.path(results_dir, pheno_file), check.names = FALSE)
  fitted <- read.delim(file.path(results_dir, "lop_population_mean_fit.tsv"))
  bic <- read.delim(file.path(results_dir, "lop_degree_selection.tsv"))
  selected <- bic[bic$selected, ]
  records <- data.frame(day = tab$day, value = as.vector(as.matrix(tab[, -(1:2)])),
                        line = rep(seq_len(ncol(tab)-2L), each = nrow(tab)))
  style <- theme_bw(base_size = 10, base_family = font) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(
            linewidth = .25, colour = "#E5E7EB"), axis.text = element_text(colour = "black"),
          plot.tag = element_text(size = 15), legend.title = element_blank())
  a <- ggplot(records, aes(day, value)) +
    geom_line(aes(group = line), colour = "#9CA3AF", alpha = .25, linewidth = .22) +
    geom_line(data = fitted, aes(y = fitted_lop), colour = "#0072B2", linewidth = .85) +
    labs(x = "Days after sowing", y = "Canopy cover", tag = "A") + style
  inset <- ggplot(bic, aes(degree, BIC)) +
    geom_vline(xintercept = selected$degree, colour = "#D62728", linetype = 2, linewidth = .3) +
    geom_line(linewidth = .4) + geom_point(size = 1) +
    geom_point(data = selected, colour = "#D62728", size = 1.6) +
    scale_x_continuous(breaks = bic$degree) + labs(x = NULL) + theme_bw(base_size = 7) +
    theme(panel.grid = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), plot.margin = margin(2, 2, 2, 2))
  a <- a + inset_element(inset, .02, .55, .39, .98)
  b <- ggplot(as.data.frame(ordered$mix), aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .35) +
    geom_point(colour = cols[1], size = .6, alpha = .78) +
    annotate("text", x = .08, y = Inf, hjust = 0, vjust = 1.5, size = 3.1,
             label = sprintf("mixFunMap (\u03bb = %.3f)", info$lambda[1])) +
    labs(x = expression(Expected~-log[10](italic(P))),
         y = expression(Observed~-log[10](italic(P))), tag = "B") + style

  genome <- z[z$mapped, ]
  spans <- as.numeric(tapply(genome$pos, genome$chr, max)[chromosomes])
  offsets <- c(0, cumsum(head(spans, -1)))
  genome$x <- genome$pos + offsets[match(genome$chr, chromosomes)]
  genome$y <- -log10(genome$mix)
  ann <- read.csv(file.path(results_dir, "region_annotation.csv"))
  labels <- c(TraesCS5B02G430100 = "AO2", TraesCS2B02G414300 = "FRO2",
              TraesCS6B02G052900 = "SKIP4", TraesCS3A02G453200 = "ATG18a",
              TraesCS1B02G457600 = "SLP2", TraesCS1A02G311900 = "bZIP23",
              TraesCS1B02G129200 = "AIG1", TraesCS1B02G307500 = "SNX2B",
              TraesCS2A02G098100 = "CaM1", TraesCS5B02G257300 = "WRKY2",
              TraesCS2D02G355200 = "DAO5")
  ann$label <- ifelse(ann$gene %in% names(labels), labels[ann$gene], ann$gene)
  locus <- match(ann$top_marker, genome$marker)
  ann$x <- genome$x[locus]
  ann$y <- genome$y[locus]
  ann <- ann[ann$y > -log10(thresholds[2]), , drop = FALSE]
  lim <- data.frame(y = -log10(thresholds), threshold = names(thresholds))
  cplot <- ggplot(genome, aes(x, y)) +
    geom_point(colour = unname(subcols[substring(genome$chr, 5)]), size = .45) +
    geom_hline(data = lim, aes(yintercept = y, colour = threshold), linetype = 2) +
    scale_colour_manual(values = c(Bonferroni = "#D62728", Suggestive = "#7F7F7F")) +
    geom_point(data = ann, colour = "#D62728", size = 1.2) +
    ggrepel::geom_text_repel(data = ann, aes(label = label), seed = 42, size = 2.45,
                            nudge_y = pmax(.5, 5.7 + (rank(ann$x) %% 4) * .77 - ann$y),
                            box.padding = .25, min.segment.length = 0, max.overlaps = Inf,
                            segment.size = .22, segment.colour = "#808897",
                            max.time = Inf, max.iter = 10000) +
    scale_x_continuous(breaks = offsets + spans / 2, labels = substring(chromosomes, 4),
                       expand = expansion(mult = .01)) +
    scale_y_continuous(expand = expansion(mult = c(.02, .27))) +
    labs(x = "Chromosome", y = expression(-log[10](italic(P))), tag = "C") +
    style + theme(axis.text.x = element_text(size = 7.5), legend.position = "inside",
                  legend.position.inside = c(.8, .95), legend.direction = "horizontal",
                  legend.text = element_text(size = 8), legend.background = element_blank())

  top <- readRDS(file.path(results_dir, curve_file))
  curves <- top$genotype_curves$curves
  sd <- top$genetic_sd$curve
  facet_label <- function(x) factor(markers[x], levels = unname(markers))
  curves$locus <- facet_label(curves$marker)
  sd$locus <- facet_label(sd$marker)
  bases <- list(c("CC","CA","AA"), c("AA","AG","GG"),
                c("AA","AG","GG"), c("GG","GT","TT"))
  curves$allele <- mapply(function(m, g) bases[[match(m, names(markers))]][as.integer(g)+1L],
                          curves$marker, curves$genotype)
  edges <- curves[curves$index == max(curves$index), ]
  edges$label_y <- .04 + .065 * (ave(edges$genotype, edges$marker, FUN = rank) - 1)
  d <- ggplot(curves, aes(index, fitted, colour = factor(genotype))) +
    geom_line(linewidth = .75) + facet_wrap(~locus, nrow = 1) +
    geom_text(data = edges, aes(y = label_y, label = allele), hjust = -.35,
              fontface = "bold", size = 2.6) +
    scale_colour_manual(values = c("0" = "#0072B2", "1" = "#E69F00", "2" = "#009E73")) +
    scale_x_continuous(limits = c(0, 300), breaks = seq(0, 300, 100)) +
    labs(x = NULL, y = "Canopy cover", tag = "D") + style +
    theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())
  e <- ggplot(sd, aes(index, genetic_sd)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "#9CA3AF", linewidth = .3) +
    geom_line(colour = "#7B2CBF", linewidth = .75) + facet_wrap(~locus, nrow = 1) +
    scale_x_continuous(limits = c(0, 300), breaks = seq(0, 300, 100)) +
    labs(x = "Days after sowing", y = "Genetic effect", tag = "E") + style +
    theme(strip.text = element_blank(), axis.text.x = element_text(size = 7.5))
  page <- wrap_plots(a, b, cplot, d, e, design = "AB\nCC\nDD\nEE",
                     heights = c(1, 1.45, .69, .69))
  ggsave(file.path(figure_dir, "Figure6.pdf"), page, width = 8.35, height = 10.6,
         units = "in", device = cairo_pdf, family = font, bg = "white")
}

if (mode == "check") {
  check_archive(z, info)
} else {
  if (is_official) {
    base <- template()
    cairo_pdf(file.path(figure_dir, "Figure6.pdf"), width = 183/25.4,
              height = 183*F6H/F6W/25.4, family = font, bg = "white",
              fallback_resolution = 600)
    tryCatch(draw6(base), finally = dev.off())
  } else {
    draw_new_figure6()
  }
  cairo_pdf(file.path(figure_dir, "FigureS8.pdf"), width = cw/25.4, height = ch/25.4,
            family = font, bg = "white", fallback_resolution = 600)
  tryCatch(draw8(), finally = dev.off())
  message("Figure 6 and Figure S8 saved in ", figure_dir)
}
