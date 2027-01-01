##################################################
## R scripts for OmicsAnalyst
## Statistical comparison
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

UpdateDE <- function(dataName, fc.lvl, p.lvl = 0.05){
  save.image("updateDE.RData")
  dataSet <- readDataset(dataName)
  res     <- dataSet$comp.res

  if (is.null(res)){
    current.msg <<- "There is no result generated. Have you performed analysis?"
    return(c(0, 0, 0))
  }

  ## ---------- figure out per-gene fold-change -------------------------
  if ("coefficient" %in% colnames(res)){              # old layout
    fc.vec <- abs(as.numeric(res$coefficient))
  } else {                                            # new layout
    ave.idx <- match("AveExpr", colnames(res))
    if (is.na(ave.idx) || ave.idx <= 1){
      AddErrMsg("Cannot locate comparison columns (before AveExpr).");
      return(0);
    }
    comp.mat <- as.matrix(res[ , 1:(ave.idx-1), drop = FALSE])
    mode(comp.mat) <- "numeric"
    fc.vec  <- apply(comp.mat, 1, function(x) max(abs(x), na.rm = TRUE))
  }

  ## ---------- hit index (p-value & FC) --------------------------------
  hit.inx <- (as.numeric(res[ , "P.Value"]) <= p.lvl) & (fc.vec >= fc.lvl)

  if (sum(hit.inx, na.rm = TRUE) == 0){
    return(c(1, 0, nrow(res)))
  }
  hit.rows   <- which(hit.inx)
  res.sig    <- res[hit.rows, , drop = FALSE]

  sig.count      <- nrow(res.sig)
  non.sig.count  <- nrow(res) - sig.count
  dataSet$sig.mat <- res.sig

  ## ---------- taxa branch (unchanged except kept original p_adj filter) ----
  if (exists("m2m", dataSet)){
    res2      <- dataSet$comp.res.taxa
    hit.inx2  <- lapply(res2, function(x) as.numeric(x[ , "p_adj"]) <= p.lvl)
    hit.inx2  <- lapply(hit.inx2, function(x) which(x))
    res.sig2  <- lapply(seq_along(res2), function(i){
                        if (length(hit.inx2[[i]]) == 0) return(res2[[i]][0 , , drop = FALSE])
                        res2[[i]][hit.inx2[[i]], , drop = FALSE]
                      })
    names(res.sig2)           <- colnames(dataSet$taxa_table)
    dataSet$sig.mat.tax       <- res.sig2
    dataSet$sig.count.tax     <- lapply(res.sig2, nrow)
    dataSet$non.sig.count.tax <- Map(function(r,s) nrow(r)-s, res2, dataSet$sig.count.tax)
  }

  RegisterData(dataSet)
  return(c(1, sig.count, non.sig.count))
}


#####to get result for each taxonomy level

GetTaxaCompRes <- function(dataSet,nms1,nms2, nms,sel, meta="newcolumn", paired=FALSE,
                           equal.var=TRUE, nonpar=F,alg){
  
  if(length(sel)==2){

    res <- lapply(dataSet$data.proc.taxa, function(x){
      trimmed.data = as.matrix(x[,which(colnames(x) %in% c(nms1,nms2))])
      x = as.matrix(x)
      inx1 = which(colnames(x) %in% nms1)
      inx2 = which(colnames(x) %in% nms2)
      trimmed.meta.df = dataSet$meta;
      trimmed.meta.df =trimmed.meta.df[which(rownames(trimmed.meta.df) %in% c(nms1,nms2)),];
      trimmed.meta <- factor(trimmed.meta.df[,"newcolumn"]);
      res <- performLimma(trimmed.data, trimmed.meta);
    });
    return(res)
  }
}

#'ANOVA
#'@description Perform anova and only return p values and MSres (for Fisher's LSD)
#'@param x Input the data to perform ANOVA
#'@param cls Input class labels
#'@author Jeff Xia\email{jeff.xia@mcgill.ca}
#'McGill University, Canada
#'License: MIT
aof <- function(x, cls) {
  aov(x ~ cls);
}

gm_mean <- function(x, na.rm=TRUE){
  exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))
}

performLimma <- function(trimmed.data, trimmed.meta){

  load_limma();

  # process class labels
  cls <- as.factor(trimmed.meta);
  inx = 0;
  myargs <- list();
  grp.nms <- levels(cls);

  for(m in 1:(length(grp.nms)-1)){
    for(n in (m+1):length(grp.nms)){
      inx <- inx + 1;
      myargs[[inx]] <- paste(grp.nms[m], "-", grp.nms[n], sep="")
    }
  }

  # create design matrix
  design <- model.matrix(~ 0 + cls) # no intercept
  colnames(design) <- levels(cls);
  myargs[["levels"]] <- design
  contrast.matrix <- do.call(ContrastsForGroups, myargs)

  # perform differential analysis — isolate limma in subprocess
  response <- rsclient_isolated_exec(
    func_body = function(input_data) {
      require(limma)
      td <- input_data$trimmed.data
      des <- input_data$design
      cm <- input_data$contrast.matrix
      cls <- input_data$cls
      fit <- limma::lmFit(td, des)
      fit2 <- limma::contrasts.fit(fit, cm)
      fit2 <- limma::eBayes(fit2)
      topFeatures <- limma::topTable(fit2, number = Inf, adjust.method = "fdr")
      if (length(unique(cls)) == 2) {
        res <- data.frame(stat = topFeatures[, "t"], P.Value = topFeatures[, "P.Value"], adj.P.Value = topFeatures[, "adj.P.Val"])
      } else {
        res <- data.frame(stat = topFeatures[, "F"], P.Value = topFeatures[, "P.Value"], adj.P.Value = topFeatures[, "adj.P.Val"])
      }
      rownames(res) <- rownames(topFeatures)
      list(res = res, design = des)
    },
    input_data = list(trimmed.data = trimmed.data, design = design, contrast.matrix = contrast.matrix, cls = cls),
    packages = c("limma", "qs2"),
    timeout = 300,
    output_type = "qs"
  )
  if (is.list(response) && isFALSE(response$success)) { AddErrMsg(response$message); return(0) }
  result <- response
  dataSet$design <- result$design
  return(result$res)
}

PerformClusteringScatter <- function(filenm, type, nclust){
  nclust = as.numeric(nclust)
  Sys.setenv(RGL_USE_NULL = TRUE)
  load_rgl()
  load_cluster()
  reductionSet <- .get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) {
    AddErrMsg("Dimension reduction results not available."); return(0);
  }
  pos.xyz = reductionSet[[reductionSet$reductionOpt ]]$pos.xyz;
  if(type == "density"){
    load_adpclust()
    if(init == "true"){
      ans = adpclust(pos.xyz)
    }else{
      clusterNum = as.numeric(clusterNum)
      ans = adpclust(pos.xyz, nclust=clusterNum)
    }
    cluster = ans$clusters
    dataSet$clusterObject = ans
  }else if (type == "kmeans"){
    ans = kmeans(pos.xyz, nclust)
    cluster = ans$cluster
  }else{
    distMat = dist(pos.xyz)
    hc = hclust(distMat, "complete")
    cluster <- cutree(hc, k = nclust)
  }
  dataSet$meta$cluster=unname(cluster)
  RegisterData(dataSet)
  
  netData <- list(cluster=unname(cluster), objects=a$objects, ellipse=meshes, meta=dataSet$meta);
  load_rjsonio()
  sink(filenm);
  cat(toJSON(netData));
  sink();

  # purge rgl from Master session after use
  if ("rgl" %in% loadedNamespaces()) {
    try(unloadNamespace("rgl"), silent = TRUE)
    gc(verbose = FALSE)
  }

  return(filenm)
}

PerformClusteringMeta <-function(filenm, meta, type, opt){ 
  Sys.setenv(RGL_USE_NULL = TRUE)
  load_rgl()
  load_cluster()
  reductionSet <- .get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) {
    AddErrMsg("Dimension reduction results not available."); return(0);
  }
  pos.xyz = reductionSet[[reductionSet$reductionOpt ]]$pos.xyz;
    metadf = reductionSet$newmeta

  selMetas = unique(metadf[,meta])
  clustersHolder = list()
  load_adpclust()
  load_factoextra()
  if(opt == "meta"){
    for(i in 1:length(unique(selMetas))){
      inx = metadf[,meta] == selMetas[i]
      clusList = list()
      kmax=10
      r=fviz_nbclust(pos.xyz[inx,], kmeans, method = "silhouette", k.max = kmax)
      maxScore = max(r$data$y)
      inx2 = r$data$y == maxScore
      optimalNumber = as.numeric(r$data$clusters[inx2][1])
      if(nrow(pos.xyz[inx,])<optimalNumber){
        optimalNumber = nrow(pos.xyz[inx,])
      }
      if(type == "kmeans"){
        ans = kmeans(pos.xyz[inx,], optimalNumber)
        clusList$cluster = unname(ans$cluster)
      }else if(type == "peak"){
        ans = adpclust(pos.xyz[inx,], nclust=optimalNumber)
        clusList$cluster = ans$clusters
      }else if(type == "meanshift"){
        load_ks()
        ans = kms(pos.xyz[inx,])
        clusList$cluster = ans$label
      }
      clusList$inxs = which(metadf[,meta] == selMetas[i])
      clustersHolder[[i]]=clusList
    }
  }else{
    clusList = list()
    kmax=10
    
    if(nrow(pos.xyz)<10){
      kmax = nrow(pos.xyz)
    }     
    r=fviz_nbclust(pos.xyz, kmeans, method = "silhouette", k.max = kmax)
    maxScore = max(r$data$y);
    inx2 = r$data$y == maxScore;
    optimalNumber = as.numeric(r$data$clusters[inx2][1])
    if(nrow(pos.xyz)<optimalNumber){
      optimalNumber = nrow(pos.xyz);
    }
    if(type == "kmeans"){
      ans = kmeans(pos.xyz, optimalNumber);
      clusList$cluster = unname(ans$cluster);
    }else if(type == "peak"){
      ans = adpclust(pos.xyz, nclust=optimalNumber);
      clusList$cluster = ans$clusters;
    }else if(type == "meanshift"){
      load_ks()
      ans = kms(pos.xyz, min.clust.size=10);
      clusList$cluster = ans$label;
    }
    clusList$inxs = seq.int(1, length(clusList$cluster));
    clustersHolder[[1]]=clusList;
    cluster <- clusList$cluster;
  }
  
  if(opt == "meta"){
    netData <- list(cluster=clustersHolder, metaNm=selMetas, objects="NA", ellipse="NA", meta=metadf);
  }else{
    netData <- list(cluster=clustersHolder, metaNm=paste0("Cluster ", unique(cluster)), objects="NA", ellipse="NA", meta=metadf);  
  }
  
  load_rjsonio();
  sink(filenm);
  cat(toJSON(netData));
  sink();

  # purge rgl from Master session after use
  if ("rgl" %in% loadedNamespaces()) {
    try(unloadNamespace("rgl"), silent = TRUE)
    gc(verbose = FALSE)
  }

  return(filenm);
}


PerformCustomClustering <- function(filenm, type, ids){
  Sys.setenv(RGL_USE_NULL = TRUE)
  load_rgl()
  load_cluster()
  load_adpclust()
  load_factoextra()
  
  idsvec <- strsplit(ids, "; ")[[1]];
  reductionSet <- .get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) {
    AddErrMsg("Dimension reduction results not available."); return(0);
  }
  pos.xyz = reductionSet[[reductionSet$reductionOpt]]$pos.xyz;
  metadf = reductionSet$newmeta
  
  clustersHolder = list()
  
  inx = which(rownames(pos.xyz) %in% idsvec)
  clusList = list()
  kmax = 10
  r=fviz_nbclust(pos.xyz[inx,], kmeans, method = "silhouette", k.max = kmax)
  maxScore = max(r$data$y)
  inx2 = r$data$y == maxScore
  optimalNumber = as.numeric(r$data$clusters[inx2][1])
  if(nrow(pos.xyz[inx,])<optimalNumber){
    optimalNumber = nrow(pos.xyz[inx,])
  }
  if(type == "kmeans"){
    ans = kmeans(pos.xyz[inx,], optimalNumber)
    clusList$cluster = unname(ans$cluster)
  }else if(type == "peak"){
    ans = adpclust(pos.xyz[inx,], nclust=optimalNumber)
    clusList$cluster = ans$clusters
  }else if(type == "meanshift"){
    load_ks()
    ans = kms(pos.xyz[inx,])
    clusList$cluster = ans$label
  }
  clusList$inxs = inx
  
  netData <- list(cluster=clusList);  
  load_rjsonio()
  sink(filenm);
  cat(toJSON(netData));
  sink();

  # purge rgl from Master session after use
  if ("rgl" %in% loadedNamespaces()) {
    try(unloadNamespace("rgl"), silent = TRUE)
    gc(verbose = FALSE)
  }

  return(filenm)
}

#' Contrast matrix for groups of any name
#'
#' The same matrix as limma's makeContrasts. makeContrasts reads a comparison as an R formula, so it stops at a group
#' called "Wild type", "High-fat" or "5 mg/kg". Here the group names are looked up as they are written.
#' @param ... Comparisons such as "A-B" or "(A-B)-(C-D)"; a named one gives its column that name
#' @param contrasts The comparisons as one character vector
#' @param levels The design matrix, a factor, or the names of its columns
ContrastsForGroups <- function(..., contrasts = NULL, levels) {
  lev <- if (is.factor(levels)) base::levels(levels) else if (is.null(dim(levels))) as.character(levels) else colnames(levels)
  lev[lev == "(Intercept)"] <- "Intercept"
  n <- length(lev)
  con <- c(unlist(list(...)), contrasts)
  nms <- if (is.null(names(con))) rep("", length(con)) else names(con)
  nms[!nzchar(nms)] <- con[!nzchar(nms)]
  one <- function(x) {
    # a comparison of two groups, by far the most common
    hit <- which(outer(lev, lev, paste, sep = "-") == x | outer(lev, lev, paste, sep = " - ") == x, arr.ind = TRUE)
    if (nrow(hit) == 1L) { v <- numeric(n); v[hit[1, 1]] <- v[hit[1, 1]] + 1; v[hit[1, 2]] <- v[hit[1, 2]] - 1; return(v) }
    # otherwise an expression: each group name, the longest that fits, is replaced by a plain one
    out <- ""; i <- 1L; len <- nchar(x); by.len <- order(-nchar(lev)); w <- nchar(lev)
    while (i <= len) {
      k <- 0L
      if (i == 1L || grepl("[-+*/( ]", substr(x, i - 1L, i - 1L))) for (j in by.len) {
        if (w[j] > 0L && substr(x, i, i + w[j] - 1L) == lev[j] && (i + w[j] > len || grepl("[-+*/) ]", substr(x, i + w[j], i + w[j])))) { k <- j; break }
      }
      if (k > 0L) { out <- paste0(out, ".L", k); i <- i + w[k] } else { out <- paste0(out, substr(x, i, i)); i <- i + 1L }
    }
    env <- stats::setNames(lapply(seq_len(n), function(k) as.numeric(seq_len(n) == k)), paste0(".L", seq_len(n)))
    v <- tryCatch(eval(parse(text = out), env, baseenv()), error = function(e) NULL)
    if (!is.numeric(v) || length(v) != n)
      stop("The comparison \"", x, "\" does not fit the groups of the data: ", paste(lev, collapse = ", "), call. = FALSE)
    v
  }
  matrix(unlist(lapply(con, one)), nrow = n, dimnames = list(Levels = lev, Contrasts = unname(nms)))
}
