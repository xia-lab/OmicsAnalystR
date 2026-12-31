
##############################################
##############################################
########## Utilities for web-server ##########
##############################################
##############################################


GetNodeMat <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
    df <- .readDataTable('node_table.csv')
    df[,-c(1:2)] <- lapply(df[,-c(1:2)], function(col) as.numeric(as.character(col)))
    #reductionSet$imgSet$node_table <<- df;
  #}
  return(as.matrix(df[,-c(1:2)]))  # ensure matrix of numerics
}

GetNodeRowNames <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  df$Id;
}

GetNodeGeneSymbols <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  df$Label;
}

GetNodeColNames <- function(){
  #reductionSet <- .get.rdt.set();

  #if(is.null(reductionSet$imgSet$node_table)){
  df <- .readDataTable('node_table.csv')
    #reductionSet$imgSet$node_table <<- df;

  #}
  return(colnames(df[,-c(1:2)]));

}

GetCovSigFileName <-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.nm;
}

GetCovSigMat<-function(dataName){
  dataSet <- readDataset(dataName);
  drops <- c("ids","label")
  return(CleanNumber(as.matrix(dataSet$analSet$cov$sig.mat[, !(names(dataSet$analSet$cov$sig.mat) %in% drops)])));
}

GetCovSigRowNames<-function(dataName){
  dataSet <- readDataset(dataName);
  rownames(dataSet$analSet$cov$sig.mat);
}

GetCovSigSymbols<-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.mat$label
}


GetCovSigIDs<-function(dataName){
  dataSet <- readDataset(dataName);
  dataSet$analSet$cov$sig.mat$ids
}


GetCovSigColNames<-function(dataName){
  dataSet <- readDataset(dataName);
  drops <- c("ids","label");
  colnames(dataSet$analSet$cov$sig.mat[,!(names(dataSet$analSet$cov$sig.mat) %in% drops)]);
}

GetCovDENums <- function(dataName){
    deNum <- nrow(dataSet$analSet$cov$sig.mat);
    nonDeNum <- nrow(dataSet$comp.res) - deNum;
    return(c(deNum, nonDeNum));
}



# users can manually update sample names
UpdateFeatureName <-function(dataName, old.nm, new.nm){
  dataSet <- readDataset(dataName);
  inx <- names(dataSet$enrich_ids) == old.nm;
  names(dataSet$enrich_ids)[inx] <- new.nm;
  return(RegisterData(dataSet));
}

SetDimMethod <- function(method){
  SetReductionOpt(method);
}


GetLoadingFileName <-function(dataName){
  reductionSet<-.get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return("");
  dataSet <- readDataset(dataName);
  reductionSet[[reductionSet$reductionOpt]]$loading.file.nm;
}

# Resolve a dataName to its UNIQUE integration block label (reductionSet$layer.labels, aligned
# with reductionSet$filenms). The loadings / var.exp are keyed by these labels, which equal the
# raw dataSet$type for DISTINCT-type runs but differ ("met_t" -> "met_t_1") when two layers share
# a type. Falls back to the raw type for a reductionSet made before layer.labels existed.
.OaLayerLabel <- function(reductionSet, dataName){
  ll <- reductionSet$layer.labels; fn <- reductionSet$filenms;
  if(!is.null(ll) && !is.null(fn)){
    i <- match(dataName, fn);
    if(!is.na(i) && i >= 1L && i <= length(ll)) return(ll[i]);
  }
  tryCatch(as.character(readDataset(dataName)$type), error = function(e) dataName);
}

GetLoadingMat<-function(dataName){
  reductionSet<-.get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return(matrix(0));
  omicstype <- .OaLayerLabel(reductionSet, dataName);
  loading.pos.xyz <- reductionSet[[reductionSet$reductionOpt]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  drops <- c("ids","label", "type")
  return(CleanNumber(as.matrix(loading.pos.xyz[inx,!(names(loading.pos.xyz) %in% drops)])));
}

GetLoadingIds<-function(dataName){
  reductionSet<-.get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return(character(0));
  omicstype <- .OaLayerLabel(reductionSet, dataName);
  loading.pos.xyz <- reductionSet[[reductionSet$reductionOpt]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  loading.pos.xyz$ids[inx];
}

GetLoadingSymbols<-function(dataName){
  reductionSet<-.get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return(character(0));
  omicstype <- .OaLayerLabel(reductionSet, dataName);
  loading.pos.xyz <- reductionSet[[reductionSet$reductionOpt]]$loading.pos.xyz
  inx <- loading.pos.xyz$type %in% omicstype;
  loading.pos.xyz$label[inx];
}

GetLoadingColNames<-function(dataName){
  reductionSet<-.get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return(character(0));
  dataSet <- readDataset(dataName);
  drops <- c("ids","label", "type")
  loading.pos.xyz <- reductionSet[[reductionSet$reductionOpt]]$loading.pos.xyz
  colnames(loading.pos.xyz[!(names(loading.pos.xyz) %in% drops)]);
}

GetVarianceArr<-function(dataName){
  reductionSet <- .get.rdt.set();
  if (is.null(reductionSet$reductionOpt) || is.null(reductionSet[[reductionSet$reductionOpt]])) return(c(0, 0, 0));
  df <- reductionSet[[reductionSet$reductionOpt]]$var.exp;
  varArr <- df[, .OaLayerLabel(reductionSet, dataName)];
  varArr <- signif(varArr,4)*100;
  return(varArr);
}

GetOmicsDataDims <- function(dataName){
  dataSet <- readDataset(dataName);
  dm <- dim(dataSet$data.proc);
  naNum <- sum(is.na(dataSet$data.proc));
  return(c(dm, naNum));
} 

GetMultiSummary <- function(){
  sel.nms <- names(mdata.all);
  featureNumAnn <- "";
  featureNumFilter <- "";
  dat.nms <- "";
  for(i in 1:length(sel.nms)){
    dataSet = readDataset(sel.nms[i]);
    datAnn <- ov_qs_read(dataSet$data.annotated.path);
    datProc <- dataSet$data.proc;
    if(i == 1){
      cls.lbls <- dataSet$meta[,1]
      featureNumAnn <- nrow(datAnn);
      featureNumFilter <- nrow(datProc);
      sampleNum <- ncol(datProc);
      dat.nms <- sel.nms[i];
    }else{
      featureNumAnn <- c(featureNumAnn, nrow(datAnn));
      featureNumFilter <- c(featureNumFilter, nrow(datProc));
      dat.nms <- c(dat.nms, sel.nms[i]);
    }
  }
  featureNumAnn <- paste(featureNumAnn, collapse="; ");
  featureNumFilter <- paste(featureNumFilter, collapse="; ");
  dat.nms <- paste(dat.nms, collapse="; ");
  cls.lbls <- unique(cls.lbls);
  cls.lbls <- paste(cls.lbls, collapse="; ");
  res <- list(
    sampleNum = sampleNum,
    featureNumAnn = featureNumAnn,
    dat.nms = dat.nms,
    cls.lbls = cls.lbls,   
    featureNumFilter = featureNumFilter
  )
  infoSet <- readSet(infoSet, "infoSet");
  infoSet$paramSet$summaryUploadedData <- res;
  saveSet(infoSet);
  return(unlist(res))
}

SetReductionOpt <- function(opt){
  reductionSet<-.get.rdt.set();
  # the current method is one that has a result: a choice made on the page before it is run does not replace it
  cur <- reductionSet$reductionOpt;
  if(is.null(reductionSet[[opt]]) && !is.null(cur) && !is.null(reductionSet[[cur]])){
    return(invisible(NULL));
  }
  reductionSet$reductionOpt <- opt;
  # Persist the change (was missing, so reductionOpt was never actually stored and
  # downstream views gated on it reported "Dimension reduction results not available").
  .set.rdt.set(reductionSet);
}


CheckDetailsTablePerformed <-function(type, dataName){
  reductionSet<-.get.rdt.set();
  dataSet <- readDataset(dataName);
  omicstype <- dataSet$type;

  performed <- T;
  if(grepl("loading", type)){
    reductOpt <- gsub("loading_","", type);
    performed <- !is.null(reductionSet[[reductOpt]]$loading.pos.xyz);
  }else if(startsWith(type, "OmicsData #")){
    performed <- !is.null(dataSet$analSet$cov$sig.mat);
  }else if(type == "node"){
    performed <- file.exists("node_table.csv");
  }

  print(paste("checkPerformed=", type, "====",performed));

  return(performed)
}

# =============================================================================
# RSclient Subprocess Execution (Rserve fork isolation)
# =============================================================================
# Core infrastructure for isolating heavy R packages in forked Rserve children.
# RSclient comes with Rserve and is available on all deployments.
# pro_report_utils.R provides report rendering isolation.

#' Execute R function in forked Rserve child via RSclient
#' @param func Function to run
#' @param args List of arguments passed via do.call
#' @param timeout_sec Hard timeout in seconds
#' @return Result of do.call(func, args)
# Backward-compatible alias: external/community callers of the old name still resolve.
run_func_via_rc_microservice <- function(...) run_func_via_microservice(...)

run_func_via_microservice <- function(func, args = list(), timeout_sec = 60) {
  # RSclient has been retired — always run in a fresh callr subprocess (falling
  # back to in-process below); never dispatch to the nested RSclient fork.
  # Run the closure in a fresh, short-lived R process (a microservice), which then exits and reclaims
  # all memory it used plus any packages it attached. Replaces the old nested Rserve-client path, which
  # reliably crashed the worker with "Fatal error: unable to initialize the JIT" (Rserve error 127) —
  # the failure that left count normalization (logcount/RLE/TMM/MORlog) throwing and downstream DE
  # running on raw counts. Falls back to in-process if callr is unavailable or the child errors, so a
  # caller never breaks. `func` is a self-contained closure that exchanges data via ov_qs_* bridge
  # files, so the child only needs those helpers defined; the result travels back through the files.
  if (requireNamespace("callr", quietly = TRUE)) {
    child_failed <- FALSE
    timed_out <- FALSE
    res <- tryCatch(
      callr::r(
        func = function(func, args) {
          .ov_qs_old <- function(file, ...) { if (!identical(readBin(file, "raw", 4L), as.raw(c(0x0b, 0x0e, 0x0a, 0x0c)))) return(qs2::qs_read(file, ...)); if (requireNamespace("qs", quietly = TRUE)) return(qs::qread(file, ...)); stop(basename(file), " was saved by an earlier version, in a format this R cannot read. Reopen the project on the R it was made with and save it again, or run the analysis again.", call. = FALSE) }
          ov_qs_read <- function(file, ...) {
            if (file.exists(file)) { r <- try(qs2::qs_read(file, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(file, ...)) }
            if (endsWith(tolower(file), ".qs")) { v2 <- paste0(substr(file, 1, nchar(file) - 3L), ".qs2"); if (file.exists(v2)) { r <- try(qs2::qs_read(v2, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v2, ...)) } }
            else if (endsWith(tolower(file), ".qs2")) { v1 <- paste0(substr(file, 1, nchar(file) - 4L), ".qs"); if (file.exists(v1)) { r <- try(qs2::qs_read(v1, ...), silent = TRUE); if (!inherits(r, "try-error")) return(r); return(.ov_qs_old(v1, ...)) } }
            stop("ov_qs_read: neither .qs2 nor .qs found for: ", file, call. = FALSE)
          }
          ov_qs_save <- function(obj, file, ...) { .a <- list(...); for (.k in c("preset", "nthreads", "check_hash")) .a[[.k]] <- NULL; do.call(qs2::qs_save, c(list(object = obj, file = file), .a)); invisible(file) }
          ov_qs_exists <- function(file) { if (file.exists(file)) return(TRUE); if (endsWith(tolower(file), ".qs")) return(file.exists(paste0(substr(file, 1, nchar(file) - 3L), ".qs2"))); if (endsWith(tolower(file), ".qs2")) return(file.exists(paste0(substr(file, 1, nchar(file) - 4L), ".qs"))); FALSE }
          assign("ov_qs_read", ov_qs_read, globalenv()); assign("ov_qs_save", ov_qs_save, globalenv()); assign("ov_qs_exists", ov_qs_exists, globalenv())
          do.call(func, args)
        },
        args = list(func = func, args = args), timeout = timeout_sec, show = FALSE,
        # supervise: the child dies with this process. callr enforces the timeout from here, so a child left behind when this
        # process is killed would run without any limit.
        supervise = TRUE
      ),
      error = function(e) {
        if (inherits(e, "callr_timeout_error")) {
          # A job that ran out of time is not run again in-process: setTimeLimit cannot stop C code (dist, hclust, BLAS),
          # so it would run without a limit inside this process. The caller sees no result, as for any failed child.
          message("[rc_microservice] child stopped after ", timeout_sec, " s; not run again in-process")
          timed_out <<- TRUE
          return(NULL)
        }
        message("[rc_microservice] child failed (", conditionMessage(e), "); running in-process"); child_failed <<- TRUE; NULL })
    if (timed_out) return(invisible(NULL))
    if (!child_failed) return(res)
  }
  # Fallback: run in-process (correct result; no separate-process memory reclaim).
  setTimeLimit(elapsed = timeout_sec, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  invisible(do.call(func, args))
}


# Offers the data a figure is drawn from, and the call that draws it from that data alone, to an optional hook (option
# "ov.plot_data_hook"). Without a hook this does nothing, so the package stands on its own.
#   img    the figure's name without "dpi<N>" and the extension
#   data   everything the drawing function reads
#   draw   NAME of the function Draw<X>(pd, imgNm, dpi, format, ...) that draws from `data` alone
#   args   further named literal arguments of that call
#   export named list of tables behind the figure, offered as downloads
.ov_plot_data <- function(img, data, draw, args = list(), export = NULL) {
  h <- getOption("ov.plot_data_hook")
  if (is.function(h)) tryCatch(if (is.null(export)) h(img, data, draw, args) else h(img, data, draw, args, export), error = function(e) NULL)
  invisible(NULL)
}

#' Execute heavy package function in isolated RSclient fork
#' @param func_body Function(input_data) to run in child
#' @param input_data List serialized via qs to child
#' @param packages Packages to load in child before execution
#' @param timeout Timeout in seconds
#' @param output_type "qs" for complex objects
#' @param helpers Names of this package's functions that func_body calls. The child is a fresh R process: func_body
#'   travels with the frame it was written in, but not with the session's global environment, so a package function
#'   it calls by name is "could not find function" there unless it is named here.
#' @return Result from child process
rsclient_isolated_exec <- function(func_body, input_data, packages = character(0),
                                   timeout = 180, output_type = "qs", helpers = character(0)) {
  helper_fns <- mget(as.character(helpers), envir = parent.frame(), mode = "function", inherits = TRUE)
  bridge_tmp <- file.path(tempdir(), "rsclient_bridge")
  if (!dir.exists(bridge_tmp)) dir.create(bridge_tmp, recursive = TRUE)
  uid <- paste0(sample(letters, 6), collapse = "")
  input_path <- file.path(bridge_tmp, paste0(uid, "_in.qs"))
  output_path <- file.path(bridge_tmp, paste0(uid, "_out.qs"))
  ov_qs_save(input_data, input_path, preset = "fast")
  Sys.sleep(0.02)
  on.exit({ for (p in c(input_path, output_path)) if (file.exists(p)) unlink(p) }, add = TRUE)
  result <- run_func_via_microservice(
    func = function(input_path, output_path, func_body, pkgs, helper_fns) {
      tryCatch({
        for (h in names(helper_fns)) assign(h, helper_fns[[h]], envir = globalenv())
        # Suppress quartz/X11 popups from rgl
        Sys.setenv(RGL_USE_NULL = TRUE)
        # HDF5Array .onLoad calls init_global_counter() which fails if counter
        # files already exist in tempdir(). Remove stale counters before loading.
        if ("MOFA2" %in% pkgs || "HDF5Array" %in% pkgs) {
          stale <- list.files(tempdir(), pattern = "^HDF5Array_", full.names = TRUE)
          if (length(stale) > 0) unlink(stale)
        }
        for (pkg in pkgs) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
        input_data <- ov_qs_read(input_path)
        res <- func_body(input_data)
        ov_qs_save(res, output_path, preset = "fast")
        Sys.sleep(0.02)
        list(success = TRUE)
      }, error = function(e) {
        list(success = FALSE, message = e$message)
      })
    },
    args = list(input_path = input_path, output_path = output_path,
                func_body = func_body, pkgs = packages, helper_fns = helper_fns),
    timeout_sec = timeout
  )
  # The bridge file's existence is the success signal — the callr microservice returns NULL
  # (a subprocess cannot pass a value back), so never gate on result$success.
  if (file.exists(output_path)) {
    return(ov_qs_read(output_path))
  }
  msg <- if (!is.null(result$message)) result$message else "RSclient subprocess failed"
  message("[rsclient_isolated_exec] ", msg)
  return(list(success = FALSE, message = msg))
}

# Null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a

