##################################################
## R scripts for OmicsAnalyst
## Description: Related to linear modeling
## Author: Guangyan Zhou, guangyan.zhou@mail.mcgill.ca
###################################################

#' CovariateScatter.Anal
#' @param imgName image name
#' @param imgFormat image format
#' @param analysis.var variable of analysis
#' @param ref reference group
#' @param block block name
#' @param thresh threshold
#' @param contrast.cls contrast group
#' @export
CovariateScatter.Anal <- function(dataName,
                                  imgName="NA",
                                  imgFormat="png",
                                  analysis.var,
                                  ref = NULL,
                                  block = "NA",
                                  thresh=0.05,
                                  contrast.cls = "anova",pval.type="raw", keep=NULL){
print(pval.type)
  dataSet <- readDataset(dataName);

  rdtSet <- .get.rdt.set();
   msg.lm <- ""

  # get inputs
  if(!exists('adj.vec')){
    adj.bool = F;
    vars <- analysis.var;
    covariates.vec <- "NA" #for report generation purpose only
  }else{
    if(length(adj.vec) > 0){
      adj.bool = T;
      vars <- c(analysis.var, adj.vec)
      covariates.vec <- adj.vec;
      if(length(adj.vec) == 1){
        if(adj.vec == ""){
            adj.bool = F;
        }
      }
    }else{
      adj.bool = F;
      vars <- analysis.var;
      covariates.vec <- "NA"
    }
  }

  covariates <- rdtSet$dataSet$meta.info
  covariates <- droplevels(covariates)
  var.types <- rdtSet$dataSet[["meta.types"]]
  feature_table <- dataSet$data.proc;
  covariates <- covariates[which(rownames(covariates) %in% colnames(feature_table)),,drop=F]

  # process inputs
  thresh <- as.numeric(thresh)
  analysis.type <- unname(rdtSet$dataSet$meta.types[analysis.var]);

  # process metadata table (covariates)
   for(i in c(1:length(var.types))){ # ensure all columns are the right type
    if(var.types[i] == "disc"){
      if(!is.factor(covariates[,i])){
        covariates[,i] <- factor(covariates[,i])
      }
    } else {
      if("NA" %in% covariates[,i] | any(is.na(covariates[,i]))){
        valid <- !is.na(covariates[,i]) & covariates[,i] != "NA"
        covariates[valid, i] <- as.numeric(as.character(covariates[valid, i]))
      } else {
        covariates[,i] <- as.numeric(as.character(covariates[,i]))
      }
    }
  }
  #subset to samples contained in dataset
  covariates <- covariates[match(colnames(feature_table), rownames(covariates)),,drop=F]

  # Optional sample subset: when 'keep' (a set of sample IDs) is supplied, restrict
  # the analysis to those samples (feature-table columns / covariate rows) before fitting.
  if (!is.null(keep)){
    keep <- intersect(as.character(keep), colnames(feature_table));
    if (length(keep) < 2L){ AddMsg("Too few samples in the requested subset."); return(c(0, 0)); }
    feature_table <- feature_table[, keep, drop=F];
    covariates <- covariates[keep, , drop=F];
    covariates <- droplevels(covariates);
  }

  if (block != "NA"){
    if(rdtSet$dataSet$meta.types[block] == "cont"){
      AddMsg("Blocking factor can not be continuous data type.")
      return(c(-1,-1));
    }
    # recent update: remove check for unbalanced design. Limma can handle.
  }

  sig.num <- 0;

  # Isolate limma in subprocess
  params <- list(
      analysis.var = analysis.var,
      ref = ref,
      block = block,
      thresh = thresh,
      contrast.cls = contrast.cls,
      pval.type = pval.type,
      analysis.type = analysis.type,
      vars = vars,
      # Resolved HERE, in the parent. The block below runs in a callr subprocess, which
      # inherits NO options from this session — a getOption() call inside isolated_func
      # always returned the default, so the rank fallback was dead code and an FDR run with
      # no significant features persisted nothing at all. Ship the value through params,
      # which is the only channel that crosses the bridge.
      topn.fallback = getOption("ov.oa.sig.topn.fallback", 0L)
    )

    isolated_func <- function(input_data) {
      library(limma)
      library(dplyr)

      feature_table <- input_data$feature_table
      covariates <- input_data$covariates
      analysis.var <- input_data$params$analysis.var
      ref <- input_data$params$ref
      block <- input_data$params$block
      thresh <- input_data$params$thresh
      contrast.cls <- input_data$params$contrast.cls
      pval.type <- input_data$params$pval.type
      analysis.type <- input_data$params$analysis.type
      vars <- input_data$params$vars

      tryCatch({
        if (analysis.type == "disc") {
          grp.nms <- levels(factor(covariates[, analysis.var]))
          design <- model.matrix(formula(paste0("~ 0", paste0(" + ", vars, collapse = ""))), data = covariates)
          colnames(design)[1:length(grp.nms)] <- grp.nms
          myargs <- list()

          if (contrast.cls == "anova") {
            cntr.cls <- grp.nms[grp.nms != ref]
            myargs <- as.list(paste(cntr.cls, "-", ref, sep = ""))
          } else {
            myargs <- as.list(paste(contrast.cls, "-", ref, sep = ""))
          }
          myargs[["levels"]] <- design
          contrast.matrix <- do.call(input_data$contrasts, myargs)
          feature_table <- feature_table[, which(colnames(feature_table) %in% rownames(design))]

          if (block == "NA") {
            fit <- limma::lmFit(feature_table, design)
          } else {
            block.vec <- covariates[, block]
            corfit <- limma::duplicateCorrelation(feature_table, design, block = block.vec)
            fit <- limma::lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus)
          }
          fit2 <- limma::contrasts.fit(fit, contrast.matrix)
          fit2 <- limma::eBayes(fit2)
          rest <- limma::topTable(fit2, number = Inf)

          # Non-adjusted results
          design_noadj <- model.matrix(formula(paste0("~ 0 + ", analysis.var)), data = covariates)
          colnames(design_noadj)[1:length(grp.nms)] <- grp.nms
          myargs_noadj <- myargs
          myargs_noadj[["levels"]] <- design_noadj
          contrast.matrix_noadj <- do.call(input_data$contrasts, myargs_noadj)
          fit_noadj <- limma::lmFit(feature_table, design_noadj)
          fit_noadj <- limma::contrasts.fit(fit_noadj, contrast.matrix_noadj)
          fit_noadj <- limma::eBayes(fit_noadj)
          res.noadj <- limma::topTable(fit_noadj, number = Inf)

        } else {
          covariates[, analysis.var] <- as.numeric(covariates[, analysis.var])
          design <- model.matrix(formula(paste0("~", paste0(" + ", vars, collapse = ""))), data = covariates)
          feature_table <- feature_table[, which(colnames(feature_table) %in% rownames(design))]

          if (block == "NA") {
            fit <- limma::lmFit(feature_table, design)
          } else {
            block.vec <- covariates[, block]
            corfit <- limma::duplicateCorrelation(feature_table, design, block = block.vec)
            fit <- limma::lmFit(feature_table, design, block = block.vec, correlation = corfit$consensus)
          }
          fit <- limma::eBayes(fit)
          rest <- limma::topTable(fit, number = Inf, coef = analysis.var)
          colnames(rest)[1] <- analysis.var

          # Non-adjusted results
          design_noadj <- model.matrix(formula(paste0("~", analysis.var)), data = covariates)
          fit_noadj <- limma::eBayes(limma::lmFit(feature_table, design_noadj))
          res.noadj <- limma::topTable(fit_noadj, number = Inf)
        }

        # Order by p-value
        ord.inx <- order(rest[, "P.Value"], decreasing = FALSE)
        rest <- rest[ord.inx, , drop = FALSE]
        if (analysis.type != "disc") {
          colnames(rest)[1] <- "coefficient"
        }
        rest$ids <- rownames(rest)

        # Create both.mat for visualization (adjusted vs non-adjusted)
        adj.mat <- rest[, c("P.Value", "adj.P.Val")]
        noadj.mat <- res.noadj[, c("P.Value", "adj.P.Val")]
        colnames(adj.mat) <- c("pval.adj", "fdr.adj")
        colnames(noadj.mat) <- c("pval.no", "fdr.no")
        both.mat <- merge(adj.mat, noadj.mat, by = "row.names")
        both.mat$pval.adj <- -log10(both.mat$pval.adj)
        both.mat$fdr.adj <- -log10(both.mat$fdr.adj)
        both.mat$pval.no <- -log10(both.mat$pval.no)
        both.mat$fdr.no <- -log10(both.mat$fdr.no)
        rownames(both.mat) <- both.mat[, 1]
        both.mat <- both.mat[rownames(rest), ]

        # Calculate significance
        p.value <- rest[, "P.Value"]
        fdr.p <- rest[, "adj.P.Val"]
        names(p.value) <- names(fdr.p) <- rownames(rest)

        if (pval.type == "fdr") {
          inx.imp <- fdr.p <= thresh
        } else {
          inx.imp <- p.value <= thresh
        }
        inx.imp <- ifelse(is.na(inx.imp), FALSE, inx.imp)
        sig.num <- sum(inx.imp)

        # Rank fallback. When nothing clears the threshold, the caller (see
        # ov.oa.sig.topn.fallback) may ask for the top-N features by RAW p-value rank
        # instead, so downstream steps receive a feature set rather than nothing: the
        # outer function returns c(0,0) on sig.num == 0, which leaves sig.mat unset and
        # no result CSV written. Opt-in by option, so with the option unset the
        # behaviour is bit-for-bit what it was and the manual page is unaffected.
        sig.fallback <- FALSE
        fb <- input_data$params$topn.fallback
        if (is.null(fb)) fb <- 0L
        if (sig.num == 0 && is.numeric(fb) && fb >= 1 && length(p.value) > 0) {
          ord  <- order(p.value, na.last = NA)
          take <- utils::head(ord, min(as.integer(fb), length(ord)))
          if (length(take) > 0) {
            inx.imp <- rep(FALSE, length(p.value))
            inx.imp[take] <- TRUE
            sig.num <- length(take)
            sig.fallback <- TRUE   # returned below; this runs in a subprocess, so a
                                   # globalenv flag would never reach the caller.
          }
        }

        # Build sig.mat
        if (sig.num > 0) {
          sig.mat <- rest[inx.imp, ]
          sig.mat[, -ncol(sig.mat)] <- sapply(sig.mat[, -ncol(sig.mat)], function(x) signif(x, 5))
          rownames(sig.mat) <- make.names(rownames(rest)[inx.imp])
        } else {
          sig.mat <- NULL
        }

        gc(verbose = FALSE, full = TRUE)

        return(list(
          rest = rest,
          sig.mat = sig.mat,
          sig.num = sig.num,
          design = design,
          both.mat = both.mat,
          p.value = p.value,
          inx.imp = inx.imp,
          sig.fallback = sig.fallback,
          analysis.type = analysis.type
        ))
      }, error = function(e) {
        stop(paste("Covariate analysis failed:", e$message))
      })
    }

    limma_result <- tryCatch({
      rsclient_isolated_exec(
        func_body = isolated_func,
        input_data = list(
          feature_table = feature_table,
          covariates = covariates,
          params = params,
          contrasts = ContrastsForGroups   # the subprocess has none of this package's functions
        ),
        packages = c("limma", "dplyr", "qs2"),
        timeout = 300,
        output_type = "qs"
      )
    }, error = function(e) {
      AddErrMsg(paste("Covariate analysis failed:", e$message))
      return(0)
    })
    if (is.list(limma_result) && isFALSE(limma_result$success)) { AddErrMsg(limma_result$message); return(c(0, 0)) }

    if (is.numeric(limma_result) && limma_result == 0) {
      return(c(0, 0))
    }

    # Unpack results
    rest <- limma_result$rest
    sig.mat <- limma_result$sig.mat
    sig.num <- limma_result$sig.num
    design <- limma_result$design
    both.mat <- limma_result$both.mat
    p.value <- limma_result$p.value
    inx.imp <- limma_result$inx.imp
    # TRUE when the features below were picked by raw-p RANK because none cleared the
    # FDR threshold. The caller reads this to label them honestly.
    assign(".ov.sig.fallback.fired", isTRUE(limma_result$sig.fallback),
           envir = globalenv())
    analysis.type <- limma_result$analysis.type
    res.noadj <- NULL  # not needed, both.mat already computed
  

  if(sig.num == 0){
    return(c(0, 0));
  }

  AddMsg(paste(c("A total of", sig.num, "significant features were found."), collapse=" "));

  both.mat$label <- label_or_id(rownames(both.mat), dataSet$enrich_ids);
  rest$label <- label_or_id(rest$ids, dataSet$enrich_ids);
  sig.mat$label <-  label_or_id(sig.mat$ids, dataSet$enrich_ids);
  rownames(sig.mat) <- sig.mat$ids;
  dataSet$sig.mat <- sig.mat
  if(sig.num> 0){
    res <- 1;
    fileName <- paste0("covariate_result_",sub("^(.*)[.].*", "\\1", dataSet$name), ".csv")
    fast.write.csv(rest,file=fileName);
    cov<-list (
      sig.num = sig.num,
      sig.nm = fileName,
      raw.thresh = thresh,
      thresh = -log10(thresh), # only used for plot threshold line
      p.value = p.value,
      p.value.no = both.mat$pval.no,
      p.log = -log10(p.value),
      inx.imp = inx.imp,
      sig.mat = sig.mat,
      pval.type = pval.type
    );
  }else{
    res <- 0;
    cov<-list (
      sig.num = sig.num,
      raw.thresh = thresh,
      thresh = -log10(thresh), # only used for plot threshold line
      p.value = p.value,
      p.value.no = both.mat$pval.no,
      p.log = -log10(p.value),
      inx.imp = inx.imp,
      pval.type = pval.type
    );
  }

  dataSet$design <- design;
  dataSet$contrast.type <- analysis.type;
  dataSet$comp.res <- rest;
  dataSet$de.method <- "limma"
  dataSet$comp.type <- "default"

  dataSet$pval <- thresh;
  dataSet$fc.val <- 1;
  dataSet$analysis.var <- analysis.var;
  dataSet$de.adj <- covariates.vec;

  # for detail table
  dataSet$analSet$cov <- cov;
  # for plotting adjp vs p
  dataSet$analSet$cov.mat <- both.mat;
  both.list <- lapply(both.mat, function(x){unname(as.list(x))})

  both.list$thresh <- thresh;
   both.list$pvalType <- pval.type;
  jsonNm <- gsub(paste0(".", imgFormat), ".json", imgName);
  jsonObj <- rjson::toJSON(both.list);
  sink(jsonNm);
  cat(jsonObj);
  sink();

  nonSig <- nrow(dataSet$comp.res) - sig.num;

  fast.write.csv(rest, file=paste0(dataName, "_data/", "comp_res.csv"))

  # IMPORTANT: RegisterData MUST be called BEFORE ExportCovSigArrow
  # because ExportCovSigArrow reads dataSet$analSet$cov$sig.mat from disk
  RegisterData(dataSet)

  # Export to Arrow for Java DataTable zero-copy access
  tryCatch({
    ExportCovSigArrow(dataName)
  }, error = function(e) {
    warning(paste("CovSig Arrow export failed:", e$message))
  })

  return(c(sig.num, nonSig));
}

# Define function to invert named vector
invert_named_vector <- function(input_named_vec) {
  # Get names and values of input named vector
  input_names <- names(input_named_vec)
  input_values <- unname(input_named_vec)
  
  # Invert the named vector
  output_named_vec <- setNames(input_names, input_values)
  
  # Return output named vector
  return(output_named_vec)
}

# Map feature ids to their annotation labels, defaulting to the raw id when a feature
# has no annotation (the lookup returns NA / empty) — so loadings / DE / correlation
# tables and plots show the feature id instead of "NA".
label_or_id <- function(ids, enrich_map) {
  ids <- as.character(ids)
  lbl <- invert_named_vector(enrich_map)[ids]
  bad <- is.na(lbl) | !nzchar(lbl)
  lbl[bad] <- ids[bad]
  unname(lbl)
}


PlotCovariateMap <- function(dataName, theme="default", imgName="NA", format="png", dpi=150){
 
  dataSet <- readDataset(dataName);
  both.mat <- dataSet$cov.mat
  both.mat <- both.mat[order(-both.mat[,"pval.adj"]),]
  logp_val <- dataSet$cov$thresh
  load_ggplot();
  library(ggrepel);
  topFeature <- 5;
  if(nrow(both.mat) < topFeature){
    topFeature <- nrow(both.mat);
  }

  if(theme == "default"){
    p <- ggplot(both.mat, mapping = aes(x = pval.no, y = pval.adj, label = Row.names)) +
      geom_rect(mapping = aes(xmin = logp_val, xmax = Inf, 
                              ymin = logp_val, ymax = Inf),
                fill = "#6699CC") +
      geom_rect(mapping = aes(xmin = -Inf, xmax = logp_val, 
                              ymin = -Inf, ymax = logp_val),
                fill = "grey") +
      geom_rect(mapping = aes(xmin = logp_val, xmax = Inf, 
                              ymin = -Inf, ymax = logp_val),
                fill = "#E2808A") +
      geom_rect(mapping = aes(xmin = -Inf, xmax = logp_val, 
                              ymin = logp_val, ymax = Inf),
                fill = "#94C973") +
      guides(size="none") +
      #annotate("text", x = 0.8, y = 0, label = "Never significant", size = 3) +
      #annotate("text", x = 2, y = 0, label = "Significant without adjustment", size = 3) +
      #annotate("text", x = 0.4, y = 1.5, label = "Significant with adjustment", size = 3) +
      #annotate("text", x = 2.25, y = 1.5, label = "Always significant", size = 3) +
      geom_point(aes(size=pval.adj), alpha=0.5) +
      geom_abline(slope=1, intercept = 0, linetype="dashed", color = "red", size = 1) +
      xlab("-log10(P-value): no covariate adjustment") +
      ylab("-log10(P-value): adjusted") +
      geom_text_repel(data = both.mat[c(1:topFeature),], 
                  aes(x=pval.no,y=pval.adj,label=Row.names)) +
      theme_bw();
  }else{
    p <- ggplot(both.mat, mapping = aes(x = pval.no, y = pval.adj, label = Row.names)) +
      guides(size="none") +
      geom_point(aes(size=pval.adj), alpha=0.5) +
      geom_abline(slope=1, intercept = 0, linetype="dashed", color = "red", size = 1) +
      geom_vline(xintercept = logp_val) +
      geom_hline(yintercept = logp_val) +
      xlab("-log10(P-value): no covariate adjustment") +
      ylab("-log10(P-value): adjusted") +
      geom_text_repel(data = both.mat[c(1:topFeature),], 
                  aes(x=pval.no,y=pval.adj,label=Row.names))
  }
  
  dataSet$covAdj <- imgName;

  width <- 8;
  height <- 8.18;
  Cairo::Cairo(file = imgName, unit="in", dpi=dpi, width=width, height=height, type=format, bg="white");
  print(p)
  dev.off()
  
  return(RegisterData(dataSet));
}

#'Plot compound summary for multi-linear regression tool
#'@param cmpdNm Input the name of the compound to plot
#'@param format Input the format of the image to create
#'@param dpi Input the dpi of the image to create
#'@param width Input the width of the image to create
#'@param meta Input the metadata to visualize
#'@param version version
#'@author Jessica Ewald\email{jessica.ewald@mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
PlotMultiFacCmpdSummary <- function(dataName, imgName, name, id, meta, meta2 = NA, densityBool = F, version, format = "png", dpi = 150, plotType = "violin") {
   print(dataName)
  rdtSet <- .get.rdt.set()

  # Set the dataset based on dataName

    dataSet <- readDataset(dataName)
    dat <- dataSet$data.proc


  if (.on.public.web) {
    load_ggplot()
  }

  w <- 7.5
  
  meta.info <- rdtSet$dataSet$meta.info
  print(meta.info)

  # Result-view robustness: the loadings detail view may hand a placeholder dataName
  # ("Data"/"Dataset") or a layer whose sample columns no longer align with meta.info
  # (the per-run Java dataset list is not fully restored in the _runN result session),
  # which made this look-up empty -> "Meta information could not be found ...". A loading
  # feature `id` belongs to a specific omics layer, so re-resolve `dat` to the ACTIVE
  # dataset that actually contains `id` and whose samples match the metadata.
  if (!(id %in% rownames(dat)) ||
      length(which(rownames(meta.info) %in% colnames(dat))) == 0) {
    act <- tryCatch(names(mdata.all)[mdata.all == 1], error = function(e) character(0))
    for (nm in act) {
      d2 <- tryCatch(readDataset(nm)$data.proc, error = function(e) NULL)
      if (!is.null(d2) && (id %in% rownames(d2)) &&
          any(rownames(meta.info) %in% colnames(d2))) { dat <- d2; break }
    }
  }

  # Select the primary metadata
  sel.cls <- meta.info[which(rownames(meta.info) %in% colnames(dat)), meta]
  
  # Fix potential issues with empty or misaligned data
  if (length(sel.cls) == 0) {
    AddErrMsg("Meta information could not be found for the selected columns."); return(0);
  }

  cls.type <- unname(rdtSet$dataSet$meta.types[meta])

  if(is.null(cls.type)){
    cls.type <- "disc";
  }
  xlab = meta
  h <- 6
  imgName <- paste(imgName, "dpi", dpi, ".", format, sep = "")
  
  inx <- which(rownames(dat) == id)
  
  if (length(inx) == 0) {
    AddErrMsg("ID not found in the dataset."); return(0);
  }

  sel.cls2 <- meta.info[which(rownames(meta.info) %in% colnames(dat)), meta2]

  if (!is.na(meta2) && meta2 != "" && meta2 != "NA" && length(sel.cls2) != 0) {
    cls.type2 <- unname(rdtSet$dataSet$meta.types[meta2])
    
    # Prepare the data frame based on meta and meta2
    df.norm <- data.frame(value = as.vector(t(dat)[, inx]), 
                          meta_val = if (cls.type == "cont") as.numeric(as.character(sel.cls)) else sel.cls,
                          meta2_val = if (cls.type2 == "cont") as.numeric(as.character(sel.cls2)) else sel.cls2)
    
    # Check if any NA values are introduced
    if (any(is.na(df.norm))) {
      warning("NA values were introduced in the data. Check the conversion of metadata types.")
    }

    # Get color schema for both meta and meta2
    col <- unique(GetColorSchema(sel.cls))
    col2 <- unique(GetColorSchema(sel.cls2))

    Cairo::Cairo(file = imgName, unit = "in", dpi = dpi, width = w, height = h, type = format, bg = "white")
    
    if (cls.type == "disc" && cls.type2 == "disc") {
      # Both meta and meta2 are discrete
      p <- ggplot2::ggplot(df.norm, aes(x = meta_val, y = value, fill = meta2_val));
       # Add either boxplot or violin plot based on plotType argument
      if (plotType == "boxplot") {
        p <- p + geom_boxplot(outlier.shape = NA, outlier.colour = NA)
      } else if (plotType == "violin") {
        p <- p + geom_violin(trim = FALSE)
      }

       p <- p+theme_bw() + geom_jitter(size = 1) +
        scale_fill_manual(values = col2) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        labs(fill = meta2) +
        ggtitle(name) +
        theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
        ylab("Abundance") + xlab(paste(meta, "vs", meta2)) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))

    } else if (cls.type == "cont" && cls.type2 == "cont") {
      # Both meta and meta2 are continuous
      p <- ggplot2::ggplot(df.norm, aes(x = meta_val, y = value, color = meta2_val)) +
        geom_point(size = 2) + theme_bw() + geom_smooth(method = lm, se = TRUE) +
        scale_color_gradient(low = "lightblue", high = "darkblue") +
        labs(color = meta2) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        ggtitle(name) + theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
        ylab("Abundance") + xlab(paste(meta, "vs", meta2)) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))

    } else if (cls.type == "disc" && cls.type2 == "cont") {
        p <- ggplot2::ggplot(df.norm, aes(x = meta_val, y = value, fill = meta_val))  # Fill violin/boxplot with metadata colors

        # Add either boxplot or violin plot based on plotType argument
        if (plotType == "boxplot") {
          p <- p + geom_boxplot(outlier.shape = NA, outlier.colour = NA)  # Boxplot with fill colors from metadata
        } else if (plotType == "violin") {
          p <- p + geom_violin(trim = FALSE)  # Violin plot with fill colors from metadata
        }

        p <- p + theme_bw() +
          geom_jitter(aes(color = meta2_val), size = 2) +  # Jitter points colored by continuous metadata, grey to black
          scale_color_gradient(low = "grey", high = "black") +  # Grey to black gradient for jitter points
          scale_fill_manual(values = col) +  # Fill the violin/boxplot with metadata colors
          labs(color = meta2, fill = meta) +  # Labels for color and fill
          theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
          ggtitle(name) + theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
          ylab("Abundance") + xlab(meta) +
          theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
          theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))



    } else if (cls.type == "cont" && cls.type2 == "disc") {
      # meta is continuous, meta2 is discrete -> Line plot colored by meta2
      p <- ggplot2::ggplot(df.norm, aes(x = meta_val, y = value)) +
        geom_point(aes(color = meta2_val), size = 2) + theme_bw() +
        geom_smooth(method = lm, se = TRUE, color = "black") +
        scale_color_manual(values = col2) +
        labs(color = meta2) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        ggtitle(name) + theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
        ylab("Abundance") + xlab(meta) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))
    }

  } else {
    # Original approach (when meta2 is not provided)
    df.norm <- data.frame(value = as.vector(t(dat)[, inx]), 
                          name = if (cls.type == "cont") as.numeric(as.character(sel.cls)) else sel.cls)
    
    col <- unique(GetColorSchema(sel.cls))

    Cairo::Cairo(file = imgName, unit = "in", dpi = dpi, width = w, height = h, type = format, bg = "white")

    if (cls.type == "disc") {
      p <- ggplot2::ggplot(df.norm, aes(x = name, y = value, fill = name));
      # Add either boxplot or violin plot based on plotType argument
      if (plotType == "boxplot") {
        p <- p + geom_boxplot(outlier.shape = NA, outlier.colour = NA)
      } else if (plotType == "violin") {
        p <- p + geom_violin(trim = FALSE)
      } 
      p <- p + theme_bw() + geom_jitter(size = 1) +
        scale_fill_manual(values = col) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
        ggtitle(name) +
        theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
        ylab("Abundance") + xlab(meta) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))

    } else {
      p <- ggplot2::ggplot(df.norm, aes(x = name, y = value)) +
        geom_point(size = 2) + theme_bw() + geom_smooth(method = lm, se = TRUE, linewidth = 1) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1)) + guides(size = "none") +
        ggtitle(name) + theme(plot.title = element_text(size = 11, hjust = 0.5, face = "bold")) +
        ylab("Abundance") + xlab(meta) +
        theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
        theme(plot.margin = margin(t = 0.15, r = 0.25, b = 0.15, l = 0.25, "cm"), axis.text = element_text(size = 10))
    }
  }

  print(p)
  dev.off()

  if (.on.public.web) {
    return(imgName)
  } else {
    return(.set.rdt.set(rdtSet))
  }
}




SetSelectedMetaInfo <- function(dataName="", meta0, meta1, block1){
 
  rdtSet <- .get.rdt.set()
  meta.info <- rdtSet$dataSet$meta.info
  if(meta0 == "NA"){
    return(0)
  }else{
    rmidx <- which(meta.info[, meta0]=="NA" | is.na(meta.info[, meta0]))
    if(meta1 != "NA"){
      rmidx <- c(rmidx,which(meta.info[, meta1]=="NA") | is.na(meta.info[, meta1]))
    }
    if(length(rmidx)>0){
      meta <- meta.info[-rmidx,]
      for(col in 1:ncol(meta)){
        meta[,col]<- droplevels(meta[,col])
      }
      rdtSet$analSet$rmidx <- rmidx;
    }else{
      meta <- meta.info
    }
    cls <- meta[, meta0];
    if(block1 != "NA"){
      block <- meta[, block1];
    }
    if(meta1 != "NA"){
      cls <- interaction(meta[, c(meta0, meta1)], sep = "_", lex.order = TRUE);
    }
    
    if(length(levels(cls))>length(unique(cls))){
      cls <- droplevels(cls)
    }
    rdtSet$analSet$combFac <- cls;
    rdtSet$analSet$combFacdf <- meta;
     .set.rdt.set(rdtSet)
    return(levels(cls))
  }
}
 

CombineFacScatter.Anal <- function(dataName="", 
                                   imgName="NA", 
                                   format="png", 
                                   meta0="NA",
                                   meta1="NA",
                                   anal.type = "ref",
                                   par1 = NULL, par2 = NULL, 
                                   nested.opt = "intonly",
                                   block = "NA", 
                                   thresh=0.05,
                                   pval.type="fdr"){
  
  current.msg <<- "";
  msg.lm <- ""
  rdtSet <- .get.rdt.set();
  dataSet <- prepareContrast(dataName,meta0,meta1,anal.type ,par1,par2,nested.opt);
  
  if(!is.list(rdtSet)){
    return(-1);
  }
  design <- dataSet$analSet$design;
  
  contrast.matrix <- dataSet$analSet$contrast.matrix;
  feature_table <- dataSet$data.proc;
  if(length(rdtSet$analSet$rmidx)>0){
    data.norm <- feature_table[,-dataSet$rmidx]
  }else{
    data.norm <- feature_table
  }
  
  
  if (block=="NA") {
    fit <- lmFit(data.norm, design)
  } else {
    block.vec <-  dataSet$analSet$combFacdf[,block];
    corfit <- duplicateCorrelation(data.norm, design, block = block.vec)
    fit <- lmFit(data.norm, design, block = block.vec, correlation = corfit$consensus)
  }
  
  if (!is.fullrank(design)) {
    AddErrMsg("This metadata combination is not full rank! Please use other combination.");
    return(-1)
  }
  
  df.residual <- fit$df.residual
  if (all(df.residual == 0)) {
    AddErrMsg("All residuals equal 0. There is not enough replicates in each group (no residual degrees of freedom)!");
    return(-1);
  }
  fit2 <- contrasts.fit(fit, contrast.matrix);
  fit2 <- eBayes(fit2, trend=F, robust=F);
  rest <- topTable(fit2, number = Inf, adjust.method = "fdr");
  # Strip the "ID" column newer limma topTable prepends when rownames(fit)
  # is non-null — otherwise the col-name massaging below treats the ID
  # column as if it were a logFC column and downstream math crashes with
  # "non-numeric-alike variable(s) in data frame: ID".
  if (!is.null(rest$ID)) { rownames(rest) <- rest$ID; rest$ID <- NULL; }

  colnames(rest)= gsub("\\X.","",colnames(rest))
  colnames(rest) <- gsub("\\.\\.\\.", "-", colnames(rest))
  colnames(rest) <- gsub("\\.$", "-", colnames(rest))
  
  fit <- lmFit(data.norm,  dataSet$analSet$design.noadj)
  fit <- contrasts.fit(fit, dataSet$analSet$contrast.matrix.noadj);
  fit <- eBayes(fit);
  res.noadj <- topTable(fit, number = Inf);
  
  # make visualization
  adj.mat <-   rest[, c("P.Value", "adj.P.Val")]
  noadj.mat <-  res.noadj[, c("P.Value", "adj.P.Val")]
  colnames(adj.mat) <- c("pval.adj", "fdr.adj")
  colnames(noadj.mat) <- c("pval.no", "fdr.no")
    
  both.mat <- merge(adj.mat, noadj.mat, by = "row.names")
  both.mat$pval.adj <- -log10(both.mat$pval.adj)
  both.mat$fdr.adj <- -log10(both.mat$fdr.adj)
  both.mat$pval.no <- -log10(both.mat$pval.no)
  both.mat$fdr.no <- -log10(both.mat$fdr.no)
  both.mat$label <- label_or_id(rownames(both.mat), dataSet$enrich_ids);  
  

  # make plot
  if( "F" %in% colnames(rest)){
    fstat <- rest[, "F"];
  }else{
    fstat <- rest[, "t"];
  }    
  
  p.value <- rest[,"P.Value"];
  fdr.p <- rest[,"adj.P.Val"];
  names(fstat) <- names(p.value) <- names(fdr.p) <- colnames(dataSet$data.proc);
  rest$ids <- rownames(rest);
 
  # sort and save a copy;
  my.ord.inx <- order(p.value, decreasing = FALSE);
  rest <-  rest[my.ord.inx,,drop=F];
 
  ov_qs_save(rest, file = "combine_factors_result.qs");
  
  # note the plot is always on raw scale for visualization purpose
  if(pval.type=="fdr"){
    inx.imp <- fdr.p <= thresh;
    # locate the cutoff on the sorted raw p value
    raw.thresh <- mean(c(p.value[sum(inx.imp)], p.value[sum(inx.imp)+1]),na.rm = T);
  }else{ # raw p value
    inx.imp <- p.value <= thresh;
    raw.thresh <- thresh;
  }
  inx.imp <- ifelse(is.na(inx.imp), FALSE, inx.imp);
  sig.num <- length(which(inx.imp == TRUE));
 
  if(sig.num > 0){ 
    sig.p <- p.value[inx.imp];
    sig.mat <- rest[inx.imp,];
    sig.mat[,-ncol(sig.mat)] <- sapply(sig.mat[,-ncol(sig.mat)], function(x) signif(x, 5));
    rownames(sig.mat) <- rownames(rest)[inx.imp]
    # order the result simultaneously
    #ord.inx <- order(sig.p, decreasing = FALSE);
    #sig.mat <- sig.mat[ord.inx,,drop=F];
  }else{
    # just top 10
    return(c(0, 0));
  }
 
  AddMsg(paste(c("A total of", sum(inx.imp), "significant features were found."), collapse=" "));
  rownames(both.mat) = both.mat[,1]
  both.mat <- both.mat[rownames(rest),];
 
  
  rest$label <- label_or_id(rest$ids, dataSet$enrich_ids);
  sig.mat$label <-  label_or_id(sig.mat$ids, dataSet$enrich_ids);
  rownames(sig.mat) <- sig.mat$ids;
  dataSet$sig.mat <- sig.mat


  if(sig.num> 0){
    res <- 1;
    fileName <- paste0("covariate_result_",sub("^(.*)[.].*", "\\1", dataSet$name), ".csv")
    fast.write.csv(rest,file=fileName);
    cov<-list (
      pval.type=pval.type,
      sig.num = sig.num,
      sig.nm = fileName,
      p.thresh = thresh,
      raw.thresh = raw.thresh,
      thresh = -log10(raw.thresh), # only used for plot threshold line
      p.value = p.value,
      p.value.no = both.mat$pval.no,
      p.log = -log10(p.value),
      inx.imp = inx.imp,
      sig.mat = sig.mat,
      primary.var = meta0,
      second.var = meta1,
      block = block
    );
  }else{
    res <- 0;
    cov<-list (
      pval.type = pval.type,
      sig.num = sig.num,
      raw.thresh = raw.thresh,
      thresh = -log10(raw.thresh), # only used for plot threshold line
      p.value = p.value,
      p.value.no = both.mat$pval.no,
      p.log = -log10(p.value),
      inx.imp = inx.imp,
      primary.var = meta0,
      second.var = meta1,
      block = block
    );
  }
  dataSet$design <- design;
  dataSet$comp.res <- rest;
  dataSet$de.method <- "limma"
  dataSet$comp.type <- anal.type
  dataSet$comp.mode <- "nest"
  dataSet$fit.obj <- fit;
  
  dataSet$pval <- thresh;
  dataSet$fc.val <- 1;
  dataSet$analysis.var <- meta0;
  
   
  # for detail table
  dataSet$analSet$cov <- cov; 
  # for plotting adjp vs p
  dataSet$analSet$cov.mat <- both.mat; 
  
  both.list <- apply(both.mat, 2, function(x){unname(as.list(x))})
  both.list$thresh <- thresh;
  
  jsonNm <- gsub(paste0(".", format), ".json", imgName);
  jsonObj <- rjson::toJSON(both.list);
  sink(jsonNm);
  cat(jsonObj);
  sink();
  
  nonSig <- nrow(dataSet$comp.res) - sig.num;
  
  comp_res_path <- paste0(dataName, "_data/", "comp_res.csv");
  fast.write.csv(rest, file=paste0(dataName, "_data/", "comp_res.csv"))

  # IMPORTANT: RegisterData MUST be called BEFORE ExportCovSigArrow
  # because ExportCovSigArrow reads dataSet$analSet$cov$sig.mat from disk
  RegisterData(dataSet)

  # Export to Arrow for Java DataTable zero-copy access
  tryCatch({
    ExportCovSigArrow(dataName)
  }, error = function(e) {
    warning(paste("CovSig Arrow export failed:", e$message))
  })

  return(c(sig.num, nonSig));
}


prepareContrast <-function(dataName,meta0="NA",meta1="NA",anal.type = "ref", par1 = NULL, par2 = NULL, nested.opt = "intonly"){
  library(limma)
  library(dplyr)
 
  dataSet <- readDataset(dataName);
 if(!exists('adj.vec')){
    adj.bool = F;
    adj.vec= "NA"
  }else{
    if(length(adj.vec) > 0){
      adj.bool = T;
      cov.vec <- adj.vec;
    }else{    
      adj.vec= "NA"
      adj.bool = F; 
    }
  }
   
  rdtSet <- .get.rdt.set();

  if(!is.factor(rdtSet$analSet$combFac)){
    rdtSet$analSet$combFac <- factor(rdtSet$analSet$combFac)
  }

  cat(meta0,meta1,anal.type, par1, par2, nested.opt, "\n")
  set.seed(1337);
  myargs <- list();
  cls <- rdtSet$analSet$combFac;
  clsdf =  rdtSet$analSet$combFacdf;
  rdtSet$analSet$comp.type <- rdtSet$analSet$comp.type <- anal.type;
  grp.nms <- levels(cls); 
   
  if (anal.type == "inter") { 
    if(rdtSet$dataSet$meta.types[meta1]=="disc"){
      formula <- paste("~ ", meta0, "*", meta1)
    }else{
      clsdf[,meta1] = as.numeric( clsdf[,meta1])
      formula <- as.formula(paste("~ 0+", meta0, "+",meta0, ":" ,meta1 ))
    }
    formula.noadj <- as.formula(formula)
    if(adj.bool){
      formula <- as.formula(paste(formula," + ",cov.vec))
      design <- model.matrix(formula, data = clsdf)
      design.noadj <- model.matrix(formula.noadj, data = clsdf)
    }else{
      design <- design.noadj <- model.matrix(formula.noadj, data = clsdf);  
    }
    colnames(design) <- make.names(colnames(design)); 
    colnames(design.noadj) <- make.names(colnames(design.noadj)); 
  }else{
    design.noadj <-   model.matrix(~ 0 + cls)
    colnames(design.noadj) <- levels(cls); 
    if(adj.bool){
      design <- model.matrix(~ 0 + cls + clsdf[,cov.vec])
      colnames(design)[1:length(levels(cls))] <- levels(cls)
      colnames(design)[(length(levels(cls))+1):ncol(design)]  <- make.names(colnames(design)[(length(levels(cls))+1):ncol(design)]); 
    }else{
      
      design <-  design.noadj
    } 
  }
   
  if(rdtSet$dataSet$meta.types[meta0]=="cont" |  any(grepl("(^[0-9]+).*", grp.nms))){
    if(grepl( "vs",par1)){
      par1 <- strsplit(par1, " vs. ")[[1]]
      par1 <- paste0(analysisVar,"_",par1[1]," vs. ",analysisVar,"_",par1[2])
    }else{
      par1<- paste0(analysisVar,"_",par1)
    }
    if(par2 != "NA"){
      if(grepl( "vs",par2)){
        par2 <- strsplit(par2, " vs. ")[[1]]
        par2 <- paste0(analysisVar,"_",par2[1]," vs. ",analysisVar,"_",par2[2])
      }else{
        par2<- paste0(analysisVar,"_",par2)
      }
    }
    
    if(any(grepl("(^[0-9]+).*",  colnames(design)))){
      colnames(design) = as.character(sapply( colnames(design),function(x) paste0(analysisVar,"_",x)))
      colnames(design.noadj) = as.character(sapply( colnames(design.noadj),function(x) paste0(analysisVar,"_",x)))
    }
    grp.nms <- paste0(analysisVar,"_",grp.nms)
    
  }
  dataSet$analSet$design <- design
  dataSet$analSet$design.noadj <- design.noadj
  dataSet$analSet$par1 <- par1
  
  if (anal.type == "inter") {
    kpidx <-  grepl(meta0,colnames(design)) |(grepl(meta1,colnames(design)) & meta1!="NA")
    myargs <- as.list(colnames(design)[kpidx])  
    #filename <- paste("combine_factors_interaction", meta0,"_",meta1, sep = "");
  }else if (anal.type == "custom") {
    grp.nms <- strsplit(par1, " vs. ")[[1]]
    myargs[[1]] <- paste(grp.nms, collapse = "-")
    dataSet$analSet$grp.nms <- grp.nms;
    #filename <- paste("combine_factors_", paste(grp.nms, collapse = "_vs_"), sep = "")
    dataSet$analSet$contrast <- paste(grp.nms, collapse = "_vs_");
  } else if (anal.type == "ref") {
    ref <- par1;
    cntr.cls <- grp.nms[grp.nms != ref]
    myargs <- as.list(paste(cntr.cls, "-", ref, sep = ""));
    dataSet$analSet$ref <- ref; 
    #filename <- paste("combine_factors_reference_", ref, sep = "");
  } else if (anal.type == "nested") {
    grp.nms1 <- strsplit(par1, " vs. ")[[1]]
    grp.nms2 <- strsplit(par2, " vs. ")[[1]]
    if (all(grp.nms1 == grp.nms2)) {
      current.msg <<- "The two nested groups are the same. Please choose two different groups."
      return(0)
    }
    grp.nms <- unique(c(grp.nms1, grp.nms2))
    if (nested.opt) {
      dataSet$analSet$nested.int.opt <- "True";
      myargs[[1]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    } else {
      dataSet$analSet$nested.int.opt <- "False";
      myargs[[1]] <- paste(grp.nms1, collapse = "-")
      myargs[[2]] <- paste(grp.nms2, collapse = "-")
      myargs[[3]] <- paste("(", paste(grp.nms1, collapse = "-"), ")-(", paste(grp.nms2, collapse = "-"), ")", sep = "")
    }
    dataSet$analSet$contrast <- paste(paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
    #filename <- paste("combine_factors_nested_", paste(paste(grp.nms1, collapse = "_vs_"), "_", paste(grp.nms2, collapse = "_vs_"), sep = ""), sep = "")
  } else {
    print(paste("Not supported: ", anal.type))
  }
  

  dataSet$analSet$contrast.type <- anal.type;
  myargs[["levels"]] <- design;
  contrast.matrix <- do.call(ContrastsForGroups, myargs);
  dataSet$analSet$contrast.matrix <- contrast.matrix;
  myargs[["levels"]] <- design.noadj;
  contrast.matrix.noadj <- do.call(ContrastsForGroups, myargs);
  dataSet$analSet$contrast.matrix.noadj <- contrast.matrix.noadj;
  dataSet$de.adj <-  adj.vec;

  .set.rdt.set(rdtSet)
  return(dataSet);
}