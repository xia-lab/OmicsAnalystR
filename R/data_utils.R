
# Reference libraries live in one shared directory when running inside the host
# app (which sets on.ov = TRUE); standalone use keeps the package-local layout.
.ov_lib_root <- function() {
  if (isTRUE(tryCatch(get("on.ov", envir = globalenv()), error = function(e) FALSE))) {
    # Reference data was consolidated into the shared <app>/resources/data. Resolve it
    # ABSOLUTELY from a loader-set anchor, because run dirs live in a separate storage volume
    # and R's physical ".." from there never reaches the app (readRDS "cannot open the
    # connection", Rserve error 127). Prefer this tool's loader .rscripts.dir, then the shared
    # global .ov.shared.rscripts.dir set by SharedRSession; fall back to the relative literal.
    shared <- tryCatch({
      rd <- get0(".rscripts.dir", envir = globalenv(), ifnotfound = NA_character_)
      if (length(rd) == 1 && !is.na(rd) && nzchar(rd)) {
        file.path(dirname(dirname(dirname(rd))), "resources", "data")
      } else {
        sd <- get0(".ov.shared.rscripts.dir", envir = globalenv(), ifnotfound = NA_character_)
        if (length(sd) == 1 && !is.na(sd) && nzchar(sd)) file.path(dirname(sd), "data") else NA_character_
      }
    }, error = function(e) NA_character_)
    if (!is.na(shared) && dir.exists(shared)) paste0(shared, "/") else "../../../../resources/data/"
  } else "../../data/"
}

##################################################
## R scripts for OmicsAnalyst
## Description: Data IO functions
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################

.get.rdt.set <- function(){
  # return(result.set);
  if(.on.public.web){
    return(ov_qs_read("rdt.set.qs"));
  }else{
    return(ov_qs_read("rdt.set.qs"));
  }
}

.set.rdt.set <- function(my.set){
  if(.on.public.web){ 
  ov_qs_save(my.set, file="rdt.set.qs");
}else{
  ov_qs_save(my.set, file="rdt.set.qs");
}
  return(1);
}

.init.sqlite.path <- function(){ 
if(file.exists("/data/sqlite/")){
    sqlite.path <<- "/data/sqlite/";  #vip server
  } else if(nzchar(Sys.getenv("OMICS_LIB_DIR", "")) && dir.exists(Sys.getenv("OMICS_LIB_DIR", "")) && any(file.info(list.files(Sys.getenv("OMICS_LIB_DIR", ""), pattern = "\\.sqlite$", full.names = TRUE))$size > 0, na.rm = TRUE)){
    sqlite.path <<- paste0(sub("/+$", "", Sys.getenv("OMICS_LIB_DIR", "")), "/");  # shared sqlite library directory
  } else if(file.exists("/home/glassfish/sqlite/")){
    sqlite.path <<- "/home/glassfish/sqlite/";  #public server
  }else if(file.exists("/Users/xialab/Dropbox/sqlite/")){
    sqlite.path <<- "/Users/xialab/Dropbox/sqlite/";  #xia local
  }else if(file.exists("/Users/jeffxia/Dropbox/sqlite/")){
    sqlite.path <<- "/Users/jeffxia/Dropbox/sqlite/";  #xia local 2
  }else if(file.exists("/home/zgy/sqlite")){
    sqlite.path <<- "/home/zgy/sqlite/";  #zzggyy local
  }else if(file.exists("/media/zzggyy/disk/")){
    sqlite.path <<- "/media/zzggyy/disk/sqlite/";  #zzggyy local
  } else if(file.exists("/Users/lzy/sqlite")){
    sqlite.path <<- "/Users/lzy/sqlite/";  #ly local
  }else {
    sqlite.path <<- "/Users/jessicaewald/sqlite/sqlite/"; #jess local
  }
}

#'Initialize resources for analysis
#'@description call this function before performing any analysis
#'@param onWeb whether the script is running in local or on web
#'@author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
Init.Data <- function(){ 
  
  try(RecordRCommand("Init.Data()"), silent = TRUE)
  if(!exists(".on.public.web")){
    .on.public.web <<- FALSE;
  }
  # to control parallel computing for some packages
  load_ggplot();
  Sys.setenv("OMP_NUM_THREADS" = 2); 
  Sys.setenv("OPENBLAS_NUM_THREADS" = 2);

  reductionSet <- list()
  reductionSet$taxlvl <- "Feature"
  reductionSet$clustVec <- "NA";
  partialToBeSaved <<- c("Rload.RData", "Rhistory.R")
  integOpts <<- c("mcia")
  dataSets <<- list();
  dataSet <- list(annotated=FALSE);
  dataSet$misc <- list();
  dataSet$de.method <- "NA";
  dataSet$idType <- "NA";
  
  anal.type <<- "multiomics";
  dataSet <<- dataSet;
  mdata.all <<- list(); 
  mmeta.all <<- list(); 
  msg.vec <<- vector(mode="character");
  current.msg <<- "";
  lib.path <<- .ov_lib_root();
  data.org <<- NULL;
  module.count <<- 0;
  
 .init.sqlite.path();
  paramSet <- list(objName="paramSet", jsonNms=list());
  cmdSet <- list(objName="cmdSet");
  msgSet <- list(objName="msgSet");
  infoSet <- list();
  infoSet$objName <- "infoSet";
  infoSet$paramSet <- paramSet;
  infoSet$cmdSet <- cmdSet;
  infoSet$msgSet <- msgSet;
  globalConfig <- list();
  globalConfig$anal.mode <- "default";
  globalConfig <<- globalConfig;
  saveSet(infoSet, "infoSet");

  .set.rdt.set(reductionSet);
}

# this should be fixed across data sets
SetOrganism <- function(org){
  data.org <<- org;
}

#'Sanity check individual dataset for meta-analysis 
#'@param fileName The filename of dataset in qs format
#'@author Guangyan Zhou \email{guangyan.zhou@mail.mcgill.ca}
#'McGill University, Canada
#'License: MIT
#'@export
#'
SanityCheckData <- function(dataName){
  try(RecordRCommand(paste0("SanityCheckData(\"", dataName, "\")")), silent = TRUE)
  dataSet <- readDataset(dataName);
  # general sanity check then omics specific

  # use first column by default
  cls <- dataSet$meta[,1]
  
  # check class info
  cls.lbl <- as.factor(as.character(cls));

  min.grp.size <- min(table(cls.lbl));
  cls.num <- length(levels(cls.lbl));
  
  msg <- paste(cls.num, "groups were defined in samples based on the first metadata column.");
  dataSet$cls.num <- cls.num;
  dataSet$min.grp.size <- min.grp.size;
  
  # check numerical matrix  
  int.mat <- dataSet$data.proc;
  rowNms <- rownames(int.mat);
  colNms <- colnames(int.mat);
  naNms <- sum(is.na(int.mat));
  
  num.mat <- apply(int.mat, 2, as.numeric);
  if(sum(is.na(num.mat)) > naNms){
    # try to remove "," in thousand seperator if it is the cause
    num.mat <- apply(int.mat,2,function(x) as.numeric(gsub(",", "", x)));
    if(sum(is.na(num.mat)) > naNms){
      msg<-c(msg,"<font color=\"red\">Non-numeric values were found and replaced by NA.</font>");
    }else{
      msg<-c(msg,"All data values are numeric.");
    }
  }else{
    msg<-c(msg,"All data values are numeric.");
  }
 
  int.mat <- num.mat;
  rownames(int.mat) <- rowNms;
  colnames(int.mat)<- colNms;

  # check for feats with all constant (var =0)
  varCol <- apply(int.mat, 1, var, na.rm=T);
  constCol <- (varCol == 0 | is.na(varCol));
  constNum <- sum(constCol, na.rm=T);
  
  if(constNum > 0){
    msg<-c(msg, paste("<font color=\"red\">", constNum, "features with a constant or single value across samples were found and deleted.</font>"));
    int.mat <- int.mat[!constCol, , drop=FALSE];
  }
 
  # check zero, NA values
  totalCount <- nrow(int.mat)*ncol(int.mat);
  naCount <- sum(is.na(int.mat));
  naPercent <- round(100*naCount/totalCount,1)
  
  msg <- c(msg, paste("A total of ", naCount, " (", naPercent, "%) missing values were detected.", sep=""));
  
  # obtain original half of minimal positive value (threshold)
  minConc <- min(int.mat[int.mat>0], na.rm=T)/2;
 
  # remove smpls/exp with over half missing value
  good.inx<-apply(is.na(int.mat), 2, sum)/nrow(int.mat)<0.6;
  if(sum(!good.inx)>0){
    msg <- c(msg, paste(sum(!good.inx), "Low quality samples (>60% missing) removed."));
    int.mat <- int.mat[,good.inx, drop=FALSE];
    meta.info <- dataSet$meta;
    meta.info <- meta.info[good.inx, , drop=F];
    dataSet$meta <- meta.info;
    if(ncol(int.mat)/smpl.num < 0.5){
      AddErrMsg("Too many missing values - low quality data rejected!");
      return(0);
    }
  }
  
  # remove ffeatures/variables with over half missing value    
  gd.inx <- apply(is.na(int.mat), 1, sum)/ncol(int.mat)<0.75;
  gene.num <- nrow(int.mat);
  if(sum(!gd.inx) > 0){
    int.mat <- int.mat[gd.inx,];
    msg <- c(msg, paste(sum(!gd.inx), "low quality genes (>75% missing) removed"));
    if(nrow(int.mat)/gene.num < 0.25){
      AddErrMsg("Too many missing values - low quality data rejected.");
      return(0);
    }
  }
  
  current.msg <<- msg;
  dataSet$minConc <- minConc;
  rownames(dataSet$data.proc) <- gsub("[[:cntrl:]]|[^[:ascii:]]", "_", rownames(dataSet$data.proc), perl = TRUE)
  dataSet$data.proc <- int.mat;
  dataSet$cls <- cls.lbl
  RegisterData(dataSet);
  return(1);
}


# When multiple genelists/datasets/results, record their name and save the data as .RDS file
# a) Current dataSet object
# Note, the memory will only contain one dataSet object. By default, the last one will be the current dataSet object;
# Users can switch this (from the interface) to specify which data is load into memory (dataSet object)
# b) Include for certain analysis
# For chord and heatmap analysis, users can do multiple selection (include)
# All datasets are selected by default (1 for selected, 0 for unselected)
# note, dataSet need to have "name" property
# for now only most current will be selected
# note, dataSet need to have "name" property
RegisterData <- function(dataSet, output=1){
  dataName <- dataSet$name;

  mdata.all[[dataName]] <<- 1;

  if(.on.public.web){
    #dataSets[[dataName]] <- dataSet;
    #dataSets <<- dataSets;
    ov_qs_save(dataSet, file=replace_extension_with_qs(dataName));
    ov_qs_save(mdata.all, file="mdata.all.qs");
    return(output);
  }else{
    if(paramSet$api.bool){
        ov_qs_save(dataSet, file=replace_extension_with_qs(dataName));
        ov_qs_save(mdata.all, file="mdata.all.qs");
        return(output);
    }else{
        dataSets[[dataName]] <- dataSet;
        dataSets <<- dataSets;
        return(dataSets);
    }
  }
} 


# only for switching single expression data results
SetCurrentData <- function(dataName){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(1);
}

# remove data object, the current dataSet will be the last one by default 
RemoveData <- function(dataName){
  if(!is.null(mdata.all[[dataName]])){
    mdata.all[[dataName]] <<- NULL;
  }
  if(file.exists("mdata.all.qs")) ov_qs_save(mdata.all, file="mdata.all.qs");
}

# users can select one or more data for analysis
# note, we use 1 to indicate this is selected
# and by default is all selected. 
SelectData <- function(){
  if(!exists('nm.vec')){
    current.msg <<-"No dataset is selected for analysis!";
    return(0);
  }
  
  all.nms <- names(mdata.all);
  for(nm in all.nms){
    if(nm %in% nm.vec){
      mdata.all[[nm]] <<- 1;
    }else{
      mdata.all[[nm]] <<- 0;
    }
  }
 print(nm.vec)
 mdata.all <<- mdata.all
  if(file.exists("mdata.all.qs")) ov_qs_save(mdata.all, file="mdata.all.qs");
  rm('nm.vec', envir = .GlobalEnv);
  return(1);
}

GetAllDataNames <- function(){
  names(mdata.all);
}

# given a gene id, plot its expression profile as box plot
PlotSelectedGene<-function(filenm, gene.id, meta, selected_meta){
  load_cairo();
  selected_meta <- strsplit(selected_meta, "; ")
  selected_meta = selected_meta[[1]]  
  require(lattice);
  if(selected_meta == "null"){
    metadf =dataSet$meta[,meta]
    trimmed.data.proc = dataSet$data.proc
  }else{
    metadf = dataSet$meta[,meta][dataSet$meta[,meta] %in% selected_meta]
    trimmed.data.proc = dataSet$data.proc[dataSet$meta[,meta] %in% selected_meta,]
  }
  
  Cairo(file = filenm, width=280, height=320, type="png", bg="white");
  myplot <- bwplot(trimmed.data.proc[gene.id,] ~ as.character(metadf), fill="#0000ff22", scales=list(x=list(rot=30)),
                   xlab="Class", ylab="Expression Pattern", main=gene.id);
  print(myplot); 
  dev.off();
}

UpdateSampleBasedOnLoading<-function(filenm, gene.id, omicstype){
  if(omicstype != "NA"){
  sel.nms <- names(mdata.all)[mdata.all==1];
    for(i in 1:length(sel.nms)){
      dat = readDataset(sel.nms[i])
      if(dat$type == omicstype){
        dataSet <- dat;
      }
    }
  }else{
    dataSet <- .get.rdt.set();
  }
  
  inx <- which(dataSet$enrich_ids == gene.id)
  id <- unname(dataSet$enrich_ids[inx])
  vec = as.vector(dataSet$data.proc[rownames(dataSet$data.proc) == gene.id,])
  colors<- ComputeColorGradient(as.numeric(vec), "black", F, F);
  sink(filenm);
  cat(toJSON(colors));
  sink();
}

DoDimensionReductionIntegrative <- function(reductionOpt, diabloMeta, diabloPar, ncomps=5){

    dr.res <- reduce.dimension(reductionOpt, diabloMeta, diabloPar, ncomps);
    return(dr.res)
}


PerformClustering <- function(init, nclust, type){
  dataSet <- .get.rdt.set();
  if(nrow(dataSet$pos.xyz)<21){
    return(1);
  }
  nclust = as.numeric(nclust)
  library(cluster)
    pos.xyz = dataSet$pos.xyz
  if(type == "density"){
    library(ADPclust)
    if(init == "true"){
      ans = ADPclust::adpclust(pos.xyz);
    }else{
      nclust = as.numeric(nclust);
      ans = ADPclust::adpclust(pos.xyz, nclust=nclust);
    }
    cluster = ans$clusters;
    dataSet$clusterObject = ans;
  }else if (type == "kmeans"){
    ans = kmeans(pos.xyz, nclust);
    cluster = ans$cluster;
  }else{
    distMat = dist(pos.xyz);
    hc = hclust(distMat, "complete");
    cluster <- cutree(hc, k = nclust);
  }
    dataSet$newmeta$cluster=cluster;
    loading.pos.xyz = dataSet$loading.pos.xyz;
    nclust = as.numeric(nclust);
    ans = ADPclust::adpclust(pos.xyz, nclust=nclust);
    cluster = ans$clusters;
    dataSet$loadingCluster=cluster;
  
  .set.rdt.set(dataSet);
  return(1)
}

doScatterJson <- function(filenm){
    return(my.json.scatter(filenm));
}

PlotDataProfile<-function(dataName,type, boxplotName, pcaName){
  if(type=="normalize"){
    dataSet <- readDataset(dataName);
    qc.boxplot2(as.matrix(dataSet$data.proc), boxplotName);
    qc.pcaplot2(as.matrix(dataSet$data.proc), pcaName);
  }else{
    data.raw <- ov_qs_read(dataSet$data.raw.path);
    qc.boxplot2(as.matrix(data.raw), boxplotName);
    qc.pcaplot2(as.matrix(data.raw), pcaName);
  }
}


qc.boxplot2 <- function(dat, imgNm){
  require('lattice');
  load_cairo();
  imgNm = paste(imgNm, "dpi", "150", ".png", sep="");
  subgene=10000;
  if (nrow(dat)>subgene) {
    set.seed(28051968);
    sg  = sample(nrow(dat), subgene)
    Mss = dat[sg,,drop=FALSE]
  } else {
    Mss = dat
  }
  
  subsmpl=100;
  if (ncol(Mss)>subsmpl) {
    set.seed(28051968);
    ss  = sample(ncol(Mss), subsmpl)
    Mss = Mss[,ss,drop=FALSE]
  } else {
    Mss = Mss
  }
  
  sample_id = rep(seq_len(ncol(Mss)), each = nrow(Mss));
  values  = as.numeric(Mss)
  formula = sample_id ~ values
  
  box = bwplot(formula, groups = sample_id, layout = c(1,1), as.table = TRUE,
               strip = function(..., bg) strip.default(..., bg ="#cce6ff"),
               horizontal = TRUE,
               pch = "|",  col = "black", do.out = FALSE, box.ratio = 2,
               xlab = "", ylab = "Samples",
               fill = "#1c61b6AA",
               panel = panel.superpose,
               scales = list(x=list(relation="free"), y=list(axs="i")),
               ylim = c(ncol(Mss)+0.7,0.3),
               prepanel = function(x, y) {
                 list(xlim = quantile(x, probs = c(0.01, 0.95), na.rm=TRUE))
               },
               panel.groups = function(x, y, ...) {
                 panel.bwplot(x, y, ...)
               })
  
  Cairo(file=imgNm, width=460, height=420, type="png", bg="white");
  print(box);
  dev.off();
}

qc.pcaplot2 <- function(x, imgNm){
  imgNm = paste(imgNm, "dpi", "150", ".png", sep="");
  require('lattice');
  pca <- prcomp(t(na.omit(x)));
  names <- colnames(x);
  pca.res <- as.data.frame(pca$x);
  
  xlim <- GetExtendRange(pca.res$PC1);
  ylim <- GetExtendRange(pca.res$PC2);
  pcafig = xyplot(PC2~PC1, data=pca.res, pch=19, cex=1,aspect = "iso", xlim = xlim, ylim=ylim,
                  panel=function(x, y, ...) {
                    panel.xyplot(x, y, ...);
                    ltext(x=x, y=y, labels=names, pos=1, offset=1, cex=0.8, col="magenta")
                  })
  
  Cairo(file=imgNm, width=480, height=480, type="png", bg="white");
  print(pcafig);
  dev.off();
}

ScalingData <-function (dataName,opt){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(ScalingDataOmics(dataSet, opt))
}

ScalingDataOmics <-function (dataSet, norm.opt){
  return(1) 
}

###
### Data utilities
###

ReadDataForMetaInfo<-function(dataName){
  dataSet <- readDataset(dataName)
  return(colnames(dataSet$meta));
}

GetFeatureNum <-function(dataName){
  #if(dataSet$name != dataName){
    dataSet <- readDataset(dataName);
  #}
  return(nrow(dataSet$data.proc));
}


GetCurrentJson <-function(type){
  infoSet <- readSet(infoSet, "infoSet");
  paramSet <- infoSet$paramSet;
  return(paramSet$jsonNms[[type]]);
}

.set.dataSet <- function(dataSetObj=NA){
  RegisterData(dataSetObj);
  return (1);
}

GetCurrentDatasets <-function(type){
  sel.nms <- names(mdata.all)[mdata.all==1];
  return(sel.nms);
}

SetGroupContrast <- function(dataName, grps, meta="NA"){
    dataSet <- readDataset(dataName);

    if(meta == "NA"){
        meta <- 1;
    }

  if(length(levels(dataSet$meta[,meta]))>2){ 
    cls <- dataSet$meta[,meta]
    print("Updating group contrasts .....");
    grp.nms <- strsplit(grps, " vs. ")[[1]];
    sel.inx <- as.character(cls) %in% grp.nms;
    
    # regenerate factor to drop levels, force the levels order
    group <- factor(cls[sel.inx], levels=grp.nms);  
    data <- dataSet$data.proc[, sel.inx];
    dataSet$cls <- group;
    dataSet$data <- data;
    RegisterData(dataSet);  
  }

}


# Returns two strings for the OmicsModel.setClsLabel UI:
#   [1] newline-joined group labels (factor levels of the chosen meta column)
#   [2] newline-joined "<sample>\t<class>" rows for the chosen meta column
# Mirrors Express/Microbiome GetSampleInfo, adapted for omicsanalyst dataSet
# layout (dataSet$meta is a data.frame indexed by column name; samples live
# in columns of dataSet$data.proc).
GetSampleInfo <- function(dataName, clsLbl){
    dataSet <- readDataset(dataName);
    grpInfo <- dataSet$meta[[clsLbl]];
    if (is.null(grpInfo)) return(c("", ""));
    if (!is.factor(grpInfo)) grpInfo <- as.factor(grpInfo);
    grpLbls <- paste(levels(grpInfo), collapse = "\n");
    smplInfo <- paste(colnames(dataSet$data.proc), "\t", as.character(grpInfo), collapse = "\n");
    return(c(grpLbls, smplInfo));
}


# here should first try to load the original data
# the data in the memory could be changed
GetGroupNames <- function(dataName, meta="NA"){
    #if(dataSet$name != dataName){
    #    dataSet <- readDataset(dataName);
    #}
    rdtSet <- .get.rdt.set();
    if(meta == "NA"){
        return(levels(factor(rdtSet$dataSet$meta.info[,1])));
    }else{
        return(levels(factor(rdtSet$dataSet$meta.info[,meta])));
    }

}

ReadMetaData <- function(metafilename){
  metadata <- .readDataTable(metafilename);
    metadata[is.na(metadata)] = "NA"
    if(class(metadata) == "try-error"){
      AddErrMsg("Failed to read in the metadata file! Please make sure that the metadata file is in the right format and does not have empty cells or contains NA.");
      return(0);
    }

    # need to add metadata sanity check
    # are sample names identical to data$orig
    # order samples in same way as in abundance table
    smpl.nms <- metadata[,1];
    colnames(metadata)[-1] <- SafeGroupNames(colnames(metadata)[-1]);
    metadata[-1] <- lapply(metadata[-1], SafeGroupNames);
    smpl.var <- colnames(metadata)[-1];  
    sel.nms <- names(mdata.all)

   for(i in 1:length(sel.nms)){
    dataSet <- readDataset(sel.nms[i]);
    data.smpl.nms <- colnames(dataSet$data.proc)
    nm.hits <- data.smpl.nms %in% smpl.nms;
    if(!all(nm.hits)){
      AddErrMsg("Some sample names in your data are not in the metadata file!");
      mis.nms <- data.smpl.nms[!nm.hits];
      AddErrMsg(paste(mis.nms, collapse="; "));
      return(0);
    }

    # now remove extra meta if present, and order them
    # Put the rows in the same order as the data's samples, so each sample keeps its own group.
    metadata1 <- metadata[match(data.smpl.nms, smpl.nms),];
    metadata1 <- metadata1[,-1];

    if(!is.data.frame(metadata1)){
      metadata1 <- data.frame(metadata1, stringsAsFactors=T);
      colnames(metadata1) <- colnames(metadata)[2]
    }else{
      metadata1[] <- lapply( metadata1, factor)
    }
    rownames(metadata1) <- data.smpl.nms;
    dataSet$meta <- metadata1;
    RegisterData(dataSet);
  }
  return(1);
}

CheckDataType <- function(dataName, type){
  dataSet <- readDataset(dataName);
  isOk <- T;
  data <- ov_qs_read(dataSet$data.raw.path);
  containsNeg <- "TRUE" %in% names(table(data < 0)) 
  msg.vec <- ""
  negativeBool <- F
  logBool <- F
  countBool <- T
  if(containsNeg){
    data <- data + abs(min(data))
    negativeBool <- T
  }
  
  # check percentage of values < 30 to guess if log transformed
  tbl <- table(data < 30)
  if("TRUE" %in% names(tbl)){
    num2 <- tbl[["TRUE"]]
    total <- dim(data)[1]*dim(data)[2]
    pct <- num2/total
    if(pct > 0.85){
      logBool <- T  
    }
  }else{
    logBool <- F  
  }
  
  # check if any decimal values
  if(any(data %% 1 != 0)){
    countBool <- F;
  }
  
  
  if(type == "false"){
    if(!countBool){
      msg.vec <- paste(msg.vec, "Decimal values detected;")
      isOk <-  F;
    }
    if(negativeBool){
      msg.vec <- paste(msg.vec, "Negative values detected;")
      isOk <-  F;
    }
  }

  dataSet$isValueNormalized <- type
  RegisterData(dataSet);

  if(!isOk){
    msg.vec <<- msg.vec
    return(0)
  }else{
    return(1)
  }
}

SetParamsNormalizedData <- function(dataName){
    dataSet <- readDataset(dataName);
    annotated.path <- dataSet$data.annotated.path;
    if(is.null(annotated.path) || !file.exists(annotated.path)){
        annotated.path <- dataSet$data.raw.path;
        if(is.null(annotated.path) || !file.exists(annotated.path)){
            msg.vec <<- paste0("Normalized data file not found for ", dataSet$name, ".")
            return(0);
        }
    }
    int.mat <- ov_qs_read(annotated.path);
    msg.vec <- "";

    if(sum(is.na(int.mat)) == 0){ # check if any missing values
      dataSet$data.proc <- int.mat;
      msg.vec <<- msg.vec;
      res <- 1;
    } else {
      msg.vec <<- c(msg.vec, paste0("Missing values detected in ",dataSet$name,". Please upload normalized data with no missing values."));
      res <- 0;
    }

    RegisterData(dataSet);
    return(res)
}

RemoveMissingPercent <- function(dataName="", percent=0.5){

  dataSet <- readDataset(dataName);
  
  int.mat <-  ov_qs_read(dataSet$data.annotated.path);
  good.inx1 <- apply(is.na(int.mat), 1, sum)/ncol(int.mat) < percent; # check less than 50% NA for each feature
  good.inx2 <- apply(!is.na(int.mat) & R.utils:::isZero(int.mat), 1, sum)/ncol(int.mat) < percent; # check less than 50% 0 for each feature
  
  good.inx <- good.inx1 & good.inx2
  good.inx[is.na(good.inx)] <- FALSE
  
  dataSet$data.annotated <- as.data.frame(int.mat[good.inx, , drop=FALSE]);
  # read and cleared by the ImputeMissingVar() that follows
  dataSet$data.kept <- rownames(int.mat)[good.inx];
  
  if(sum(!good.inx) > 0){
    msg.vec <<- paste(sum(!good.inx), " variables were removed for containing missing values over threshold", round(100*percent, 2), "percent.");
  }
  
  RegisterData(dataSet);
  return(1);
}

ImputeMissingVar <- function(dataName="", method="min"){

  # get parameters
  dataSet <- readDataset(dataName);
  int.mat <- ov_qs_read(dataSet$data.annotated.path);
  # keep the features RemoveMissingPercent() kept; used once, so a later run without it starts from the whole table
  if(!is.null(dataSet$data.kept)){
    int.mat <- int.mat[rownames(int.mat) %in% dataSet$data.kept, , drop=FALSE];
    dataSet$data.kept <- NULL;
  }
  new.mat <- NULL;
  msg.vec <- "";
  
  if(sum(is.na(int.mat)) == 0){ # check if any missing values
    new.mat <- int.mat;
    msg.vec <<- msg.vec;
  } else {
    if(method=="exclude"){
      good.inx<-apply(is.na(int.mat), 1, sum)==0
      new.mat<-int.mat[good.inx, , drop=FALSE];
      msg.vec <<- c(msg.vec ,"Variables with missing values were excluded.");
      
    }else if(method=="min"){
      new.mat<- ReplaceMissingByLoD(int.mat);
      msg.vec <<- c(msg.vec, "Missing variables were replaced by LoDs (1/5 of the min positive value for each variable)");
    }else if(method=="colmin"){
      # OPTIMIZED: Vectorized approach instead of row-wise apply (10-20x faster)
      new.mat <- int.mat
      na_mask <- is.na(int.mat)
      row_mins <- apply(int.mat, 1, min, na.rm=TRUE) / 2
      new.mat[na_mask] <- row_mins[row(int.mat)][na_mask]
      msg.vec <<- c(msg.vec,"Missing variables were replaced by 1/2 of min values for each feature column.");
    }else if (method=="mean"){
      # OPTIMIZED: Vectorized approach instead of row-wise apply (10-20x faster)
      new.mat <- int.mat
      na_mask <- is.na(int.mat)
      row_means <- rowMeans(int.mat, na.rm=TRUE)
      new.mat[na_mask] <- row_means[row(int.mat)][na_mask]
      msg.vec <<- c(msg.vec,"Missing variables were replaced with the mean value for each feature column.");
    }else if (method == "median"){
      # OPTIMIZED: Vectorized approach instead of row-wise apply (10-20x faster)
      new.mat <- int.mat
      na_mask <- is.na(int.mat)
      row_medians <- apply(int.mat, 1, median, na.rm=TRUE)
      new.mat[na_mask] <- row_medians[row(int.mat)][na_mask]
      msg.vec <<- c(msg.vec,"Missing variables were replaced with the median for each feature column.");
    }else{
      if(method == "knn_var"){
        new.mat<-impute::impute.knn(data.matrix(int.mat))$data;
      }else if(method == "knn_smp"){
        new.mat<-t(impute::impute.knn(data.matrix(t(int.mat)))$data);
      }else{
        if(method == "bpca"){
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="bpca", center=T)@completeObs;
        }else if(method == "ppca"){
          set.seed(123); # ppca starts from random values
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="ppca", center=T)@completeObs;
        }else if(method == "svdImpute"){
          new.mat<-pcaMethods::pca(int.mat, nPcs =5, method="svdImpute", center=T)@completeObs;
        }
      }
      msg.vec <<- c(msg.vec, paste("Missing variables were imputated using", toupper(method)));
    }
  }
  
  if(!is.null(new.mat)){
    dataSet$data.missed <- as.data.frame(new.mat);
  }

  RegisterData(dataSet);
  return(1)
}


FilteringData <- function(dataName, countOpt="pct",count="2", var="15"){
  dataSet <- readDataset(dataName);
  
  data = dataSet$data.missed
  msg <- ""
  
  count.thresh = as.numeric(count);
  var.thresh = as.numeric(var);
  if((count.thresh + var.thresh) >0){
    if(countOpt == "cpm"){
    lib.sizes <- colSums(data, na.rm = TRUE)
    cpm <- t(t(data) / lib.sizes) * 1e6
    signal <- rowMeans(cpm, na.rm = TRUE)
    rm.inx <- signal < count.thresh
    data <- data[!rm.inx,];
    rmSum <- sum(rm.inx)
  }else if(countOpt == "pct"){
    sum.counts <- rowSums(data, na.rm=TRUE);
    inx <- order(sum.counts)
    data <- data[inx,]
    rm.inx <- round(count.thresh/100 * nrow(data))
    # 0% removes nothing: 1:0 is c(1, 0), so the feature with the lowest sum was removed
    if(rm.inx > 0){
      data <- data[-c(1:rm.inx),];
    }
    rmSum <- rm.inx
  }else{
    sum.counts <- rowSums(data, na.rm=TRUE);
    # a cutoff of 0 removes nothing: on a centred or z-scored table about half of the features have a negative sum, and "< 0" removed them all
    rm.inx <- if(count.thresh > 0) sum.counts < count.thresh else rep(FALSE, length(sum.counts));
    data <- data[!rm.inx,];
    rmSum <- sum(rm.inx)
  }
    msg <- paste(msg, "Filtered ",rmSum, " genes with low counts.", collapse=" ");
    filter.val <- apply(data, 1, IQR, na.rm=T);
    nm <- "Interquartile Range";
    rk <- rank(-filter.val, ties.method = "first");
    kp.pct <- (100 - var.thresh)/100;
    remain <- rk < nrow(data)*kp.pct;
    data <- data[remain,];
    msg <- paste("Filtered ", sum(!remain), " low variance genes based on IQR");

    if((sum(!remain) + rmSum)/nrow(data) > 0.8){
      msg <- paste("Over 80% of features are removed. Please readjust filtering thresholds." );
      msg.vec <<- msg;
      return(0);
    }
}

  dataSet$data.filtered = data
  dataSet$data.proc = data
if(exists("m2m",dataSet)){
  dataSet$data.filt.taxa <- list()
  mic.vec <- dataSet$taxa_table
  for(i in 1:length(colnames(mic.vec))){
    dataSet$data.filt.taxa[[i]]<- as.matrix(dataSet$data.filtered);
    rownames(dataSet$data.filt.taxa[[i]]) <- mic.vec[match(rownames(dataSet$data.filtered),rownames(mic.vec)),i];
    dataSet$data.filt.taxa[[i]] <- RemoveDuplicates(dataSet$data.filt.taxa[[i]], "sum", quiet=T); # remove duplicates
    dataSet$data.filt.taxa[[i]] <- as.data.frame(dataSet$data.filt.taxa[[i]]);
  }
names(dataSet$data.filt.taxa) <- colnames(dataSet$taxa_table);
  
}

dataSet$data.proc.taxa <- dataSet$data.filt.taxa;


  RegisterData(dataSet);
  msg.vec <<- msg

  return(1)
}


# Limit of detection (1/5 of min for each var)
.replace.by.lod <- function(x){
    #print(min(x[x>0], na.rm=T))
    lod <- min(x[x>0], na.rm=T)/5;
    orig.x <- x;
    x[x==0|is.na(x)] <- lod;
    x[is.infinite(x)] <- orig.x[is.infinite(x)] #replace Infinite values with original values
    return(x);
}

ReplaceMissingByLoD <- function(int.mat){
    int.mat <- as.matrix(int.mat);

    rowNms <- rownames(int.mat);
    colNms <- colnames(int.mat);
    int.mat <- t(apply(int.mat, 1, .replace.by.lod));
    rownames(int.mat) <- rowNms;
    colnames(int.mat) <- colNms;
    return (int.mat);
}


SetCustomSig <- function(dataName, ids){
    dataSet <- readDataset(dataName);
    lines <- strsplit(ids, "\r|\n|\r\n")[[1]];
    lines<- sub("^[[:space:]]*(.*?)[[:space:]]*$", "\\1", lines, perl=TRUE);

    orig.nms.vec = names(dataSet$rawToEntrez)
    # need to first convert to correct id used in the graph
    hit.inx <- orig.nms.vec %in% lines;
    id.vec <- dataSet$rawToEntrez
    id.vec <- unname(id.vec[hit.inx])
    id.vec <- id.vec[!is.na(id.vec)]
    hit.inx2 <- rownames(dataSet$comp.res) %in% id.vec;
    dataSet$custom.sig.mat <- dataSet$comp.res[hit.inx2,]
    #dataSet$custom.sig.vec <- id.vec;
    sigNum <- nrow(dataSet$custom.sig.mat)

    if(sigNum > 0){
      RegisterData(dataSet);
    }
    matched.vec <- rownames(dataSet$custom.sig.mat)
    matched.vec  <- dataSet$rawToEntrez[unname(dataSet$rawToEntrez) %in% matched.vec]
    matched.vec <- names(matched.vec)
    return(matched.vec);
}


#'Record R Commands
#'@param mSetObj Input the name of the created mSetObj (see InitDataObjects)
#'@param cmd Commands 
#'@export
RecordRCommand <- function(cmd){

  infoSet <- readSet(infoSet, "infoSet");
  infoSet$cmdSet$cmdVec <- c(infoSet$cmdSet$cmdVec, cmd);
  saveSet(infoSet);
  return(1);
}

SaveRCommands <- function(){
  infoSet <- readSet(infoSet, "infoSet");
  cmdSet <- infoSet$cmdSet; 
  cmds <- paste(cmdSet$cmdVec, collapse="\n");
  pid.info <- paste0("# PID of current job: ", Sys.getpid());
  cmds <- c(pid.info, cmds);
  write(cmds, file = "Rhistory.R", append = FALSE);
}

#'Export R Command History
#'@param mSetObj Input the name of the created mSetObj (see InitDataObjects)
#'@export
GetRCommandHistory <- function(){
  infoSet <- readSet(infoSet, "infoSet");
  cmdSet <- infoSet$cmdSet; 
  if(length(cmdSet$cmdVec) == 0){
    return("NA");
  }
  return(cmdSet$cmdVec);
}

process_metadata <- function(df) {
  suppressMessages(library(data.table))

  # Convert to data.table by reference to avoid copying
  dt <- as.data.table(df)

  # Identify categorical and numeric columns
  categorical_cols <- names(which(sapply(dt, function(x) is.factor(x) || is.character(x))))
  numeric_cols <- names(which(sapply(dt, is.numeric)))

  # Process numeric columns first (imputation and scaling)
  if (length(numeric_cols) > 0) {
    # Impute missing values with the mean *by reference*
    for (col in numeric_cols) {
      set(dt, i = which(is.na(dt[[col]])), j = col, value = mean(dt[[col]], na.rm = TRUE))
    }
    
    # Scale numeric columns *by reference*
    dt[, (numeric_cols) := lapply(.SD, scale), .SDcols = numeric_cols]
  }

  # Process categorical columns (one-hot encoding)
  if (length(categorical_cols) > 0) {
    # Add a temporary ID for melting and casting
    dt[, `_id` := .I]

    # Melt the categorical data
    melted_dt <- melt(dt, id.vars = "_id", measure.vars = categorical_cols, 
                      variable.name = "variable", value.name = "value")
    
    # Perform one-hot encoding using dcast
    # The formula `_id ~ variable + value` creates the wide format for one-hot encoding
    # `fun.aggregate = length` counts occurrences (which will be 1 for each present category)
    one_hot_dt <- dcast(melted_dt, `_id` ~ variable + value, fun.aggregate = length, value.var = "value")
    
    # Merge back with numeric data
    # We select only numeric columns and the ID from the original data table
    numeric_dt <- dt[, c("_id", numeric_cols), with = FALSE]
    processed_dt <- merge(numeric_dt, one_hot_dt, by = "_id")
    
    # Clean up and set to a data frame
    processed_dt[, `_id` := NULL]
    setDF(processed_dt)
  } else {
    # If no categorical columns, just return the processed numeric data
    processed_dt <- dt
    setDF(processed_dt)
  }

  return(processed_dt)
}
