library(ape)
library(jsonlite)
args <- commandArgs(trailingOnly=TRUE)
settings <- fromJSON(args[1], simplifyVector=FALSE)
out <- args[2]
phy <- read.tree(settings$tree)
stopifnot(is.rooted(phy), is.binary(phy), all(is.finite(phy$edge.length)), all(phy$edge.length>0))
items <- settings$calibrations$calibrations
nodes <- integer(length(items))
mins <- maxs <- numeric(length(items))
for (i in seq_along(items)) {
  entry <- items[[i]]
  taxa <- unlist(entry$taxa)
  if (!all(taxa %in% phy$tip.label) || !is.monophyletic(phy,taxa)) stop('Calibration taxa must form an exact monophyletic crown clade')
  nodes[i] <- getMRCA(phy,taxa)
  mins[i] <- entry$age_min
  maxs[i] <- entry$age_max
}
if (anyDuplicated(nodes)) stop('Duplicate calibrations target the same node')
# Reject impossible ancestor bounds before optimization.
for (i in seq_along(nodes)) for (j in seq_along(nodes)) {
  if (i!=j) {
    current <- nodes[j]
    repeat {
      parents <- phy$edge[phy$edge[,2]==current,1]
      if (!length(parents)) break
      current <- parents[1]
      if (current==nodes[i] && maxs[i]<=mins[j]) stop('Ancestor calibration cannot be younger than its descendant')
    }
  }
}
cal <- data.frame(node=nodes,age.min=mins,age.max=maxs,soft.bounds=FALSE)
warnings <- character()
set.seed(settings$seed)
fit <- withCallingHandlers(chronos(phy,lambda=settings$smoothing,model=settings$model,calibration=cal,quiet=TRUE),warning=function(w) { warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning') })
if (!isTRUE(attr(fit,'convergence'))) stop(paste('chronos did not converge:',attr(fit,'message')))
if (!is.ultrametric(fit) || any(!is.finite(fit$edge.length)) || any(fit$edge.length<=0)) stop('chronos returned invalid time tree')
# Verify fitted ages against every hard calibration (with numerical tolerance).
depths <- node.depth.edgelength(fit)
rootheight <- max(depths[seq_along(fit$tip.label)])
ages <- rootheight-depths
if (any(ages[nodes]<mins-1e-6*pmax(1,maxs)) || any(ages[nodes]>maxs+1e-6*pmax(1,maxs))) stop('Fitted ages violate calibration bounds')
if (length(warnings)) stop(paste('chronos warnings require review:',paste(warnings,collapse='; ')))
write.tree(fit,file=file.path(out,'time_tree.nwk'),digits=15)
labels <- c(fit$tip.label,paste0('node_',seq_len(fit$Nnode)+length(fit$tip.label)))
write.table(data.frame(node=seq_along(labels),label=labels,age=ages),file=file.path(out,'node_ages.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write_json(list(R_version=R.version.string,ape_version=as.character(packageVersion('ape')),ultrametric=is.ultrametric(fit),root_age=rootheight,warnings=warnings,convergence=attr(fit,'convergence'),optimizer_message=attr(fit,'message'),iterations=attr(fit,'niter'),PHIIC=attr(fit,'PHIIC')),file.path(out,'chronos.json'),auto_unbox=TRUE,pretty=TRUE,null='null')
