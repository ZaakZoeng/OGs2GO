# Core adapted from Enrich4NMS.ipynb: offline custom TERM2GENE/TERM2NAME ORA.
suppressPackageStartupMessages(library(clusterProfiler))
args <- commandArgs(trailingOnly=TRUE)
cfg <- jsonlite::fromJSON(args[1])
t2g <- read.delim(cfg$mapping, colClasses='character', check.names=FALSE)
t2n <- read.delim(cfg$names, colClasses='character', check.names=FALSE)
target <- scan(cfg$target, what=character(), quiet=TRUE)
background <- scan(cfg$background, what=character(), quiet=TRUE)
set.seed(1)
options(enrichment_force_universe=TRUE)
# enricher maps target IDs before counting n. A singleton audit term keeps each
# unannotated target represented when the explicit policy is include. These
# technical terms are removed before final multiple-testing correction.
sentinels <- character()
if (cfg$include_unannotated) {
  missing <- setdiff(background, t2g[[2]])
  sentinels <- paste0('__UNANNOTATED_OG_',seq_along(missing))
  if (length(missing)) t2g <- rbind(t2g, data.frame(term=sentinels,gene=missing))
}
fit <- if(length(target) && nrow(t2g)) enricher(
  gene=target, universe=background, TERM2GENE=t2g, TERM2NAME=t2n,
  pvalueCutoff=1, qvalueCutoff=1, pAdjustMethod='BH',
  minGSSize=cfg$min_size, maxGSSize=cfg$max_size) else NULL
result <- if(is.null(fit)) data.frame() else fit@result
if (nrow(result)) {
  result <- result[!result$ID %in% sentinels,,drop=FALSE]
  # Normally no technical term passes minGSSize=10. Recompute after removing
  # them for minGSSize=1 as well; never let synthetic terms change correction.
  if(nrow(result)) {
    result$p.adjust <- p.adjust(result$pvalue,method='BH')
    result$qvalue <- tryCatch(qvalue::qvalue(result$pvalue,lambda=.05,pi0.method='bootstrap')$qvalues,
                              error=function(e) rep(NA_real_,nrow(result)))
    result$significant <- result$pvalue <= cfg$alpha & result$p.adjust <= cfg$alpha
    if (!anyNA(result$qvalue)) result$significant <- result$significant & result$qvalue <= cfg$qvalue_cutoff
  }
}
write.table(result,cfg$output,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
writeLines(capture.output(sessionInfo()),cfg$session)
jsonlite::write_json(list(clusterProfiler=as.character(packageVersion('clusterProfiler')),
  DOSE=as.character(packageVersion('DOSE')), R=as.character(getRversion()),
  correction_family='clusterProfiler target-hit terms passing background size filter',
  qvalue_status=if(!nrow(result)) 'no_results' else if(anyNA(result$qvalue)) 'unavailable; native clusterProfiler skips qvalue filter' else 'computed'),
  cfg$metadata,auto_unbox=TRUE,pretty=TRUE)
