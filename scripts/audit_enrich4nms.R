# Independent base-R audit of saved Python ORA results; no clusterProfiler needed.
args <- commandArgs(trailingOnly=TRUE)
for (mode in c('go','kegg')) {
  folder <- file.path(args[1], 'analysis', mode)
  tab <- read.delim(file.path(folder,paste0(mode,'_enrichment_all.tsv')),check.names=FALSE)
  expected <- phyper(tab$foreground_hits-1, tab$background_hits,
                    tab$background_size-tab$background_hits,
                    tab$foreground_size, lower.tail=FALSE)
  adjusted <- p.adjust(expected,method='BH')
  pdiff <- max(abs(expected-tab$pvalue))
  qdiff <- max(abs(adjusted-tab$BH_qvalue))
  stopifnot(pdiff < 1e-12, qdiff < 1e-12,
            all(tab$foreground_size == 231), all(tab$background_size == 9718),
            all(tab$background_hits >= 10 & tab$background_hits <= 500))
  cat(mode, 'rows', nrow(tab), 'max_p_error', pdiff, 'max_BH_error', qdiff,
      'significant',sum(adjusted <= .05),'\n')
}
