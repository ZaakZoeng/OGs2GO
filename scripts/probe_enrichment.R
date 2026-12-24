cat(R.version.string,'\n')
for (p in c('clusterProfiler','DOSE','enrichplot','ggplot2','jsonlite')) {
 cat(p,requireNamespace(p,quietly=TRUE),'\n')
}
