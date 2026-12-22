#!/usr/bin/env Rscript
# Preranked GSEA per sample with fgsea (Korotkevich et al., as published): ranking = PROTRIDER z of every tested gene in the sample.
suppressPackageStartupMessages({ library(fgsea); library(data.table) })
set.seed(1)
cols <- names(fread("${summary}", nrows = 0))
summ <- fread("${summary}", colClasses = list(character = intersect(c("sampleID", "SAMPLE_ID", "proteinID", "geneID"), cols)))   # 0001 is not 1
id_s <- if ("sampleID" %in% names(summ)) "sampleID" else "SAMPLE_ID"
id_g <- if ("proteinID" %in% names(summ)) "proteinID" else "geneID"
summ <- summ[!is.na(PROTEIN_ZSCORE)]
pathways <- gmtPathways("${gmt}")
res <- rbindlist(lapply(split(summ, by = id_s), function(d) {
    stats <- setNames(d[["PROTEIN_ZSCORE"]], d[[id_g]])
    stats <- stats[!duplicated(names(stats))]
    r <- suppressWarnings(fgsea(pathways = pathways, stats = stats, minSize = ${min_size}, maxSize = ${max_size}, eps = 0))
    if (nrow(r) == 0) return(NULL)
    r[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
    cbind(sample = d[[id_s]][1], r)
}), fill = TRUE)
if (nrow(res) == 0) res <- data.table(sample = character(), pathway = character(), pval = numeric(), padj = numeric(), ES = numeric(), NES = numeric(), size = integer(), leadingEdge = character())
setnames(res, c("pathway", "pval", "padj"), c("gene_set", "p_value", "p_adjust"), skip_absent = TRUE)
fwrite(res[order(sample, p_value)], "${prefix}.gsea.tsv", sep = "\\t")
writeLines(c('"${task.process}":', paste0("    fgsea: ", as.character(packageVersion("fgsea")))), "versions.yml")
