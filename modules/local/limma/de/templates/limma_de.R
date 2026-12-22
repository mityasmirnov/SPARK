#!/usr/bin/env Rscript
# Differential expression, group vs group, with limma as published (Ritchie et al. 2015): log2 intensity ~ group (+ covariates), eBayes, BH.
# Base R I/O only (the limma biocontainer ships no data.table).
suppressPackageStartupMessages(library(limma))
rd <- function(f, ...) read.delim(f, sep = if (grepl("\\\\.csv(\\\\.gz)?\$", f)) "," else "\\t", check.names = FALSE, stringsAsFactors = FALSE, ...)
m <- rd("${matrix}", na.strings = c("", "NA"))
X <- as.matrix(m[, -1, drop = FALSE]); rownames(X) <- m[[1]]; storage.mode(X) <- "double"
X[!is.finite(X) | X <= 0] <- NA
X <- log2(X)
# sample loading: subtract each sample's median over the proteins measured in every sample (over all proteins when there are fewer than 100 of them)
full <- rowSums(is.na(X)) == 0
if (sum(full) < 100) full <- rep(TRUE, nrow(X))
off <- apply(X[full, , drop = FALSE], 2, median, na.rm = TRUE)
X <- sweep(X, 2, off - mean(off, na.rm = TRUE))
ss <- rd("${samplesheet}", colClasses = "character")
con <- rd("${contrasts}", colClasses = "character")
need <- c("contrast_id", "variable", "reference", "target")
if (!all(need %in% names(con))) stop("contrasts sheet needs columns: ", paste(need, collapse = ", "))
res <- do.call(rbind, lapply(seq_len(nrow(con)), function(i) {
    k <- con[i, ]
    if (!k\$variable %in% names(ss)) stop("contrast ", k\$contrast_id, ": column '", k\$variable, "' not in the sample sheet")
    s <- ss[ss[[k\$variable]] %in% c(k\$reference, k\$target) & ss\$sample_id %in% colnames(X), , drop = FALSE]
    grp <- factor(s[[k\$variable]], levels = c(k\$reference, k\$target))
    covs <- if ("covariates" %in% names(k) && !is.na(k\$covariates) && nzchar(k\$covariates)) strsplit(k\$covariates, ";")[[1]] else character()
    df <- data.frame(grp = grp, check.names = FALSE)
    for (cv in covs) df[[cv]] <- factor(s[[cv]])
    design <- model.matrix(reformulate(c("grp", sprintf("`%s`", covs))), data = df)
    Y <- X[, s\$sample_id, drop = FALSE]
    n_ref <- rowSums(!is.na(Y[, grp == k\$reference, drop = FALSE])); n_tgt <- rowSums(!is.na(Y[, grp == k\$target, drop = FALSE]))
    keep <- n_ref >= ${min_per_group} & n_tgt >= ${min_per_group}
    if (!any(keep)) { message("contrast ", k\$contrast_id, ": no protein with ${min_per_group} values in both groups, skipped"); return(NULL) }
    fit <- eBayes(lmFit(Y[keep, , drop = FALSE], design))
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
    data.frame(contrast_id = k\$contrast_id, gene = rownames(tt), log2_fc = tt\$logFC, fc_pct = 100 * (2^tt\$logFC - 1), mean_log2 = tt\$AveExpr,
               t = tt\$t, p_value = tt\$P.Value, p_adjust = tt\$adj.P.Val, n_reference = n_ref[keep], n_target = n_tgt[keep], check.names = FALSE)
}))
cols <- c("contrast_id", "gene", "log2_fc", "fc_pct", "mean_log2", "t", "p_value", "p_adjust", "n_reference", "n_target")
if (is.null(res)) res <- setNames(data.frame(matrix(nrow = 0, ncol = length(cols))), cols)
res <- res[order(res\$contrast_id, res\$p_value), ]
write.table(res, "${prefix}.de.tsv", sep = "\\t", quote = FALSE, row.names = FALSE)
writeLines(c('"${task.process}":', paste0("    limma: ", as.character(packageVersion("limma")))), "versions.yml")
