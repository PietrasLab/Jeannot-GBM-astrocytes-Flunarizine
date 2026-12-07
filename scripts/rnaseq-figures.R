# ================================================================
# Title: RNA-seq figures - DESeq2, PCA, signature heatmaps and
#        PROGENy pathway activity per contrast
# Project: Jeannot et al., GBM astrocytes / Flunarizine
# Description:
#   Bulk RNA-seq of primary human astrocytes, 16 samples:
#   nonIR/IR x DMSO/Flunarizine, four replicates (r1-r4) each.
#
#   Figures produced (revision-2 manuscript numbering):
#     Fig. 4A         Heatmap, top/bottom 32 genes, IR + Flunarizine
#                     vs IR + DMSO
#     Fig. 4B         PROGENy pathway activity, IR + DMSO vs
#                     nonIR + DMSO
#     Fig. 4C         PROGENy pathway activity, IR + Flunarizine vs
#                     IR + DMSO
#     Supp. Fig. 19A  PCA
#     Supp. Fig. 19B  GO "positive regulation of calcium-mediated
#                     signaling" heatmap
#     Supp. Fig. 19C  GO "calmodulin-dependent kinase signaling
#                     pathway" heatmap
#
#   Fig. 4D and Supp. Figs 20-21 come from
#   scripts/rnaseq-pathway-figures.R, which reads the filtered
#   DESeq2 object built here.
#
# Usage:  Rscript scripts/rnaseq-figures.R
# Inputs: data/rnaseq/  (see data/rnaseq/README.md)
# Outputs: results/Fig4A_*, Fig4B_*, Fig4C_*, SuppFig19A_*,
#          SuppFig19B_*, SuppFig19C_*
# ================================================================

# ---- Load libraries ----
suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(cli)
  library(glue)
  library(ComplexHeatmap)
  library(msigdbr)
  library(decoupleR)
})

# ---- Project root ---------------------------------------------
# Walk up from the working directory looking for this script, so the
# run works from the repo root or from scripts/ alike.
SELF <- file.path("scripts", "rnaseq-figures.R")

find_project_root <- function(start = getwd()) {
  path <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(path, SELF))) return(path)
    parent <- dirname(path)
    if (identical(parent, path)) {
      stop("Could not locate the project root: no ", SELF, " at or above\n  ",
           normalizePath(start, mustWork = FALSE))
    }
    path <- parent
  }
}

project_root <- Sys.getenv("PROJECT_ROOT", unset = "")
project_root <- if (nzchar(project_root)) normalizePath(path.expand(project_root), mustWork = TRUE) else find_project_root()

data_dir <- file.path(project_root, "data", "rnaseq")
out_dir  <- file.path(project_root, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Outputs that are panels in the manuscript are named by figure number.
fig_path <- function(fig, ...) file.path(out_dir, paste0(fig, "_", ...))

deseq.raw.file      <- file.path(data_dir, "deseq2.dds.RData")
fdata.file          <- file.path(data_dir, "fdata_full.rds")
pdata.file          <- file.path(data_dir, "pdata.rds")
deseq.filtered.file <- file.path(data_dir, "deseq2.filtered.rds")

# ---- Build the filtered DESeq2 object -------------------------
# The filtered object is version-controlled, so this step runs only
# when it is missing. Delete data/rnaseq/deseq2.filtered.rds to
# rebuild it from the nf-core/rnaseq output.
build_filtered_dds <- function() {
  load(deseq.raw.file)                 # provides `dds`
  fdata.full <- readRDS(fdata.file)
  pdata <- readRDS(pdata.file)

  # Match and append sample metadata
  u <- match(pdata$sample_fastq, colnames(dds))
  dds <- dds[, u]
  stopifnot(identical(colnames(dds), pdata$sample_fastq))

  colData(dds) <- cbind(colData(dds), DataFrame(pdata))
  colnames(dds) <- dds$sample_id

  # Append gene annotations from biomaRt
  rowData(dds) <- fdata.full
  rowData(dds)$Symbol <- rowData(dds)$external_gene_name_ensembl

  # Keep protein-coding genes with a unique, non-empty symbol
  cli::cli_alert_info("Filtering on gene transcript types")
  dds <- dds[rowData(dds)$gene_biotype %in% c("protein_coding"), ]
  dds <- dds[!rowData(dds)$Symbol == "", ]
  dds <- dds[!duplicated(rowData(dds)$Symbol), ]

  # Remove genes with a total count of 1 or less
  dds <- dds[rowSums(counts(dds)) > 1, ]

  design(dds) <- ~ Rep + Irradiation + Treatment
  dds <- DESeq(dds)
  saveRDS(dds, file = deseq.filtered.file)
  invisible(dds)
}

if (!file.exists(deseq.filtered.file)) build_filtered_dds()


# ---- PCA plot: Supp. Fig. 19A ---------------------------------
# The stored object carries size factors estimated before the gene
# filtering. For the PCA and the signature heatmaps they are
# re-estimated on the filtered genes before the VST. The differential
# expression fits further down use the stored size factors.
dds <- readRDS(deseq.filtered.file)
dds <- estimateSizeFactors(dds)
dds <- vst(dds) # vst transform for PCA
pcaData <- plotPCA(dds, intgroup = c("Rep", "Treatment", "Irradiation", "Condition"),
                   returnData = TRUE, ntop = 5000)
percentVar <- round(100 * attr(pcaData, "percentVar"))

p <- ggplot(pcaData, aes(PC1, PC2, color = Treatment, shape = Irradiation)) +
    geom_point(size = 3) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    coord_fixed()

pdf(fig_path("SuppFig19A", "PCA.pdf"))
print(p)
dev.off()
write.csv(pcaData, fig_path("SuppFig19A", "PCA_data.csv"), row.names = FALSE)


# ---- GO signature heatmaps: Supp. Fig. 19B and 19C ------------
# VST values (from the PCA step above), median-centred per gene,
# rows ordered by variance.
msig_list_h <- msigdbr(species = "Homo sapiens")
gene_sig_names <- c(
    SuppFig19B = "GOBP_POSITIVE_REGULATION_OF_CALCIUM_MEDIATED_SIGNALING",
    SuppFig19C = "GOBP_CALMODULIN_DEPENDENT_KINASE_SIGNALING_PATHWAY"
)

for (fig.x in names(gene_sig_names)) {
    sig.x <- gene_sig_names[[fig.x]]
    df.i <- msig_list_h[msig_list_h$gs_name == sig.x, ]
    stopifnot(nrow(df.i) > 0)
    cli::cli_alert("{fig.x}: {sig.x}, n.genes: {nrow(df.i)}")

    df.ensgs <- df.i$ensembl_gene

    fdata.i <- rowData(dds[rownames(dds) %in% df.ensgs, ])
    rownames(fdata.i) <- fdata.i$Symbol

    mat.i <- assay(dds[rownames(dds) %in% df.ensgs, ])
    rownames(mat.i) <- fdata.i$Symbol

    u <- order(apply(mat.i, 1, var), decreasing = TRUE)
    mat.i <- mat.i[u, ]
    mat.i.rownorm <- mat.i - apply(mat.i, 1, median)

    heatmap1 <- ComplexHeatmap::Heatmap(
        mat.i.rownorm,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        name = "mat.i"
    )

    pdf(fig_path(fig.x, glue("heatmap_{sig.x}.pdf")), width = 8, height = 16)
    draw(heatmap1)
    dev.off()

    # save the matrix data values
    write.csv(mat.i.rownorm, fig_path(fig.x, glue("heatmap_{sig.x}.csv")), row.names = TRUE)
}


# ---- PROGENy network ------------------------------------------
# get_progeny() queries OmniPath live, so the network can change
# between runs. scripts/rnaseq-pathway-figures.R saves the network it
# fetched; the same copy is read here so both scripts use one fixed
# network. If it is missing, fetch and save it.
net_file <- file.path(out_dir, "PROGENy_network_full.csv")
if (file.exists(net_file)) {
    net <- tibble::as_tibble(read.csv(net_file, stringsAsFactors = FALSE))
} else {
    net <- get_progeny(organism = "human", top = 500)
    write.csv(net, net_file, row.names = FALSE)
}

# ---- One contrast: DESeq2 on the 8 samples, then decoupleR ----
# Each contrast is fitted on its own 8 samples (4 per condition) with
# design ~ Rep + Condition. Pathway activity is the t-value of the
# multivariate linear model (run_mlm) fitted to the Wald statistics;
# p_value is its two-sided p, p_adj is BH across the 14 pathways.
run_contrast <- function(numerator, denominator) {
    dds <- readRDS(deseq.filtered.file)
    dds.sub <- dds[, colData(dds)$Condition %in% c(numerator, denominator)]
    colData(dds.sub) <- droplevels(colData(dds.sub))
    design(dds.sub) <- ~ Rep + Condition
    dds.sub <- estimateSizeFactors(dds.sub)
    dds.sub <- DESeq(dds.sub)

    res <- results(dds.sub, contrast = c("Condition", numerator, denominator)) %>%
        as.data.frame(.) %>%
        mutate(ENSG = rownames(.)) %>%
        left_join(as.data.frame(rowData(dds.sub)), by = c("ENSG" = "ensembl_gene_id")) %>%
        filter(!is.na(stat)) %>%
        arrange(desc(stat))
    res_mat <- as.matrix(select(res, stat))
    rownames(res_mat) <- res$Symbol

    acts <- run_mlm(
        mat = res_mat,
        net = net,
        .source = 'source',
        .target = 'target',
        .mor = 'weight',
        minsize = 5
    ) %>%
        mutate(p_adj = p.adjust(p_value, method = "BH"))

    list(dds = dds.sub, res = res, acts = acts)
}

plot_acts <- function(contrast_acts) {
    ggplot(contrast_acts, aes(x = reorder(source, score), y = score, fill = score)) +
        geom_bar(stat = "identity") +
        scale_fill_gradient2(low = "#155F83E5", high = "#FFA319E5", mid = "whitesmoke", midpoint = 0) +
        theme_minimal() +
        xlab("Pathways") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"))
}


# ---- Fig. 4C: IR + Flunarizine vs IR + DMSO (n = 8) -----------
fln <- run_contrast("IR_Flunarizine", "IR_DMSO")

write.csv(fln$acts, fig_path("Fig4C", "PROGENy_FlunarizineEffect-on-IR.csv"), row.names = FALSE)

pdf(fig_path("Fig4C", "PROGENy_FlunarizineEffect-on-IR.pdf"), width = 11, height = 12)
print(plot_acts(fln$acts))
dev.off()


# ---- Fig. 4A: heatmap of rlog values, top/bottom 32 genes -----
# Same contrast as Fig. 4C. Genes ranked by the DESeq2 Wald statistic.
ngenes <- 32
topgenes <- fln$res$ENSG[1:ngenes]
bottomgenes <- rev(fln$res$ENSG)[1:ngenes]

mat <- assay(rlog(fln$dds))[c(topgenes, bottomgenes), ]
mat.rownorm <- t(apply(mat, 1, function(x) (x - min(x)) / (max(x) - min(x))))
rownames(mat.rownorm) <- c(fln$res$Symbol[1:ngenes], rev(fln$res$Symbol)[1:ngenes])

heatmap1 <- ComplexHeatmap::Heatmap(
    mat.rownorm,
    col = c("#155F83E5", "white", "#FFA319E5"),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    name = "Expression"
)

pdf(fig_path("Fig4A", "heatmap_top_bottom_32genes.pdf"), width = 11, height = 18)
draw(heatmap1)
dev.off()

write.csv(as.data.frame(mat.rownorm),
    fig_path("Fig4A", "heatmap_top_bottom_32genes.csv"),
    row.names = TRUE)

# DESeq2 statistics for the 64 genes shown
fln$res %>%
    filter(ENSG %in% c(topgenes, bottomgenes)) %>%
    # rowData also has a baseMean (16-sample fit); .x is this contrast's
    select(Symbol, ENSG, baseMean = baseMean.x, log2FoldChange, lfcSE, stat, pvalue, padj) %>%
    write.csv(fig_path("Fig4A", "heatmap_top_bottom_32genes_DESeq2_stats.csv"), row.names = FALSE)


# ---- Fig. 4B: IR + DMSO vs nonIR + DMSO (n = 8) ---------------
ir <- run_contrast("IR_DMSO", "nonIR_DMSO")

write.csv(ir$acts, fig_path("Fig4B", "PROGENy_IR-effect-DMSO.csv"), row.names = FALSE)

pdf(fig_path("Fig4B", "PROGENy_IR-effect-DMSO.pdf"), width = 11, height = 12)
print(plot_acts(ir$acts))
dev.off()


# ---- Save session info ----
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo-rnaseq-figures.txt"))
