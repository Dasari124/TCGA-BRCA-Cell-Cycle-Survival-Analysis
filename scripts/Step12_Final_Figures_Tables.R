# =============================================================
# TCGA-BRCA | STEP 12: FINAL FIGURES AND TABLES
# R 4.5 / Windows; uses saved outputs from Steps 02-11.
# No differential-expression or survival models are re-fitted.
# =============================================================

# 12.1 Packages and directories
needed <- c("ggplot2", "survival")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages: ", paste(missing, collapse = ", "))

project_dir <- "D:/DOWNLOADS/amurtha"
root <- file.path(project_dir, "CompletePipeline_Results")
step <- function(n, file) file.path(root, sprintf("Step%02d", n), file)
out <- file.path(root, "Step12_Final_Report")
figdir <- file.path(out, "Figures")
tabdir <- file.path(out, "Tables")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)

comparison <- c("Basal_vs_LumA", "LumB_vs_LumA", "Her2_vs_LumA")
comparison_labels <- c("Basal vs Luminal A", "Luminal B vs Luminal A", "HER2 vs Luminal A")
names(comparison_labels) <- comparison
subtypes <- c("LumA", "LumB", "Her2", "Basal")
subtype_colors <- c(LumA = "#0072B2", LumB = "#E69F00", Her2 = "#CC79A7", Basal = "#009E73")

theme_pub <- function() {
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 14),
                   plot.subtitle = ggplot2::element_text(size = 10),
                   strip.background = ggplot2::element_rect(fill = "#F2F2F2", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold"),
                   legend.position = "right")
}

figure_registry <- character()
register_figure <- function(name) {
  figure_registry <<- c(figure_registry, name)
}
save_gg <- function(p, name, width = 8, height = 5.5) {
  ggplot2::ggsave(file.path(figdir, paste0(name, ".png")),
                  plot = p, width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggplot2::ggsave(file.path(figdir, paste0(name, ".pdf")),
                  plot = p, width = width, height = height, units = "in",
                  device = "pdf", useDingbats = FALSE)
  register_figure(name)
  cat("Saved figure:", name, "\n")
}

must_csv <- function(path, required) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(required %in% names(d))) {
    stop("Missing columns in ", basename(path), ": ",
         paste(setdiff(required, names(d)), collapse = ", "))
  }
  d
}
copy_table <- function(path, newname, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop("Missing required table: ", path)
    warning("Optional table not found: ", path)
    return(invisible(FALSE))
  }
  ok <- file.copy(path, file.path(tabdir, newname), overwrite = TRUE)
  if (!ok) stop("Could not copy table: ", path)
  invisible(TRUE)
}

# 12.2 Read original saved outputs; do not recalculate biology.
pca <- must_csv(step(3, "PCA_Sample_Coordinates.csv"), c("PAM50", "PC1", "PC2"))
deg_sum <- must_csv(step(4, "DEG_Summary.csv"), c("Comparison", "Selected", "Up", "Down"))
cc_sum <- must_csv(step(5, "CellCycle_DEG_Summary.csv"), c("Comparison", "CellCycle_Selected", "Up", "Down"))
enrich_sum <- must_csv(step(6, "Enrichment_Summary.csv"), c("Comparison", "GO_BP_Terms", "KEGG_Pathways"))
directions <- must_csv(step(10, "Six_Gene_FoldChange_and_Direction.csv"),
                       c("Comparison", "Gene", "logFC", "FDR"))
cox_file <- file.path(root, "Step10", "Corrected_Cox_Models", "Corrected_Cox_Results.csv")
cox <- must_csv(cox_file, c("Gene", "HR", "CI_Lower", "CI_Upper", "P_Value", "FDR", "Patients", "Events"))
if (!all(c("CCNE1", "CDC20", "AURKB", "PLK1", "FOXM1", "HJURP") %in% cox$Gene)) {
  stop("Corrected Cox table does not contain all six target genes.")
}
if (any(!is.finite(cox$HR) | !is.finite(cox$CI_Lower) |
        !is.finite(cox$CI_Upper) | cox$CI_Lower <= 0 | cox$CI_Upper <= 0)) {
  stop("Invalid corrected Cox HR or confidence intervals.")
}

# 12.3 Figure 01: PCA. Saved coordinates do not contain explained-variance percentages.
pca$PAM50 <- factor(pca$PAM50, levels = subtypes)
p1 <- ggplot2::ggplot(pca, ggplot2::aes(x = PC1, y = PC2, colour = PAM50)) +
  ggplot2::geom_point(size = 1.55, alpha = 0.70) +
  ggplot2::scale_colour_manual(values = subtype_colors, drop = FALSE) +
  ggplot2::labs(title = "TCGA-BRCA: PCA by molecular subtype",
                subtitle = "Saved scores from the 2,000 most variable expressed genes",
                x = "PC1 score", y = "PC2 score", colour = "PAM50") + theme_pub()
save_gg(p1, "Figure01_PCA_PAM50", 8.2, 6)

# 12.4 Figures 02-03: DEG and cell-cycle DEG counts by direction.
plot_count <- function(d, title, subtitle) {
  stopifnot(all(c("Comparison", "Up", "Down") %in% names(d)))
  bars <- rbind(data.frame(Comparison = d$Comparison, Direction = "Up", N = d$Up),
                data.frame(Comparison = d$Comparison, Direction = "Down", N = d$Down))
  bars$Comparison <- factor(bars$Comparison, levels = comparison, labels = comparison_labels[comparison])
  bars$Direction <- factor(bars$Direction, levels = c("Down", "Up"))
  ggplot2::ggplot(bars, ggplot2::aes(x = Comparison, y = N, fill = Direction)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::scale_fill_manual(values = c(Down = "#2166AC", Up = "#B2182B")) +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = "Selected genes", fill = NULL) +
    theme_pub() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 17, hjust = 1))
}
save_gg(plot_count(deg_sum, "Differentially expressed genes across PAM50 subtypes",
                       "BH FDR < 0.05 and absolute log2 fold change >= 1"),
        "Figure02_DEG_Up_Down_Counts", 8.7, 5.8)
save_gg(plot_count(cc_sum, "Cell-cycle-associated DEGs across PAM50 subtypes",
                       "GO:0007049 annotation; same DEG selection thresholds"),
        "Figure03_CellCycle_Up_Down_Counts", 8.7, 5.8)

# 12.5 Figures 04-06: volcano plots from complete saved DEG tables.
for (k in seq_along(comparison)) {
  cmp <- comparison[k]
  d <- must_csv(step(4, paste0(cmp, "_All_Genes.csv")), c("logFC", "adj.P.Val"))
  d$logFC <- as.numeric(d$logFC)
  d$q <- as.numeric(d$adj.P.Val)
  d <- d[is.finite(d$logFC) & is.finite(d$q) & d$q >= 0 & d$q <= 1, , drop = FALSE]
  d$Significance <- ifelse(d$q < 0.05 & d$logFC >= 1, "Up",
                           ifelse(d$q < 0.05 & d$logFC <= -1, "Down", "Not selected"))
  d$Significance <- factor(d$Significance, levels = c("Not selected", "Down", "Up"))
  d$mlogq <- pmin(-log10(pmax(d$q, 1e-300)), 30)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = logFC, y = mlogq, colour = Significance)) +
    ggplot2::geom_point(alpha = 0.58, size = 0.65) +
    ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "#777777") +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#777777") +
    ggplot2::scale_colour_manual(values = c("Not selected" = "#B5B5B5",
                                            Down = "#2166AC", Up = "#B2182B")) +
    ggplot2::labs(title = paste("Differential expression:", comparison_labels[[cmp]]),
                  subtitle = "limma-voom; FDR < 0.05 and |log2FC| >= 1; -log10(FDR) capped at 30",
                  x = "log2 fold change (relative to Luminal A)",
                  y = "-log10(BH FDR; display capped)", colour = "Direction") + theme_pub()
  save_gg(p, sprintf("Figure%02d_Volcano_%s", 3 + k, cmp), 8.2, 6)
}

# 12.6 Figure 07: six-gene fold-change heatmap (not prognostic heatmap).
directions$Comparison <- factor(directions$Comparison, levels = comparison,
                                labels = comparison_labels[comparison])
gene_order <- c("CCNE1", "CDC20", "AURKB", "PLK1", "FOXM1", "HJURP")
directions$Gene <- factor(directions$Gene, levels = rev(gene_order))
directions$label <- paste0(sprintf("%.2f", as.numeric(directions$logFC)),
                           ifelse(as.numeric(directions$FDR) < 0.05 &
                                  abs(as.numeric(directions$logFC)) >= 1, "*", ""))
p7 <- ggplot2::ggplot(directions, ggplot2::aes(x = Comparison, y = Gene, fill = logFC)) +
  ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
  ggplot2::geom_text(ggplot2::aes(label = label), size = 3.5) +
  ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  ggplot2::labs(title = "Six selected cell-cycle genes: differential expression",
                subtitle = "Values are log2 fold changes; * FDR < 0.05 and |log2FC| >= 1",
                x = NULL, y = NULL, fill = "log2FC") + theme_pub() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 17, hjust = 1))
save_gg(p7, "Figure07_Six_Genes_LogFC_Heatmap", 9.4, 5)

# 12.7 Figures 08-13: top GO BP and KEGG enrichment terms, by contrast.
parse_ratio <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE), function(z) {
    if (length(z) != 2) return(NA_real_)
    a <- suppressWarnings(as.numeric(z[1])); b <- suppressWarnings(as.numeric(z[2]))
    if (!is.finite(a) || !is.finite(b) || b <= 0) NA_real_ else a / b
  }, numeric(1))
}
make_enrichment <- function(file, title) {
  if (!file.exists(file)) {
    warning("No saved enrichment data: ", file)
    return(NULL)
  }
  d <- must_csv(file, c("Description", "GeneRatio", "Count", "p.adjust"))
  d$p.adjust <- as.numeric(d$p.adjust)
  d$Count <- as.numeric(d$Count)
  d$ratio <- parse_ratio(d$GeneRatio)
  d <- d[is.finite(d$ratio) & is.finite(d$Count) & is.finite(d$p.adjust) &
           d$p.adjust >= 0 & d$p.adjust < 0.05, , drop = FALSE]
  if (!nrow(d)) {
    warning("No significant enrichment terms found in ", basename(file))
    return(NULL)
  }
  d <- head(d[order(d$p.adjust, -d$Count), , drop = FALSE], 12)
  d$description_short <- make.unique(ifelse(nchar(d$Description) > 65,
                                              paste0(substr(d$Description, 1, 62), "..."),
                                              d$Description))
  d$description_short <- factor(d$description_short, levels = rev(d$description_short))
  d$mlogq <- pmin(-log10(pmax(d$p.adjust, 1e-300)), 40)
  ggplot2::ggplot(d, ggplot2::aes(x = ratio, y = description_short,
                                  size = Count, colour = mlogq)) +
    ggplot2::geom_point(alpha = 0.92) +
    ggplot2::scale_colour_gradient(low = "#56B1F7", high = "#B2182B") +
    ggplot2::labs(title = title, subtitle = "Top 12 significant terms by BH-adjusted p-value",
                  x = "Gene ratio", y = NULL, size = "DEG count", colour = "-log10(FDR)") + theme_pub() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9))
}
fig_num <- 8L
for (db in c("GO_BP", "KEGG")) {
  for (cmp in comparison) {
    filename <- step(6, paste0(cmp, "_", db, ".csv"))
    p <- make_enrichment(filename, paste(ifelse(db == "GO_BP", "GO biological process", "KEGG"),
                                          "enrichment:", comparison_labels[[cmp]]))
    if (!is.null(p)) save_gg(p, sprintf("Figure%02d_%s_%s", fig_num, db, cmp), 10, 6.8)
    fig_num <- fig_num + 1L
  }
}

# 12.8 Figure 14: Kaplan-Meier subtype plot from saved survival fit.
km_path <- step(7, "PAM50_KM_Model.rds")
if (!file.exists(km_path)) stop("Missing saved Kaplan-Meier fit: ", km_path)
km_fit <- readRDS(km_path)
if (!inherits(km_fit, "survfit")) stop("Saved KM object is not a survfit model.")
km_names <- names(km_fit$strata)
if (!length(km_names)) stop("Expected PAM50-stratified Kaplan-Meier fit.")
km_groups <- sub("^PAM50=", "", km_names)
if (!all(km_groups %in% names(subtype_colors))) stop("Unexpected KM strata: ", paste(km_groups, collapse = ", "))
logrank_file <- step(7, "PAM50_LogRank.csv")
logrank_text <- ""
if (file.exists(logrank_file)) {
  test <- read.csv(logrank_file)
  p_col <- intersect(c("P_value", "P_Value"), names(test))
  if (length(p_col) && nrow(test) && is.finite(as.numeric(test[[p_col[1]]][1]))) {
    logrank_text <- paste0("Overall log-rank p = ", signif(as.numeric(test[[p_col[1]]][1]), 3))
  }
}
draw_km <- function() {
  graphics::plot(km_fit, col = unname(subtype_colors[km_groups]), lwd = 2.2,
                 mark.time = TRUE, xscale = 365.25, xlab = "Time since diagnosis (years)",
                 ylab = "Overall survival probability", main = "TCGA-BRCA: survival by PAM50 subtype")
  graphics::legend("bottomleft", legend = km_groups, col = unname(subtype_colors[km_groups]),
                   lwd = 2.2, bty = "n")
  if (nzchar(logrank_text)) graphics::mtext(logrank_text, side = 3, line = 0.3, cex = 0.85)
}
grDevices::png(file.path(figdir, "Figure14_KM_PAM50.png"), width = 2700, height = 1800, res = 300)
tryCatch(draw_km(), finally = grDevices::dev.off())
grDevices::pdf(file.path(figdir, "Figure14_KM_PAM50.pdf"), width = 9, height = 6, useDingbats = FALSE)
tryCatch(draw_km(), finally = grDevices::dev.off())
register_figure("Figure14_KM_PAM50")

# 12.9 Figure 15: FINAL corrected Cox forest plot (NOT the outdated Step08 model).
cox <- cox[match(gene_order, cox$Gene), , drop = FALSE]
cox$Gene <- factor(cox$Gene, levels = rev(gene_order))
cox$display <- sprintf("HR %.2f (%.2f-%.2f); FDR %.3f", cox$HR, cox$CI_Lower, cox$CI_Upper, cox$FDR)
label_x <- max(cox$CI_Upper) * 1.15
p15 <- ggplot2::ggplot(cox, ggplot2::aes(y = Gene, x = HR)) +
  ggplot2::geom_vline(xintercept = 1, colour = "#777777", linetype = "dashed") +
  ggplot2::geom_segment(ggplot2::aes(x = CI_Lower, xend = CI_Upper,
                                      y = Gene, yend = Gene), linewidth = 0.9, colour = "#343434") +
  ggplot2::geom_point(size = 3.3, colour = "#2166AC") +
  ggplot2::geom_text(ggplot2::aes(x = label_x, label = display),
                     hjust = 0, size = 3.1, colour = "#333333") +
  ggplot2::scale_x_log10(limits = c(min(cox$CI_Lower) * 0.88, label_x * 3.0)) +
  ggplot2::labs(title = "Selected cell-cycle genes and overall survival",
                subtitle = "Corrected Cox models: stage-stratified, age spline (3 df), PAM50-adjusted",
                x = "Hazard ratio per +1 log2-CPM (logarithmic scale)", y = NULL,
                caption = "Separate model for each gene; 562 patients, 63 deaths. No FDR-significant associations.") +
  theme_pub() + ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0))
save_gg(p15, "Figure15_Corrected_Cox_Forest", 11.8, 5.8)

# 12.10 Figure 16: descriptive top-30 DEG subtype-mean expression heatmap.
# Loads filtered log2-CPM already saved in Step03; no re-normalisation.
log_file <- step(3, "TMM_Log2CPM.rds")
meta_file <- step(2, "Matched_Metadata.rds")
if (file.exists(log_file) && file.exists(meta_file)) {
  logCPM <- readRDS(log_file)
  meta <- readRDS(meta_file)
  stopifnot(all(meta$sample_id %in% colnames(logCPM)))
  b <- must_csv(step(4, "Basal_vs_LumA_All_Genes.csv"),
                c("Gene_ID", "logFC", "adj.P.Val"))
  b <- b[is.finite(b$adj.P.Val) & b$adj.P.Val < 0.05 &
           abs(b$logFC) >= 1, , drop = FALSE]
  b <- b[order(b$adj.P.Val), , drop = FALSE]
  ids <- head(unique(b$Gene_ID[b$Gene_ID %in% rownames(logCPM)]), 30)
  if (length(ids) >= 5L) {
    expr <- logCPM[ids, , drop = FALSE]
    means <- vapply(subtypes, function(group) {
      sample_ids <- meta$sample_id[as.character(meta$PAM50) == group]
      if (!length(sample_ids)) stop("No samples for subtype: ", group)
      rowMeans(expr[, sample_ids, drop = FALSE])
    }, numeric(length(ids)))
    rownames(means) <- sub("\\.[0-9]+$", "", ids)
    z <- t(scale(t(means)))
    z[!is.finite(z)] <- 0
    heat <- as.data.frame(as.table(z), stringsAsFactors = FALSE)
    names(heat) <- c("Gene_ID", "Subtype", "Row_Z")
    heat$Subtype <- factor(heat$Subtype, levels = subtypes)
    heat$Gene_ID <- factor(heat$Gene_ID, levels = rev(rownames(means)))
    p16 <- ggplot2::ggplot(heat, ggplot2::aes(x = Subtype, y = Gene_ID, fill = Row_Z)) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.28) +
      ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
      ggplot2::labs(title = "Top 30 Basal-vs-Luminal A DEGs: subtype expression",
                    subtitle = "Within-gene z-scores of subtype mean log2-CPM; descriptive only",
                    x = NULL, y = "Ensembl gene ID", fill = "Row z-score") + theme_pub() +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7.5))
    save_gg(p16, "Figure16_Top30_Subtype_Expression_Heatmap", 7.8, 9.5)
    write.csv(heat, file.path(tabdir, "Table12_Top30_Expression_RowZ.csv"), row.names = FALSE)
  } else warning("Too few top Basal DEGs in saved expression matrix for top-30 heatmap.")
  rm(logCPM, expr)
  invisible(gc())
} else warning("Optional top-30 expression heatmap skipped: Step02/03 RDS not found.")

# 12.11 Copy scientific tables from original completed analyses.
copy_table(step(4, "DEG_Summary.csv"), "Table01_DEG_Summary.csv")
copy_table(step(5, "CellCycle_DEG_Summary.csv"), "Table02_CellCycle_DEG_Summary.csv")
copy_table(step(6, "Enrichment_Summary.csv"), "Table03_Enrichment_Summary.csv")
copy_table(step(10, "Six_Gene_FoldChange_and_Direction.csv"), "Table04_Six_Gene_Expression_Directions.csv")
copy_table(cox_file, "Table05_Corrected_Cox_Results.csv")
copy_table(step(7, "Six_Gene_Kaplan_Meier.csv"), "Table06_Six_Gene_KM.csv")
copy_table(file.path(root, "Step10", "Step11_Final_Validation", "Step11_Final_Influence_Summary.csv"),
           "Table07_Step11_Influence_Summary.csv", required = FALSE)
copy_table(file.path(root, "Step10", "Step11_Final_Validation", "Step11_Corrected_PH_Summary.csv"),
           "Table08_Step11_PH_Summary.csv", required = FALSE)
copy_table(step(9, "Top_10_GO_Per_Comparison.csv"), "Table09_Top10_GO.csv", required = FALSE)
copy_table(step(9, "Top_10_KEGG_Per_Comparison.csv"), "Table10_Top10_KEGG.csv", required = FALSE)

# 12.12 Cohort table, calculated from saved metadata and survival audit.
meta <- readRDS(step(2, "Matched_Metadata.rds"))
audit_path <- step(7, "Survival_Data_Audit.csv")
audit <- must_csv(audit_path, c("PAM50", "event", "valid_survival"))
cohort <- data.frame(PAM50 = subtypes,
                     Primary_Tumours = vapply(subtypes, function(s) sum(as.character(meta$PAM50) == s), integer(1)),
                     Valid_Survival = vapply(subtypes, function(s) sum(audit$PAM50 == s & audit$valid_survival, na.rm = TRUE), integer(1)),
                     Deaths = vapply(subtypes, function(s) sum(audit$PAM50 == s & audit$valid_survival & audit$event == 1, na.rm = TRUE), integer(1)))
cohort$Censored <- cohort$Valid_Survival - cohort$Deaths
write.csv(cohort, file.path(tabdir, "Table11_Cohort_PAM50_Survival.csv"), row.names = FALSE)

# 12.13 Final inventory and reproducibility log.
outputs <- list.files(out, recursive = TRUE, full.names = TRUE)
outputs <- outputs[file.info(outputs)$isdir %in% FALSE]
outputs <- outputs[!grepl("Step12_Output_Manifest\\.csv$", outputs)]
manifest <- data.frame(File = substring(gsub("\\\\", "/", outputs),
                                       nchar(gsub("\\\\", "/", out)) + 2L),
                       Bytes = file.info(outputs)$size,
                       MD5 = unname(tools::md5sum(outputs)))
write.csv(manifest, file.path(out, "Step12_Output_Manifest.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "Step12_Session_Info.txt"))
cat("\nSTEP 12 COMPLETE\nFigures generated: ", length(figure_registry),
    "\nFigure files: ", length(list.files(figdir)),
    "\nTables: ", length(list.files(tabdir)),
    "\nOutput folder: ", out, "\n", sep = "")
cat("\nFigures created:\n"); print(figure_registry)
