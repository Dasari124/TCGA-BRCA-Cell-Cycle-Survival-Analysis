# ============================================================================
# TCGA-BRCA | STEP 13: REPORT EVIDENCE INVENTORY AND VALIDATION
# Reads existing Step02-12 results. Does not rerun biology or write reflection.
# R >= 4.1; base R and survival for checking saved Cox models.
# ============================================================================

project_dir <- "D:/DOWNLOADS/amurtha"
root <- file.path(project_dir, "CompletePipeline_Results")
s12 <- file.path(root, "Step12_Final_Report")
figdir <- file.path(s12, "Figures")
tabdir <- file.path(s12, "Tables")
step13 <- file.path(root, "Step13_Evidence_Audit")
dir.create(step13, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(figdir) || !dir.exists(tabdir)) {
  stop("Step 12 Figures or Tables folder not found. Run Step 12 first: ", s12)
}

contrasts <- c("Basal_vs_LumA", "LumB_vs_LumA", "Her2_vs_LumA")
genes <- c("CCNE1", "CDC20", "AURKB", "PLK1", "FOXM1", "HJURP")
step_file <- function(n, filename) file.path(root, sprintf("Step%02d", n), filename)

expected_figures <- c(
  "Figure01_PCA_PAM50", "Figure02_DEG_Up_Down_Counts",
  "Figure03_CellCycle_Up_Down_Counts", "Figure04_Volcano_Basal_vs_LumA",
  "Figure05_Volcano_LumB_vs_LumA", "Figure06_Volcano_Her2_vs_LumA",
  "Figure07_Six_Genes_LogFC_Heatmap", "Figure08_GO_BP_Basal_vs_LumA",
  "Figure09_GO_BP_LumB_vs_LumA", "Figure10_GO_BP_Her2_vs_LumA",
  "Figure11_KEGG_Basal_vs_LumA", "Figure12_KEGG_LumB_vs_LumA",
  "Figure13_KEGG_Her2_vs_LumA", "Figure14_KM_PAM50",
  "Figure15_Corrected_Cox_Forest", "Figure16_Top30_Subtype_Expression_Heatmap"
)
expected_tables <- c(
  "Table01_DEG_Summary.csv", "Table02_CellCycle_DEG_Summary.csv",
  "Table03_Enrichment_Summary.csv", "Table04_Six_Gene_Expression_Directions.csv",
  "Table05_Corrected_Cox_Results.csv", "Table06_Six_Gene_KM.csv",
  "Table07_Step11_Influence_Summary.csv", "Table08_Step11_PH_Summary.csv",
  "Table09_Top10_GO.csv", "Table10_Top10_KEGG.csv",
  "Table11_Cohort_PAM50_Survival.csv", "Table12_Top30_Expression_RowZ.csv"
)

# Record all checks without stopping the full audit after one failed check.
checks <- list()
record <- function(name, status, detail) {
  checks[[length(checks) + 1L]] <<- data.frame(
    Check = name, Status = status, Detail = as.character(detail),
    stringsAsFactors = FALSE
  )
  cat(sprintf("%-8s %-44s %s\n", status, name, detail))
}
run_check <- function(name, fn) {
  tryCatch({
    x <- fn()
    if (is.null(x)) x <- list(ok = TRUE, detail = "Verified")
    if (is.logical(x) && length(x) == 1) x <- list(ok = x, detail = "")
    record(name, if (isTRUE(x$ok)) "PASS" else "REVIEW", x$detail)
  }, error = function(e) record(name, "FAIL", conditionMessage(e)))
}
result <- function(ok, detail) list(ok = isTRUE(ok), detail = detail)
read_required <- function(file, columns = character()) {
  if (!file.exists(file)) stop("Missing file: ", file)
  x <- read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  absent <- setdiff(columns, names(x))
  if (length(absent)) stop("Missing columns in ", basename(file), ": ", paste(absent, collapse = ", "))
  x
}
num <- function(x) suppressWarnings(as.numeric(x))
maxdiff <- function(a, b) if (length(a) == 0) 0 else max(abs(a - b))

# 13.1 Physical file integrity: 16 figures x PNG/PDF + 12 tables.
figure_inventory <- do.call(rbind, lapply(expected_figures, function(name) {
  do.call(rbind, lapply(c("png", "pdf"), function(ext) {
    f <- file.path(figdir, paste0(name, ".", ext))
    info <- file.info(f)
    data.frame(Figure = name, Format = toupper(ext), File = f,
               Exists = file.exists(f), Bytes = if (file.exists(f)) info$size else NA_real_)
  }))
}))
table_inventory <- do.call(rbind, lapply(expected_tables, function(name) {
  f <- file.path(tabdir, name)
  data.frame(Table = name, File = f, Exists = file.exists(f),
             Bytes = if (file.exists(f)) file.info(f)$size else NA_real_)
}))
write.csv(figure_inventory, file.path(step13, "Step13_Figure_Inventory.csv"), row.names = FALSE)
write.csv(table_inventory, file.path(step13, "Step13_Table_Inventory.csv"), row.names = FALSE)

run_check("16 figures in PNG and PDF", function() {
  good <- figure_inventory$Exists & is.finite(figure_inventory$Bytes) & figure_inventory$Bytes > 100
  result(length(good) == 32L && all(good), paste(sum(good), "/ 32 files present and nonempty"))
})
run_check("12 scientific tables", function() {
  good <- table_inventory$Exists & is.finite(table_inventory$Bytes) & table_inventory$Bytes > 0
  result(length(good) == 12L && all(good), paste(sum(good), "/ 12 tables present and nonempty"))
})
run_check("Figure 15 corrected Cox source", function() {
  d <- read_required(file.path(tabdir, "Table05_Corrected_Cox_Results.csv"),
                     c("Gene", "HR", "CI_Lower", "CI_Upper", "P_Value", "FDR", "Patients", "Events"))
  result(setequal(d$Gene, genes) && nrow(d) == 6, "Contains all six corrected gene models")
})

# 13.2 Verify cohort statistics and selected DEGs.
run_check("Molecular subtype PCA cohort", function() {
  pca <- read_required(step_file(3, "PCA_Sample_Coordinates.csv"), c("PAM50", "PC1", "PC2"))
  ok <- nrow(pca) == 584L && all(is.finite(num(pca$PC1))) &&
        all(is.finite(num(pca$PC2))) &&
        all(as.character(pca$PAM50) %in% c("LumA", "LumB", "Her2", "Basal"))
  result(ok, paste(nrow(pca), "PCA samples; finite coordinates"))
})
run_check("DEG summary internal counts", function() {
  d <- read_required(file.path(tabdir, expected_tables[1]), c("Comparison", "Tested", "Selected", "Up", "Down"))
  d <- d[match(contrasts, d$Comparison), , drop = FALSE]
  ok <- all(!is.na(d$Comparison)) && all(num(d$Up) + num(d$Down) == num(d$Selected)) &&
        identical(as.integer(d$Selected), c(6159L, 1415L, 3511L)) &&
        all(num(d$Tested) == 26758)
  result(ok, paste("Selected DEGs:", paste(d$Comparison, d$Selected, collapse = "; ")))
})
run_check("DEG summary agrees with gene-level tables", function() {
  s <- read_required(file.path(tabdir, expected_tables[1]), c("Comparison", "Selected", "Up", "Down"))
  issues <- character()
  for (cmp in contrasts) {
    d <- read_required(step_file(4, paste0(cmp, "_All_Genes.csv")), c("logFC", "adj.P.Val"))
    q <- num(d$adj.P.Val); fc <- num(d$logFC)
    up <- sum(is.finite(q) & q < 0.05 & is.finite(fc) & fc >= 1)
    down <- sum(is.finite(q) & q < 0.05 & is.finite(fc) & fc <= -1)
    ref <- s[s$Comparison == cmp, , drop = FALSE]
    if (nrow(ref) != 1L || up != ref$Up || down != ref$Down || up + down != ref$Selected)
      issues <- c(issues, cmp)
  }
  result(!length(issues), if (length(issues)) paste("Discrepancies:", paste(issues, collapse = ", ")) else "All three DEG summaries reproduce FDR and |log2FC| thresholds")
})
run_check("Cell-cycle DEG consistency", function() {
  cc <- read_required(file.path(tabdir, expected_tables[2]), c("Comparison", "CellCycle_Selected", "Up", "Down"))
  ds <- read_required(file.path(tabdir, expected_tables[1]), c("Comparison", "Selected"))
  idx <- match(cc$Comparison, ds$Comparison)
  ok <- nrow(cc) == 3L && all(!is.na(idx)) &&
    all(num(cc$CellCycle_Selected) == num(cc$Up) + num(cc$Down)) &&
    all(num(cc$CellCycle_Selected) <= num(ds$Selected[idx]))
  result(ok, paste("Cell-cycle DEG counts:", paste(cc$Comparison, cc$CellCycle_Selected, collapse = "; ")))
})
run_check("GO/KEGG enrichment consistency", function() {
  summary <- read_required(file.path(tabdir, expected_tables[3]), c("Comparison", "GO_BP_Terms", "KEGG_Pathways"))
  mismatches <- character()
  for (cmp in contrasts) for (db in c("GO_BP", "KEGG")) {
    d <- read_required(step_file(6, paste0(cmp, "_", db, ".csv")), c("p.adjust"))
    n <- sum(is.finite(num(d$p.adjust)) & num(d$p.adjust) < 0.05)
    ref <- summary[summary$Comparison == cmp, , drop = FALSE]
    col <- if (db == "GO_BP") "GO_BP_Terms" else "KEGG_Pathways"
    if (nrow(ref) != 1L || n != num(ref[[col]])) mismatches <- c(mismatches, paste(cmp, db))
  }
  result(!length(mismatches), if (length(mismatches)) paste("Check:", paste(mismatches, collapse = "; ")) else "Six enrichment counts agree with saved FDR < 0.05 tables")
})
run_check("Six-gene differential expression matrix", function() {
  d <- read_required(file.path(tabdir, expected_tables[4]), c("Comparison", "Gene", "logFC", "FDR"))
  key <- paste(d$Comparison, d$Gene)
  required <- as.vector(outer(contrasts, genes, paste))
  ok <- nrow(d) == 18L && !anyDuplicated(key) && setequal(key, required) &&
    all(is.finite(num(d$logFC))) && all(is.finite(num(d$FDR))) &&
    all(num(d$FDR) >= 0 & num(d$FDR) <= 1)
  result(ok, paste(nrow(d), "unique gene-by-contrast results"))
})


run_check("Six-gene effects agree with DEG sources", function() {
  d <- read_required(file.path(tabdir, expected_tables[4]),
    c("Comparison", "Gene", "Ensembl", "logFC", "FDR", "Direction"))
  mismatches <- character()
  for (cmp in contrasts) {
    tab <- read_required(step_file(4, paste0(cmp, "_All_Genes.csv")),
      c("Ensembl_Clean", "logFC", "adj.P.Val"))
    selected <- d[d$Comparison == cmp, , drop = FALSE]
    index <- match(selected$Ensembl, tab$Ensembl_Clean)
    if (anyNA(index)) {
      mismatches <- c(mismatches, paste(cmp, "missing Ensembl ID"))
      next
    }
    fc_err <- maxdiff(num(selected$logFC), num(tab$logFC[index]))
    q_err <- maxdiff(num(selected$FDR), num(tab$adj.P.Val[index]))
    predicted <- ifelse(num(selected$FDR) < 0.05 & num(selected$logFC) >= 1, "Up",
                        ifelse(num(selected$FDR) < 0.05 & num(selected$logFC) <= -1,
                               "Down", "Not_selected"))
    if (fc_err > 1e-6 || q_err > 1e-6 || any(selected$Direction != predicted))
      mismatches <- c(mismatches, cmp)
  }
  result(!length(mismatches), if (length(mismatches))
    paste("Review:", paste(mismatches, collapse = "; "))
    else "All 18 expression values, FDR values and direction labels match Step04")
})

# 13.3 Survival: reconcile distinct denominators and corrected models.
run_check("Survival cohort statistics", function() {
  audit <- read_required(step_file(7, "Survival_Data_Audit.csv"), c("event", "valid_survival", "PAM50"))
  valid <- as.character(audit$valid_survival) %in% c("TRUE", "T", "1")
  deaths <- sum(num(audit$event[valid]) == 1L, na.rm = TRUE)
  result(sum(valid) == 572L && deaths == 67L,
         paste("Valid survival:", sum(valid), "deaths:", deaths, "; distinct from corrected Cox cohort (562 / 63)"))
})
run_check("Figure 14 saved PAM50 KM model", function() {
  f <- step_file(7, "PAM50_KM_Model.rds")
  if (!requireNamespace("survival", quietly = TRUE)) stop("Please install survival package")
  km <- readRDS(f)
  result(inherits(km, "survfit") && length(km$strata) == 4L,
         paste("Four PAM50 survival strata:", paste(names(km$strata), collapse = ", ")))
})
cox <- tryCatch(read_required(file.path(tabdir, expected_tables[5]),
                   c("Gene", "HR", "CI_Lower", "CI_Upper", "P_Value", "FDR", "Patients", "Events")), error = function(e) NULL)
run_check("Corrected Cox estimates, FDR and CI", function() {
  if (is.null(cox)) stop("Corrected Cox results table cannot be read")
  d <- cox[match(genes, cox$Gene), , drop = FALSE]
  ok <- nrow(cox) == 6L && !anyNA(d$Gene) && !anyDuplicated(d$Gene) &&
    all(num(d$HR) > 0) && all(num(d$CI_Lower) > 0) &&
    all(num(d$CI_Lower) < num(d$HR) & num(d$HR) < num(d$CI_Upper)) &&
    all(num(d$Patients) == 562) && all(num(d$Events) == 63) &&
    all(is.finite(num(d$P_Value))) &&
    maxdiff(num(d$FDR), p.adjust(num(d$P_Value), method = "BH")) < 1e-6
  result(ok, "Six HR/CI/FDR values, 562 patients and 63 deaths verified")
})
run_check("Cox plot sourced from corrected RDS", function() {
  if (is.null(cox)) stop("Corrected Cox table unavailable")
  if (!requireNamespace("survival", quietly = TRUE)) stop("Please install survival package")
  f <- file.path(root, "Step10", "Corrected_Cox_Models", "Corrected_Cox_Fitted_Models.rds")
  m <- readRDS(f)
  if (!all(genes %in% names(m))) stop("Fitted models missing genes")
  differences <- vapply(genes, function(g) {
    tab <- cox[cox$Gene == g, , drop = FALSE]
    if (nrow(tab) != 1) stop("Incorrect gene row count for ", g)
    abs(exp(unname(stats::coef(m[[g]])["expression"])) - num(tab$HR))
  }, numeric(1))
  ok <- all(is.finite(differences)) && max(differences) < 1e-5
  result(ok, paste("Max HR difference vs fitted models:", signif(max(differences), 3)))
})
run_check("Corrected model inference", function() {
  if (is.null(cox)) stop("Corrected Cox table unavailable")
  n <- sum(num(cox$FDR) < 0.05, na.rm = TRUE)
  result(n == 0L, paste(n, "of 6 FDR-significant genes; revise interpretation if nonzero"))
})
run_check("Step11 influence and PH stability", function() {
  inf <- read_required(file.path(tabdir, expected_tables[7]),
      c("Gene", "Completed_Refits", "Stability_Status", "Original_HR"))
  ph <- read_required(file.path(tabdir, expected_tables[8]), c("Gene", "Gene_PH_P", "Global_PH_P"))
  if (is.null(cox)) stop("Corrected Cox table unavailable")
  ic <- inf[match(genes, inf$Gene),,drop=FALSE]
  pp <- ph[match(genes, ph$Gene),,drop=FALSE]
  cox_sorted <- cox[match(genes, cox$Gene),,drop=FALSE]
  ok <- all(!is.na(ic$Gene)) && all(!is.na(pp$Gene)) &&
    all(num(ic$Completed_Refits) == 5) &&
    all(ic$Stability_Status == "No_Large_Shift_Detected") &&
    all(num(pp$Gene_PH_P) >= 0.05) && all(num(pp$Global_PH_P) >= 0.05) &&
    maxdiff(num(ic$Original_HR), num(cox_sorted$HR)) < 1e-5
  result(ok, "30/30 individual refits, no influence flag or gene/global PH p < 0.05")
})
run_check("Table 11 cohort matches survival audit", function() {
  t <- read_required(file.path(tabdir, expected_tables[11]),
     c("PAM50", "Primary_Tumours", "Valid_Survival", "Deaths", "Censored"))
  ok <- nrow(t) == 4L && sum(num(t$Primary_Tumours)) == 584 &&
    sum(num(t$Valid_Survival)) == 572 && sum(num(t$Deaths)) == 67 &&
    all(num(t$Valid_Survival) == num(t$Deaths) + num(t$Censored))
  result(ok, paste("584 primary,",sum(num(t$Valid_Survival)),"survival,",sum(num(t$Deaths)),"events"))
})

# 13.4 Source-to-appendix evidence register (technical, not narrative reflection).
evidence <- data.frame(
  Research_Area = c(
    "Dataset/QC", "Differential expression", "Differential expression", "Cell cycle",
    "Cell cycle", "Functional enrichment", "Functional enrichment", "Survival",
    "Survival", "Model validation", "Reproducibility"
  ),
  Learning_Agreement_Milestone = c(2,2,2,2,2,3,3,4,4,5,5),
  Main_Figure = c(
    "Figure01_PCA_PAM50", "Figure02_DEG_Up_Down_Counts", "Figure04-06 Volcano",
    "Figure03_CellCycle_Up_Down_Counts", "Figure07_Six_Genes_LogFC_Heatmap",
    "Figure08-10 GO BP", "Figure11-13 KEGG", "Figure14_KM_PAM50",
    "Figure15_Corrected_Cox_Forest", "Step11 diagnostic contact sheets", "Not applicable"
  ),
  Supporting_Tables = c(
    "Table11", "Table01", "Table01", "Table02", "Table04; Table12",
    "Table03; Table09", "Table03; Table10", "Table06; Table11",
    "Table05", "Table07; Table08", "Step12 and Step13 manifests"
  ),
  Interpretation_Limit = c(
    "Unequal subtype sizes; PCA descriptive",
    "FDR < 0.05 AND |log2FC| >= 1",
    "Volcano plot y-axis capped at 30 for display",
    "Cell-cycle annotation scope must be stated",
    "Expression differences are not prognostic evidence",
    "GO terms overlap; no proof of activation",
    "KEGG over-representation does not establish activation",
    "KM tests are exploratory and median-split",
    "Six separate corrected Cox models; no FDR-significant genes",
    "Only five influential observations per gene tested individually",
    "Audit logs and journal evidence must be retained"
  ),
  stringsAsFactors = FALSE
)
write.csv(evidence, file.path(step13, "Step13_Evidence_Register.csv"), row.names = FALSE)

# Inventory checksum for provenance (source outputs only; not recursively hash raw counts).
src_files <- c(figure_inventory$File[figure_inventory$Exists],
               table_inventory$File[table_inventory$Exists])
manifest <- data.frame(
  File = gsub("\\\\", "/", substring(src_files, nchar(s12) + 2L)),
  Bytes = file.info(src_files)$size,
  MD5 = unname(tools::md5sum(src_files)),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(step13, "Step13_Source_Manifest.csv"), row.names = FALSE)

checks_df <- do.call(rbind, checks)
write.csv(checks_df, file.path(step13, "Step13_Validation_Checks.csv"), row.names = FALSE)

# Short human-readable audit summary, not a drafted reflective submission.
summary_lines <- c(
  "STEP 13 - TCGA-BRCA RESEARCH EVIDENCE AUDIT",
  "========================================",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  paste("PASS:", sum(checks_df$Status == "PASS")),
  paste("REVIEW:", sum(checks_df$Status == "REVIEW")),
  paste("FAIL:", sum(checks_df$Status == "FAIL")),
  "",
  "IMPORTANT SCIENTIFIC DISTINCTIONS",
  "584 primary RNA-seq samples; 572 survival-eligible patients with 67 deaths;",
  "562 stage/age-complete patients with 63 deaths in corrected Cox models.",
  "Six separate Cox models are not a combined prognostic signature.",
  "No FDR-significant gene-specific survival association in corrected results.",
  "Inspect legibility and figure captions visually; this script cannot check clipping.",
  "",
  "ASSESSMENT BRIEF CONSTRAINTS",
  "Reflective assessment must be written independently without AI.",
  "Include internship research output and personal learning agreement as evidence.",
  "Use a Word document and the required title-page AI declaration.",
  "",
  "ISSUES REQUIRING ATTENTION",
  if (any(checks_df$Status != "PASS"))
    paste0(checks_df$Status[checks_df$Status != "PASS"], ": ",
           checks_df$Check[checks_df$Status != "PASS"], " - ",
           checks_df$Detail[checks_df$Status != "PASS"])
  else "No automated consistency problems detected.",
  "",
  "This audit verifies file existence and selected numerical relationships,",
  "not biological validity, external validation, visual accuracy, or the reflection."
)
writeLines(summary_lines, file.path(step13, "Step13_Audit_Summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(step13, "Step13_Session_Info.txt"))

cat("\n===============================================\n")
cat("STEP 13 COMPLETE - REPORT EVIDENCE AUDIT\n")
cat("===============================================\n")
cat("PASS:", sum(checks_df$Status == "PASS"), "\n")
cat("REVIEW:", sum(checks_df$Status == "REVIEW"), "\n")
cat("FAIL:", sum(checks_df$Status == "FAIL"), "\n")
cat("Figures:", sum(figure_inventory$Exists), "/ 32\n")
cat("Tables:", sum(table_inventory$Exists), "/ 12\n")
cat("Audit folder:", step13, "\n")
print(checks_df, row.names = FALSE, right = FALSE)
cat("\nSTEP 13 GENERATED FILES:\n")
print(list.files(step13))
