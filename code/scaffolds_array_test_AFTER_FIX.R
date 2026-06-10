# 2026 jan-feb
# inspect accuracy of snipar imputed genotypes.

# libraries ----
.libPaths(c("/users/kkaszap/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
library(rhdf5)
library(SNPRelate)
library(tidyverse)

# step 1 - check scaffold folder
# ---------- paths ----------
scaffolds_home <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/test_on_all_scaffolds/inferred_genotypes_by_scaffold"
vcf_home <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/test_on_all_scaffolds/scaffold_vcfs_filtered"
gds_home <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/test_on_all_scaffolds/per_scaffold_gds_files"

# scaffold id extractor
get_scaffold_id <- function(x) {
  sub("(_no_mum_chr_1.*$)|(_filtered.*$)", "", x)
}

# SLURM array id
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(task_id)) stop("No SLURM_ARRAY_TASK_ID found")

scaffolds <- list.dirs(scaffolds_home, recursive = FALSE, full.names = TRUE)
scaffolds <- scaffolds[grepl("^Super-Scaffold_", basename(scaffolds))]

if (task_id > length(scaffolds)) stop("Task ID exceeds number of scaffolds")

scaffold_dir <- scaffolds[task_id]
folder_name <- basename(scaffold_dir)
scaffold_id <- get_scaffold_id(folder_name)

cat("Processing:", scaffold_id, "\n")

# ---- check HDF5 ----
hdf_file <- list.files(scaffold_dir, pattern = "\\.hdf5$", full.names = TRUE)

if (length(hdf_file) == 0) {
  cat("No HDF5 for", scaffold_id, "\n")
  quit(save = "no")
}

DosMat <- h5read(hdf_file, "imputed_par_gts")
pos    <- h5read(hdf_file, "pos")
ids    <- h5read(hdf_file, "families")

DosMat <- as.matrix(DosMat)
colnames(DosMat) <- as.character(ids)
rownames(DosMat) <- as.character(pos)

# EXCLUDE SAMPLE IDS (before any analysis)
exclude_ids <- read.csv(
  "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/test_on_all_scaffolds/sample_ids_ss1_vcf.txt",
  header = FALSE
)$V1

keep_cols <- setdiff(colnames(DosMat), exclude_ids)
DosMat <- DosMat[, keep_cols, drop = FALSE]

# ---- read matching GDS ----
gds_file <- file.path(gds_home, paste0(scaffold_id, ".gds"))

if (!file.exists(gds_file)) {
  stop("GDS file missing for ", scaffold_id)}

gds <- snpgdsOpen(gds_file)
real_gts <- t(snpgdsGetGeno(gds))

sample_ids_real_gts  <- read.gdsn(index.gdsn(gds, "sample.id"))
snp_positions_real_gts <- read.gdsn(index.gdsn(gds, "snp.position"))

colnames(real_gts) <- as.character(sample_ids_real_gts)
rownames(real_gts) <- as.character(snp_positions_real_gts)

# filter real_gts to same kept samples
real_gts <- real_gts[, colnames(real_gts) %in% keep_cols, drop = FALSE]

snpgdsClose(gds)

# sanity check
stopifnot(identical(rownames(DosMat), rownames(real_gts)))

# keep only samples that exist in both matrices
common_samples <- intersect(colnames(DosMat), colnames(real_gts))

cat("Samples in DosMat before filtering:", ncol(DosMat), "\n")
cat("Samples in real_gts:", ncol(real_gts), "\n")
cat("Common samples kept:", length(common_samples), "\n")

# subset both matrices to common samples
DosMat <- DosMat[, common_samples, drop = FALSE]
real_gts <- real_gts[, common_samples, drop = FALSE]

cat("Samples after filtering:", ncol(DosMat), "\n")

# -----accuracy ------
out_accuracy_dir <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/test_on_all_scaffolds/accuracy_summaries"

if (!dir.exists(out_accuracy_dir)) {
  dir.create(out_accuracy_dir, recursive = TRUE)}

scaffold_dir_out_accuracy <- file.path(out_accuracy_dir, scaffold_id)
if (!dir.exists(scaffold_dir_out_accuracy)) {
  dir.create(scaffold_dir_out_accuracy, recursive = TRUE)}

# diff matrix (after filtering)
diff_matrix <- DosMat - real_gts[rownames(DosMat), colnames(DosMat)]

# long comparison df (with NEW prefix outputs)
comparison_df_long <- data.frame(
  scaffold_id = scaffold_id,
  SNP = rep(rownames(DosMat), times = ncol(DosMat)),
  Sample = rep(colnames(DosMat), each = nrow(DosMat)),
  Predicted = as.vector(DosMat),
  Actual = as.vector(real_gts[rownames(DosMat), colnames(DosMat)]),
  abs_dif = as.vector(abs(diff_matrix)),
  stringsAsFactors = FALSE)

# save long df
write.csv(
  comparison_df_long,
  file = file.path(scaffold_dir_out_accuracy,
                   paste0("new_comparison_long_df_", scaffold_id, ".csv")),
  row.names = FALSE)

cat("long comparison df rows:", nrow(comparison_df_long), "\n")

# accuracy stats (matrix-based)
comparison_df_long$abs_dif <- abs(comparison_df_long$Predicted - comparison_df_long$Actual)
mean_abs_dif <- mean(comparison_df_long$abs_dif, na.rm = TRUE)
cat("mean abs dif:", mean_abs_dif, "\n")

# accuracy by SNP
accuracy_by_snp <- comparison_df_long %>%
  group_by(SNP = factor(SNP, levels = rownames(DosMat))) %>%
  summarise(
    mean_abs_dif = mean(abs_dif, na.rm = TRUE),
    n_non_na = sum(!is.na(abs_dif)),
    .groups = "drop")

# save CSV
write.csv(
  accuracy_by_snp,
  file = file.path(scaffold_dir_out_accuracy,
                   paste0("new_accuracy_by_snp_", scaffold_id, ".csv")),
  row.names = FALSE)

# SNP accuracy plot (NEW)
plot_snp_accuracy <- ggplot(accuracy_by_snp, aes(x = SNP, y = mean_abs_dif)) +
  geom_point(size = 0.6, alpha = 0.8) +
  theme_classic() +
  labs(
    title = paste0("SNP-wise mean absolute error: ", scaffold_id),
    x = "Position",
    y = "Mean absolute difference") +
  theme(axis.text.x = element_blank())

ggsave(
  filename = file.path(scaffold_dir_out_accuracy,
                       paste0("new_snp_accuracy_", scaffold_id, ".png")),
  plot = plot_snp_accuracy,
  dpi = 300,
  width = 8,
  height = 4
)

# individual accuracy
accuracy_by_ind <- comparison_df_long %>%
  group_by(Sample) %>%
  summarise(mean_abs_dif = mean(abs_dif, na.rm = TRUE), .groups = "drop")

write.csv(
  accuracy_by_ind,
  file = file.path(scaffold_dir_out_accuracy,
                   paste0("new_accuracy_by_individual_", scaffold_id, ".csv")),
  row.names = FALSE
)

plot_ind_accuracy <- ggplot(accuracy_by_ind, aes(x = Sample, y = mean_abs_dif)) +
  geom_bar(stat = "identity") +
  theme_classic() +
  labs(
    title = paste0("Individual-wise mean accuracy: ", scaffold_id),
    x = "Individual",
    y = "Mean Absolute Difference"
  ) +
  theme(axis.text.x = element_blank())

ggsave(
  filename = file.path(scaffold_dir_out_accuracy,
                       paste0("new_individual_accuracy_", scaffold_id, ".png")),
  plot = plot_ind_accuracy,
  dpi = 300,
  width = 8,
  height = 4
)

# scaffold summary
scaffold_summary <- comparison_df_long %>%
  summarise(
    scaffold_id = first(scaffold_id),
    mean_abs_dif = mean(abs_dif, na.rm = TRUE),
    median_abs_dif = median(abs_dif, na.rm = TRUE),
    n_snps = n_distinct(SNP),
    n_samples = n_distinct(Sample)
  )

write.csv(
  scaffold_summary,
  file = file.path(out_accuracy_dir,
                   paste0("new_scaffold_summary_", scaffold_id, ".csv")),
  row.names = FALSE
)