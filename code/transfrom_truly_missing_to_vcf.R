# filter for good snp-s for each scaffold and transform to vcf.

# libraries ----
.libPaths(c("/users/kkaszap/R/x86_64-pc-linux-gnu-library/4.4", .libPaths()))
library(rhdf5)
library(SNPRelate)
library(tidyverse)

# paths ----
scaffolds_home <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/truly_missing_inference/snipar_folders"

goodsnps_home <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/new_test/accuracy_per_snp_summaries/below_0_25_mad_snps"

diy_vcfs_dir <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/truly_missing_inference/diy_vcfs"
if (!dir.exists(diy_vcfs_dir)) {dir.create(diy_vcfs_dir, recursive = TRUE)}

ref_vcf_dir <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/AllSwiss_vcf/scaffold_vcfs_with_snpid"
out_tsv_dir <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/AllSwiss_vcf/scaffold_variants_tsv"
if (!dir.exists(out_tsv_dir)) dir.create(out_tsv_dir, recursive = TRUE)

females_list <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/truly_missing_inference/females_to_keep.csv"
males_list <- "/work/FAC/FBM/DEE/jgoudet/barn_owl/kkaszap/snipar/truly_missing_inference/males_to_keep.csv"

# read in superscaffolds ----

# scaffold id extractor bc of dif file formats
get_scaffold_id <- function(x) {sub("(_chr_1.*$)|(_filtered.*$)", "", x)}

# slurm array id
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
if (is.na(task_id)) stop("No SLURM_ARRAY_TASK_ID found")

scaffolds <- list.dirs(scaffolds_home, recursive = FALSE, full.names = TRUE)
scaffolds <- scaffolds[grepl("^Super-Scaffold_", basename(scaffolds))]

if (task_id > length(scaffolds)) stop("more tasks than scaffolds")

scaffold_dir <- scaffolds[task_id]
folder_name <- basename(scaffold_dir)
scaffold_id <- get_scaffold_id(folder_name)

cat("currently on:", scaffold_id, "\n")

hdf_file <- list.files(scaffold_dir, pattern = "\\.hdf5$", full.names = TRUE)
if (length(hdf_file) == 0) {cat("No HDF5 for", scaffold_id, "\n")
  quit(save = "no")}

# read genotype matrix
DosMat <- h5read(hdf_file, "imputed_par_gts")
pos <- h5read(hdf_file, "pos")
ids <- h5read(hdf_file, "families")

DosMat <- as.matrix(DosMat)
colnames(DosMat)<- ids
rownames(DosMat)<- as.character(pos)

# keep only selected id-s -----
# first - only keep based on female id-s
females <- read.csv(females_list, header = TRUE)
males <- read.csv(males_list, header = TRUE)

# combine ids to keep
ids_to_keep <- union(as.character(females$RingId),as.character(males$family_id))

keep_cols <- colnames(DosMat) %in% ids_to_keep
cat("Keeping", sum(keep_cols), "of", ncol(DosMat), "individuals for", scaffold_id, "\n")
DosMat <- DosMat[, keep_cols, drop = FALSE]

# drop duplicates in case - keep 1st instance (this for the females for whom any dup inference is suitable)
DosMat <- DosMat[, !duplicated(colnames(DosMat)), drop = FALSE]

# fix the males
# rename male family_id -> real_male in DosMat colnames 
rename_map <- setNames(as.character(males$real_male), as.character(males$family_id))

colnames(DosMat) <- ifelse( colnames(DosMat) %in% names(rename_map),
  rename_map[colnames(DosMat)],
  colnames(DosMat))

cat("dosmat dimensions after changes and removals:\n")
cat(ncol(DosMat), "owls")

# write a list of id-s for security

# write id list for verification 
lists_dir <- file.path(scaffolds_home, "lists")
if (!dir.exists(lists_dir)) dir.create(lists_dir, recursive = TRUE)

write.csv(data.frame(id = colnames(DosMat)),file = file.path(lists_dir, paste0(scaffold_id, "_ids.csv")),
row.names = FALSE)

# keep only selected snp-s----
keep_snps_file <- file.path(goodsnps_home, paste0("snps_below_025_", scaffold_id, ".csv"))

if (!file.exists(keep_snps_file)) {stop("cant find snps to keep file for: ", scaffold_id)}

rownames(DosMat) <- as.numeric(rownames(DosMat)) # idk why i needed them character at any point...
snps_to_keep <- read.csv(keep_snps_file)$SNP
DosMat <- DosMat[rownames(DosMat) %in% snps_to_keep, , drop = FALSE]

cat("matrix dimensions after filtering for good snp-s:\n")
cat(nrow(DosMat), "SNPs x", ncol(DosMat), "samples\n")

# convert to vcf----
# first make tsv for variants JUST IN CASE, I ALREADY DID THIS-----
# scaffold-specific VCF (gzipped)
vcf_file <- file.path(ref_vcf_dir, paste0(scaffold_id, ".vcf.gz"))

if (!file.exists(vcf_file)) {stop("VCF not found for scaffold: ", scaffold_id)}

# output
tsv_file <- file.path(out_tsv_dir, paste0(scaffold_id, "_variants.tsv"))

if (file.exists(tsv_file)) {
  cat("we already made a TSV for scaffold", scaffold_id, "-> skipping\n")} else {
    # read VCF and extract only first 5 columns
    variants <- read_tsv(vcf_file, comment = "##", col_types = cols()) %>%
      rename_with(~sub("^#", "", .x)) %>%
      select(CHROM, POS, ID, REF, ALT)
    # write scaffold-specific TSV
    write_tsv(variants, tsv_file)
    cat("made a TSV for scaffold", scaffold_id, "->", tsv_file, "\n")}

# and now make vcf -----

# scaffold-specific variants file (parent directory)
variants_file <- file.path(out_tsv_dir,paste0(scaffold_id, "_variants.tsv"))

if (!file.exists(variants_file)) { stop("Variants file not found for scaffold: ", scaffold_id)}

# read variants
variants <- read.table(variants_file, sep="\t", stringsAsFactors=FALSE, header=TRUE)
colnames(variants) <- c("CHROM","POS","ID","REF","ALT")

# convert POS to numeric for matching
variants$POS <- as.numeric(variants$POS)
rownames(DosMat) <- as.numeric(rownames(DosMat)) # should already be numeric

# keep only variants that are in good snps
common_snps <- variants$POS[variants$POS %in% rownames(DosMat)]
variants <- variants[variants$POS %in% common_snps, ]
DosMat_filtered <- DosMat[rownames(DosMat) %in% common_snps, , drop = FALSE]

# DIAGNOSTIC BLOCK -----
cat("Total SNPs in variants:", length(variants$POS), "\n")
cat("Total SNPs in DosMat:", nrow(DosMat), "\n")
cat("SNPs in common:", length(common_snps), "\n")
cat("SNPs dropped from variants:", length(variants$POS) - length(common_snps), "\n")
cat("SNPs dropped from DosMat:", nrow(DosMat) - length(common_snps), "\n")

not_in_dosmat <- setdiff(variants$POS, rownames(DosMat))
not_in_variants <- setdiff(rownames(DosMat), variants$POS)

cat("Example SNPs in variants but not in DosMat:\n")
print(head(not_in_dosmat))

cat("Example SNPs in DosMat but not in variants:\n")
print(head(not_in_variants))

# ------- END

# sort by position ... should already be !!
variants <- variants[order(variants$POS), ]
DosMat_filtered <- DosMat_filtered[order(as.numeric(rownames(DosMat_filtered))), ]

# check 
if (!all(as.character(variants$POS) == rownames(DosMat_filtered))) {
  message("ERROR: variants and DosMat_filtered row order mismatch for scaffold: ", scaffold_id)
  message("variants POS head: ", paste(head(variants$POS), collapse=", "))
  message("DosMat rownames head: ", paste(head(rownames(DosMat_filtered)), collapse=", "))
  stop("Row order mismatch — aborting.")
}

# round dosages to 0/1/2
dmat_round <- round(DosMat_filtered)

# create genotype matrix for VCF
gt <- matrix("./.", nrow=nrow(dmat_round), ncol=ncol(dmat_round))
gt[dmat_round == 0] <- "1/1"
gt[dmat_round == 1] <- "0/1"
gt[dmat_round == 2] <- "0/0"
rownames(gt) <- rownames(dmat_round)
colnames(gt) <- colnames(dmat_round)

# build VCF table
vcf_table <- data.frame(
  CHROM = variants$CHROM,
  POS = variants$POS,
  ID = variants$ID,
  REF = variants$REF,
  ALT = variants$ALT,
  QUAL = ".",
  FILTER = "PASS",
  INFO = ".",
  FORMAT = "GT",
  gt,
  stringsAsFactors = FALSE,
  check.names = FALSE)

# header lines
contig_ids <- unique(variants$CHROM)
sample_names <- colnames(gt)
header_line <- paste(c("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT", sample_names),collapse="\t")

vcf_file <- file.path(diy_vcfs_dir,paste0("diy_snipar_", scaffold_id, ".vcf"))

# write header
writeLines(c( "##fileformat=VCFv4.2",
              paste0("##contig=<ID=", contig_ids, ">"),
              "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
              header_line),vcf_file)

# write data
write.table(vcf_table,
            vcf_file,
            sep="\t",
            quote=FALSE,
            row.names=FALSE,
            col.names=FALSE,
            append=TRUE)

cat("diy VCF made for scaffold", scaffold_id, "with", nrow(vcf_table), "variants\n")

# bgzip and index -----
system(paste("bgzip -f", vcf_file))
system(paste("tabix -p vcf", paste0(vcf_file, ".gz")))
cat("bgzipped and indexed VCF for", scaffold_id, "\n")