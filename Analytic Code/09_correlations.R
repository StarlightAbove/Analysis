### ============================================================
### 9. CORRELATIONS
### ============================================================
# Accuracy vs. Genomic Index / Genome Modified (bootstrap Spearman),
# and SNP vs. methylation agreement on both metrics.
#
# Requires outputs from: 04_genomic_index.R, 05_genome_modified.R, 07_accuracy.R
# Writes: results/Correlations/*.csv

# Shared setup: libraries, helper functions, case lists / bin sizes.
# Run with the working directory set to the analysis root (the folder
# containing LabData/, Outputs/ and results/), since all data paths
# are built from getwd().
source(paste0(getwd(), "/Analytic Code/00_setup.R"))
source(paste0(getwd(), "/Analytic Code/01_functions.R"))
source(paste0(getwd(), "/Analytic Code/02_load_data.R"))

# Bootstrap Spearman correlations between Accuracy and Genomic
# Index / Genome Modified, plus direct SNP-vs-methylation agreement
# on Genomic Index and % Genome Modified.

# Function that computes Spearman correlation on a resampled dataset
# (used as the `statistic` for boot() below).
spearman_boot_gi <- function(data, indices) {
  d <- data[indices, ]
  cor(d$Accuracy, d$gi, method = "spearman")
}

# Wrapper to run the bootstrap (BCa CI) for one technology/bin subset,
# correlating Accuracy against Genomic Index.
bootstrap_correlation_gi <- function(df, n_boot = 2000) {
  set.seed(42)  # for reproducibility

  boot_result <- boot(data = df, statistic = spearman_boot_gi, R = n_boot)

  ci <- boot.ci(boot_result, type = "bca")
  tibble(
    correlation = boot_result$t0,
    ci_lower = ci$bca[4],
    ci_upper = ci$bca[5]
  )
}

# Same pair as above, but correlating Accuracy against % Genome Modified
# ("val") instead of Genomic Index ("gi") - used in section 9b below.
spearman_boot_gm <- function(data, indices) {
  d <- data[indices, ]
  cor(d$Accuracy, d$val, method = "spearman")
}

bootstrap_correlation_gm <- function(df, n_boot = 2000) {
  set.seed(42)  # for reproducibility

  boot_result <- boot(data = df, statistic = spearman_boot_gm, R = n_boot)

  ci <- boot.ci(boot_result, type = "bca")
  tibble(
    correlation = boot_result$t0,
    ci_lower = ci$bca[4],
    ci_upper = ci$bca[5]
  )
}

#### 9a. Accuracy vs. Genomic Index ----
gi <- read.csv(paste0(getwd(), "/results/Genomic_Index/genomicIndexLMS.csv")) %>% 
  dplyr::select(c(Case, Bin, type, gi)) %>%
  dplyr::filter(type != "SNP")
acc <- read.csv(paste0(getwd(), "/results/Accuracy/accuracyLMS.csv")) %>% 
  dplyr::select(c(Cases, Accuracy, Bin_Size, Technology)) %>% 
  dplyr::rename(Case = Cases) %>%
  dplyr::rename(Bin = Bin_Size) %>%
  dplyr::rename(type = Technology)
acc[acc == "Sesame"] <- "SeSAMe"
data <- dplyr::inner_join(gi, acc, by = c("Case", "Bin", "type"))

correlations <- data %>%
  group_by(Bin, type) %>%
  group_modify(~ bootstrap_correlation_gi(.x)) %>%
  ungroup()
write.csv(correlations, paste0(getwd(), "/results/Correlations/Accuracy_vs_GenomicIndex_correlation.csv"), row.names = FALSE)
mat <- matrix(NA, nrow = 4, ncol = 3)
colnames(mat) <- unique(correlations$type)
rownames(mat) <- unique(correlations$Bin)
for (i in 1:nrow(correlations)) {
  row_index <- match(correlations$Bin[i], rownames(mat))
  col_index <- match(correlations$type[i], colnames(mat))
  mat[row_index, col_index] <- as.numeric(correlations$correlation[i])
}

colors <- rev(brewer.pal(n = 7, name = "RdBu"))
labels_matrix <- matrix(sprintf("%.3f", mat), 
                        nrow = nrow(mat), 
                        ncol = ncol(mat))
ph <- pheatmap(
  mat,
  color = colors,
  scale = "row", # Scales the values in each row/column/none to a z-score
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  display_numbers = labels_matrix,
  main = "Correlation Heatmap: Accuracy vs. Genomic Index",
  filename = paste0(getwd(), "/results/Correlations/Accuracy_vs_GenomicIndex_correlation.pdf"),
  width = 7,
  height = 5
)

# No worthy data from correlation for LMs.
#### 9b. Accuracy vs. Genome Modified ----
genome_modified <- read.csv(paste0(getwd(), "/results/Genome_modified/genome_modifiedLMS.csv")) %>% 
  dplyr::select(c(Case, Bin, Tech, val)) %>%
  dplyr::filter(Tech != "SNP") %>%
  dplyr::mutate(Bin = as.numeric(Bin))
acc <- read.csv(paste0(getwd(), "/results/Accuracy/accuracyLMS.csv")) %>% 
  dplyr::select(c(Cases, Accuracy, Bin_Size, Technology)) %>% 
  dplyr::rename(Case = Cases) %>%
  dplyr::rename(Bin = Bin_Size) %>%
  dplyr::rename(Tech = Technology)
data <- dplyr::inner_join(genome_modified, acc, by = c("Case", "Bin", "Tech"))

correlations <- data %>%
  group_by(Bin, Tech) %>%
  group_modify(~ bootstrap_correlation_gm(.x)) %>%
  ungroup()
write.csv(correlations, paste0(getwd(), "/results/Correlations/Accuracy_vs_GenomeModified_correlation.csv"), row.names = FALSE)
mat <- matrix(NA, nrow = 4, ncol = 3)
colnames(mat) <- unique(correlations$Tech)
rownames(mat) <- unique(correlations$Bin)
for (i in 1:nrow(correlations)) {
  row_index <- match(correlations$Bin[i], rownames(mat))
  col_index <- match(correlations$Tech[i], colnames(mat))
  mat[row_index, col_index] <- as.numeric(correlations$correlation[i])
}

colors <- rev(brewer.pal(n = 7, name = "RdBu"))
labels_matrix <- matrix(sprintf("%.3f", mat), 
                        nrow = nrow(mat), 
                        ncol = ncol(mat))
ph <- pheatmap(
  mat,
  color = colors,
  scale = "row", # Scales the values in each row/column/none to a z-score
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  display_numbers = labels_matrix,
  main = "Correlation Heatmap: Accuracy vs. Genome Modified",
  filename = paste0(getwd(), "/results/Correlations/Accuracy_vs_GenomeModified_correlation.pdf"),
  width = 7,
  height = 5
)

#### Shared: Spearman rho with BCa bootstrap CI for an arbitrary x/y pair ----
# Same procedure as 9a/9b (2,000 resamples of cases, seed 42). Spearman is
# used for every agreement analysis: n = 13, and the distributions are not
# normal, so Pearson is not appropriate and Kendall adds nothing.
spearman_boot_xy <- function(data, indices) {
  d <- data[indices, ]
  cor(d$x, d$y, method = "spearman")
}
bootstrap_correlation_xy <- function(df, n_boot = 2000) {
  df <- df %>% dplyr::filter(!is.na(x), !is.na(y))
  set.seed(42)
  boot_result <- boot(data = df, statistic = spearman_boot_xy, R = n_boot)
  ci <- tryCatch(boot.ci(boot_result, type = "bca")$bca[4:5],
                 error = function(e) c(NA_real_, NA_real_))
  tibble(
    n = nrow(df),
    spearman_rho = boot_result$t0,
    ci_lower = ci[1],
    ci_upper = ci[2]
  )
}

#### 9c. SNP GI v. Methylation GI ----
# The SNP-array GI does not depend on the methylation bin size, so it is
# compared against the methylation GI at every bin size (previously the join
# on Bin silently restricted this to 1 Mb, where the SNP rows were tagged).
gi <- read.csv(paste0(getwd(), "/results/Genomic_Index/genomicIndexLMS.csv")) %>% 
  dplyr::select(c(Case, Bin, type, gi)) %>%
  dplyr::filter(type != "SNP")
giSNP <- read.csv(paste0(getwd(), "/results/Genomic_Index/genomicIndexLMS.csv")) %>% 
  dplyr::filter(type == "SNP") %>%
  dplyr::distinct(Case, gi) %>%
  dplyr::rename(giSNP = gi)
gi_combined <- inner_join(gi, giSNP, by = "Case") %>%
  dplyr::rename(Technology = type, x = gi, y = giSNP)
crr <- gi_combined %>%
  group_by(Technology, Bin) %>%
  group_modify(~ bootstrap_correlation_xy(.x)) %>%
  ungroup()
write.csv(crr, "results/Correlations/SNP_Methylation_GI_correlation.csv")

#### 9d. SNP GM v. Methylation GM ----
GenomeModifiedLMS <- read.csv(paste0(getwd(), "/results/Genome_modified/genome_modifiedLMS.csv")) %>%
  dplyr::select(-c("X")) %>%
  dplyr::filter(Tech != "SNP")

GenomeModifiedLMS_SNP <- read.csv(paste0(getwd(), "/results/Genome_modified/genome_modifiedLMS.csv")) %>% 
  dplyr::select(-c(X)) %>%
  dplyr::filter(Tech == "SNP") %>%
  dplyr::select(Case, valSNP = val)

GenomeModified <- inner_join(GenomeModifiedLMS, GenomeModifiedLMS_SNP, by = "Case") %>%
  dplyr::rename(Technology = Tech, x = val, y = valSNP) %>%
  group_by(Technology, Bin) %>%
  group_modify(~ bootstrap_correlation_xy(.x)) %>%
  ungroup()

write.csv(GenomeModified, paste0(getwd(), "/results/Correlations/SNP_Methylation_GenomeChanged_correlation.csv"))

#### 9e. Genomic Index correlation matrix (all callers incl. SNP) ----
# Pairwise Spearman rho between each caller's Genomic Index and the
# SNP-array Genomic Index, one matrix per bin size (the SNP column is the
# same bin-independent value in each). LM is skipped (see 9a's note) since
# most cases are missing a Genomic Index value for at least one caller.
gi_all <- read.csv(paste0(getwd(), "/results/Genomic_Index/genomicIndexLMS.csv")) %>%
  dplyr::select(Case, Bin, type, gi)
gi_snp <- gi_all %>% dplyr::filter(type == "SNP") %>% dplyr::distinct(Case, SNP = gi)

pdf(paste0(getwd(), "/results/Correlations/GenomicIndex_correlation_matrix.pdf"), width = 7, height = 7)
gi_cor_all <- NULL
for (b in sort(unique(gi_all$Bin[gi_all$type != "SNP"]))) {
  gi_wide <- gi_all %>%
    dplyr::filter(type != "SNP", Bin == b) %>%
    tidyr::pivot_wider(id_cols = Case, names_from = type, values_from = gi) %>%
    dplyr::full_join(gi_snp, by = "Case")
  gi_cor <- cor(dplyr::select(gi_wide, -Case), method = "spearman", use = "pairwise.complete.obs")
  gi_cor_all <- rbind(gi_cor_all, data.frame(Bin = b, Caller = rownames(gi_cor), gi_cor, check.names = FALSE))
  corrplot(
    gi_cor,
    method = "color",
    type = "upper",
    order = "original",
    addCoef.col = "black",
    number.digits = 3,
    tl.col = "black",
    tl.srt = 45,
    col = rev(brewer.pal(n = 7, name = "RdBu")),
    col.lim = c(-1, 1),
    title = paste0("Genomic Index Correlation Matrix (", format(b, scientific = FALSE, big.mark = ","), " bp bins, Spearman rho)"),
    mar = c(0, 0, 2, 0)
  )
}
dev.off()
write.csv(gi_cor_all, paste0(getwd(), "/results/Correlations/GenomicIndex_correlation_matrix.csv"), row.names = FALSE)
