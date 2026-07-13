# ======================================================================
# Mass spectrometry CPTAC peptide analysis
# ======================================================================
# Portfolio-safe version.
# This script uses public/example CPTAC-style input files stored in the data/ folder.
# No personal paths or confidential laboratory data are included.
#
# This script reproduces the main R workflow from the original R Markdown report.
# It imports CPTAC peptide intensity data, builds a SummarizedExperiment object,
# cleans the quantitative matrix, explores missing values, checks peptide quality,
# evaluates UPS spike-in proteins, performs PCA, and runs a limma-based differential
# analysis after peptide-to-protein aggregation. Several parameters are then tested:
# PEP threshold, missing-value imputation, normalization method, and aggregation
# function. The final goal is to compare conditions 6B and 6C against 6A while
# checking whether UPS proteins are correctly detected as true positives.
#
# Expected input files:
# - data/cptac_coldata.csv
# - data/cptac_a_b_c_peptides.txt
# ======================================================================

# This block loads all packages needed for data import, preprocessing, visualization, imputation, PCA, and differential analysis.
library("tidyverse")
library("SummarizedExperiment")
library("ggplot2")
library("dplyr")
library("UpSetR")
library("QFeatures")
library("limma")
library("msdata")
library("factoextra")
library("patchwork")
library("bioDist")
library("gridExtra")
library("imputeLCMD")
library(MsCoreUtils)

# This block imports the sample metadata and the peptide intensity table.
coldata <- read.csv("data/cptac_coldata.csv")
peptides <- read.delim("data/cptac_a_b_c_peptides.txt")
head(coldata)

# This block checks the peptide table column names before selecting the quantitative intensity columns.
head(names(peptides))

# This block creates a SummarizedExperiment object from the peptide intensity columns.
intensity <- grep("Intensity\\.", names(peptides))
cptac_se_full <- readSummarizedExperiment("data/cptac_a_b_c_peptides.txt",
                                          ecol = intensity,
                                          fnames = "Sequence",
                                          sep = "\t")
cptac_se_full

# This block cleans sample names and adds condition, sample ID, and laboratory metadata to the SummarizedExperiment object.
colnames(cptac_se_full) <- sub("I.+\\.", "", colnames(cptac_se_full))
cptac_se_full$condition <- coldata$condition
cptac_se_full$id <- coldata$id
cptac_se_full$lab <- coldata$lab
head(colData(cptac_se_full), 3)

# This block keeps only the row-level variables needed for quality control and protein aggregation.
keep_var <- c("Sequence", "Proteins", "Leading.razor.protein", "PEP",
              "Score", "Reverse", "Potential.contaminant")
rowData(cptac_se_full) <- rowData(cptac_se_full)[, keep_var]

# This block checks whether the quantitative matrix already contains missing values.
table(is.na(assay(cptac_se_full)))

# This block counts zero intensity values before converting them into missing values.
table(assay(cptac_se_full) == 0)

# This block identifies peptide rows that contain only zero intensities.
table(rowSums(assay(cptac_se_full)) == 0)

# This block removes peptides that have zero intensity in every sample.
keep <- rowSums(assay(cptac_se_full)) > 0
cptac_se_full <- cptac_se_full[keep, ]
dim(cptac_se_full)

# This block converts remaining zero intensities into NA because they likely represent non-detected peptides.
cptac_se_full <- zeroIsNA(cptac_se_full)
nNA(cptac_se_full)$nNA

# This block prepares the sample metadata for plotting the percentage of missing values per sample.
coldata_df <- as.data.frame(colData(cptac_se_full))
pNA <- nNA(cptac_se_full)$nNAcols$pNA
coldata_df$pNA <- pNA
coldata_df <- rownames_to_column(coldata_df, var = "sample_name")

# This block visualizes missing-value percentages by sample, laboratory, and condition.
ggplot(coldata_df, aes(x = id, y = pNA, fill = lab)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black") +
  labs(
    title = "pNA par échantillon",
    x = "Échantillon",
    y = "pNA",
    fill = "Laboratoire"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5),
    legend.position = "top",
    legend.text = element_text(size = 10)
  ) +
  scale_fill_brewer(palette = "Set1") +
  facet_wrap(~ condition, nrow = 1)

# This block counts reverse or decoy peptide identifications.
table(rowData(cptac_se_full)$Reverse)

# This block counts potential contaminant peptide identifications.
table(rowData(cptac_se_full)$Potential.contaminant)

# This block compares peptide score distributions between real and reverse identifications.
rowData(cptac_se_full) %>%
  as_tibble() %>%
  ggplot(aes(x = Score, colour = Reverse)) +
  geom_density()

# This block compares PEP distributions between real and reverse identifications.
rowData(cptac_se_full) %>%
  as_tibble() %>%
  ggplot(aes(x = PEP, colour = Reverse)) +
  geom_density()

# This block counts unique UPS proteins using the broad Proteins column.
table(grepl("ups", unique(rowData(cptac_se_full)$Proteins)))

# This block displays examples of UPS proteins detected in the broad Proteins column.
head(unique(rowData(cptac_se_full)$Proteins)[grepl("ups", unique(rowData(cptac_se_full)$Proteins))])

# This block counts unique UPS proteins using the Leading.razor.protein column.
table(grepl("ups", unique(rowData(cptac_se_full)$Leading.razor.protein)))

# This block displays examples of UPS proteins detected in the Leading.razor.protein column.
head(unique(rowData(cptac_se_full)$Leading.razor.protein)[
  grepl("ups", unique(rowData(cptac_se_full)$Leading.razor.protein))
])

# This block extracts UPS peptide intensities and keeps only observed values.
ups_int <- assay(cptac_se_full)[grepl("ups", rowData(cptac_se_full)$Proteins, ignore.case = TRUE), ]
ups_df <- as.data.frame(ups_int)
ups_df$Peptide <- rownames(ups_int)
ups_long <- ups_df %>%
  pivot_longer(cols = -Peptide, names_to = "Sample", values_to = "Intensity") %>%
  filter(!is.na(Intensity))

# This block sums observed UPS intensities per sample and joins the sample metadata.
coldata_df$Sample <- coldata_df$sample_name
ups_sample_sum <- ups_long %>%
  group_by(Sample) %>%
  summarise(TotalIntensity = sum(Intensity))
ups_sample_sum <- ups_sample_sum %>%
  left_join(coldata_df %>% select(Sample, lab, condition), by = "Sample")

# This block plots total UPS intensity per laboratory and condition after removing NA values.
ggplot(ups_sample_sum, aes(x = lab, y = TotalIntensity, fill = condition)) +
  geom_col(position = position_dodge(width = 0.8), color = NA) +
  scale_fill_manual(values = c(
    "6A" = "#004080", # dark blue
    "6B" = "#B22222", # firebrick red
    "6C" = "#006400"  # dark green
  )) +
  labs(
    title = "Somme des intensités UPS par laboratoire et échantillon, NA filtrés",
    x = "Laboratoire",
    y = "Intensité totale",
    fill = "Condition"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "top"
  )

# This block extracts UPS intensities again but keeps missing values for zero replacement.
ups_int <- assay(cptac_se_full)[grepl("ups", rowData(cptac_se_full)$Proteins, ignore.case = TRUE), ]
ups_df <- as.data.frame(ups_int)
ups_df$Peptide <- rownames(ups_int)
coldata_df$Sample <- coldata_df$sample_name
ups_long <- ups_df %>%
  pivot_longer(cols = -Peptide, names_to = "Sample", values_to = "Intensity")

# This block replaces missing UPS intensities by zero before computing total UPS intensity per sample.
ups_long_zero <- ups_long %>%
  mutate(Intensity = ifelse(is.na(Intensity), 0, Intensity))
ups_sample_sum <- ups_long_zero %>%
  group_by(Sample) %>%
  summarise(TotalIntensity = sum(Intensity))
ups_sample_sum <- ups_sample_sum %>%
  left_join(coldata_df %>% select(Sample, lab, condition), by = "Sample")

# This block plots total UPS intensity per laboratory and condition after replacing NA values by zero.
ggplot(ups_sample_sum, aes(x = lab, y = TotalIntensity, fill = condition)) +
  geom_col(position = position_dodge(width = 0.8), color = NA) +
  scale_fill_manual(values = c(
    "6A" = "#004080", # dark blue
    "6B" = "#B22222", # firebrick red
    "6C" = "#006400"  # dark green
  )) +
  labs(
    title = "Somme des intensités UPS par laboratoire et échantillon, NA remplacés par 0",
    x = "Laboratoire",
    y = "Intensité totale",
    fill = "Condition"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 11),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "top"
  )

# This block creates a subset containing only UPS peptides to inspect their missing-value profile.
ups_prots <- grepl("ups", rowData(cptac_se_full)$Proteins, ignore.case = TRUE)
cptac_sefull_ups <- cptac_se_full[ups_prots, ]
coldata_df_ups <- as.data.frame(colData(cptac_sefull_ups))
pNA_ups <- nNA(cptac_sefull_ups)$nNAcols$pNA
coldata_df_ups$pNA_ups <- pNA_ups
coldata_df_ups <- rownames_to_column(coldata_df_ups, var = "sample_name")

# This block plots missing-value percentages for UPS peptides only.
ggplot(coldata_df_ups, aes(x = id, y = pNA_ups, fill = lab)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black") +
  labs(
    title = "pNA par échantillon protéines UPS",
    x = "Échantillon",
    y = "pNA",
    fill = "Laboratoire"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5),
    legend.position = "top",
    legend.text = element_text(size = 10)
  ) +
  scale_fill_brewer(palette = "Set1") +
  facet_wrap(~ condition, nrow = 1)

# This block converts the cleaned SummarizedExperiment object into a QFeatures object for proteomics analysis.
cptac_full <- QFeatures(list(peptides = cptac_se_full))
colData(cptac_full) <- colData(cptac_se_full)
table(grepl("ups", unique(rowData(cptac_full[[1]])$Leading.razor.protein)))

# This block removes reverse peptides, potential contaminants, and peptides with PEP above 0.05.
cptac_full_clean <-
  cptac_full %>%
  filterFeatures(~ Reverse != "+") %>%
  filterFeatures(~ Potential.contaminant != "+") %>%
  filterFeatures(~ PEP < 0.05)

# This block compares the number of UPS proteins before and after quality filtering.
table(grepl("ups", unique(rowData(cptac_full[[1]])$Leading.razor.protein)))
table(grepl("ups", unique(rowData(cptac_full_clean[[1]])$Leading.razor.protein)))

# This block identifies UPS proteins that were lost after filtering and displays their peptide information.
UPS_clean <- unique(rowData(cptac_full_clean[[1]])$Leading.razor.protein)[
  grepl("ups", unique(rowData(cptac_full_clean[[1]])$Leading.razor.protein))
]
UPS <- unique(rowData(cptac_full[[1]])$Leading.razor.protein)[
  grepl("ups", unique(rowData(cptac_full[[1]])$Leading.razor.protein))
]
proteinesUPS_perdues <- UPS[!UPS %in% UPS_clean]
peptides_perdues <- rowData(cptac_se_full)[
  rowData(cptac_se_full)$Leading.razor.protein %in% proteinesUPS_perdues,
]
rowData(cptac_se_full)[rownames(peptides_perdues), ]

# This block prepares data for PCA by applying log transformation and median-based normalization.
cptac_pca <- cptac_full_clean
cptac_pca <- logTransform(cptac_pca, i = "peptides",
                          name = "log_peptides")
cptac_pca <- normalize(cptac_pca, i = "log_peptides",
                       name = "lognorm_peptides",
                       method = "diff.median")

# This block computes and plots PCA colored by experimental condition.
pca_pep_condition <-
  cptac_pca[["lognorm_peptides"]] %>%
  filterNA() %>%
  assay() %>%
  t() %>%
  prcomp(scale = TRUE, center = TRUE) %>%
  fviz_pca_ind(habillage = cptac_pca$condition,
               title = "Peptides")

# This block computes and plots PCA colored by laboratory to evaluate batch effects.
pca_pep_lab <-
  cptac_pca[["lognorm_peptides"]] %>%
  filterNA() %>%
  assay() %>%
  t() %>%
  prcomp(scale = TRUE, center = TRUE) %>%
  fviz_pca_ind(habillage = cptac_pca$lab,
               title = "Peptides")
pca_pep_condition
pca_pep_lab

# This block removes the LTQ-Orbitrap_86 laboratory because it shows the highest proportion of missing values.
cptac_se_filtered <- cptac_full_clean[, colData(cptac_full_clean)$lab != "LTQ-Orbitrap_86"]

# This function runs the full analysis pipeline with adjustable PEP, normalization, aggregation, and imputation parameters.
run_pipeline <- function(
  qf,
  pep_cutoff = 0.05,
  norm_method = "diff.median",
  agg_fun = colMedians,
  agg_name = "proteins_agg",
  log_name = "log_peptides",
  norm_name = "lognorm_peptides",
  fcol = "Leading.razor.protein",
  impute_method = NULL
) {
  # This step optionally imputes missing peptide intensities before filtering.
  if (!is.null(impute_method)) {
    qf[["peptides"]] <- impute(qf[["peptides"]], method = impute_method)
  }

  # This step keeps only peptides with a PEP below the selected threshold.
  qf <- filterFeatures(qf, ~ PEP < pep_cutoff)

  # This step applies a log transformation to peptide intensities.
  qf <- logTransform(qf, i = "peptides", name = log_name)

  # This step normalizes log-transformed peptide intensities.
  qf <- normalize(qf, i = log_name, name = norm_name, method = norm_method)

  # This step aggregates peptide intensities into protein-level intensities.
  qf <- aggregateFeatures(
    qf,
    i = norm_name,
    name = agg_name,
    fcol = fcol,
    fun = agg_fun,
    na.rm = TRUE
  )

  # This step extracts the protein assay and attaches the sample metadata.
  prots <- qf[[agg_name]]
  colData(prots) <- colData(qf)

  # This step builds a limma model including condition and laboratory effects.
  design <- model.matrix(~ prots$condition + prots$lab)
  fit <- lmFit(assay(prots), design)
  fit <- eBayes(fit)

  # This step extracts differential results for condition 6B versus the reference condition 6A.
  resB <- topTable(fit, coef = "prots$condition6B", number = Inf) %>%
    as_tibble(rownames = "prot") %>%
    mutate(UPS = grepl("ups", prot))

  # This step builds a small confusion table for UPS detection in condition 6B.
  VP <- nrow(filter(resB, UPS, adj.P.Val < 0.05 & abs(logFC) > 1))
  FP <- nrow(filter(resB, !UPS, adj.P.Val < 0.05 & abs(logFC) > 1))
  FN <- nrow(filter(resB, UPS, !(adj.P.Val < 0.05 & abs(logFC) > 1)))
  VN <- nrow(filter(resB, !UPS, !(adj.P.Val < 0.05 & abs(logFC) > 1)))
  df_B <- data.frame(Positif = c(VP, FP), Negatif = c(VN, FN))
  rownames(df_B) <- c("Vrai", "Faux")

  # This step extracts differential results for condition 6C versus the reference condition 6A.
  resC <- topTable(fit, coef = "prots$condition6C", number = Inf) %>%
    as_tibble(rownames = "prot") %>%
    mutate(UPS = grepl("ups", prot))

  # This step builds a small confusion table for UPS detection in condition 6C.
  VP <- nrow(filter(resC, UPS, adj.P.Val < 0.05 & abs(logFC) > 1))
  FP <- nrow(filter(resC, !UPS, adj.P.Val < 0.05 & abs(logFC) > 1))
  FN <- nrow(filter(resC, UPS, !(adj.P.Val < 0.05 & abs(logFC) > 1)))
  VN <- nrow(filter(resC, !UPS, !(adj.P.Val < 0.05 & abs(logFC) > 1)))
  df_C <- data.frame(Positif = c(VP, FP), Negatif = c(VN, FN))
  rownames(df_C) <- c("Vrai", "Faux")

  # This step returns the processed object, the statistical results, and the UPS detection tables.
  return(list(
    qf = qf,
    resB = resB,
    resC = resC,
    df_B = df_B,
    df_C = df_C
  ))
}

# This block runs the baseline analysis using PEP 0.05, no imputation, diff.median normalization, and colMedians aggregation.
res <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.05,
  norm_method = "diff.median",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables for the baseline analysis.
res$df_B
res$df_C

# This block creates a volcano plot for condition 6C versus 6A in the baseline analysis.
vpC <-
  res$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, diff.median, PEP = 0.05, colMedian"
  )
vpC

# This block tests a stricter PEP threshold of 0.01 while keeping the same baseline parameters.
res_PEP <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "diff.median",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables after using the stricter PEP threshold.
res_PEP$df_B
res_PEP$df_C

# This block creates a volcano plot for condition 6C versus 6A after using PEP 0.01.
vpC <-
  res_PEP$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, diff.median, PEP = 0.01, colMedian"
  )
vpC

# This block tests KNN imputation with PEP 0.01, diff.median normalization, and colMedians aggregation.
res_knn <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "diff.median",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = "knn"
)

# This block displays the UPS detection tables after KNN imputation.
res_knn$df_B
res_knn$df_C

# This block creates a volcano plot for condition 6C versus 6A after KNN imputation.
vpC <-
  res_knn$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : knn impute, diff.median, PEP = 0.01, colMedian"
  )
vpC

# This block tests QRILC imputation with PEP 0.01, diff.median normalization, and colMedians aggregation.
res_QRILC <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "diff.median",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = "QRILC"
)

# This block displays the UPS detection tables after QRILC imputation.
res_QRILC$df_B
res_QRILC$df_C

# This block creates a volcano plot for condition 6C versus 6A after QRILC imputation.
vpC <-
  res_QRILC$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : QRILC impute, diff.median, PEP = 0.01, colMedian"
  )
vpC

# This block tests div.mean normalization with PEP 0.01, no imputation, and colMedians aggregation.
res_divmean <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "div.mean",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables after div.mean normalization.
res_divmean$df_B
res_divmean$df_C

# This block creates a volcano plot for condition 6C versus 6A after div.mean normalization.
vpC <-
  res_divmean$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, div.median, PEP = 0.01, colMedian"
  )
vpC

# This block tests max normalization with PEP 0.01, no imputation, and colMedians aggregation.
res_max <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "max",
  agg_fun = colMedians,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables after max normalization.
res_max$df_B
res_max$df_C

# This block creates a volcano plot for condition 6C versus 6A after max normalization.
vpC <-
  res_max$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, max, PEP = 0.01, colMedian"
  )
vpC

# This block tests colMeans aggregation with PEP 0.01, no imputation, and diff.median normalization.
res_colmeans <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "diff.median",
  agg_fun = colMeans,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables after colMeans aggregation.
res_colmeans$df_B
res_colmeans$df_C

# This block creates a volcano plot for condition 6C versus 6A after colMeans aggregation.
vpC <-
  res_colmeans$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, diff.median, PEP = 0.01, colMeans"
  )
vpC

# This block tests colMaxs aggregation with PEP 0.01, no imputation, and diff.median normalization.
res_colmax <- run_pipeline(
  qf = cptac_se_filtered,
  pep_cutoff = 0.01,
  norm_method = "diff.median",
  agg_fun = colMaxs,
  agg_name = "proteins_colMedian",
  impute_method = NULL
)

# This block displays the UPS detection tables after colMaxs aggregation.
res_colmax$df_B
res_colmax$df_C

# This block creates a volcano plot for condition 6C versus 6A after colMaxs aggregation.
vpC <-
  res_colmax$resC %>%
  ggplot(aes(x = logFC,
             y = -log10(adj.P.Val))) +
  geom_point(aes(colour = UPS)) +
  geom_vline(xintercept = c(-1, 1)) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_color_manual(values = c("black", "red")) +
  labs(
    title = "Volcano resC : no impute, diff.median, PEP = 0.01, colMaxs"
  )
vpC

# This block prints the R session information to make the analysis more reproducible.
sessionInfo()
