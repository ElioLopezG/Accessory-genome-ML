
# ============================================================
# Filtering of the accessory genome of L. pentosus
# ============================================================

# 1. Load required libraries
library(dplyr)

# ============================================================
# 2. Load the original pangenome presence/absence matrix
# ============================================================

# Input file containing gene clusters and genome presence/absence profiles
input_file <- "D:/NextCloud/USDA-ARS/Nueva carpeta/pangenome.csv"

df <- read.table(
  input_file,
  sep = "\t",
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Set gene identifiers as row names
rownames(df) <- df$Gene
df$Gene <- NULL

# ============================================================
# 3. Separate metadata and gene presence/absence data
# ============================================================

# Extract ecological origin for each genome
origin <- as.character(unlist(df["Origin", ]))
names(origin) <- colnames(df)

# Remove the Origin row to obtain the gene matrix
gene_matrix <- as.matrix(
  df[rownames(df) != "Origin", , drop = FALSE]
)

# Convert presence/absence values to numeric
storage.mode(gene_matrix) <- "numeric"

# Check that the matrix contains only 0 and 1
if (anyNA(gene_matrix) || !all(gene_matrix %in% c(0, 1))) {
  stop("The gene matrix must contain only 0 and 1, without missing values.")
}

# ============================================================
# 4. Calculate gene prevalence across genomes
# ============================================================

# Calculate the proportion of genomes carrying each gene cluster
gene_prevalence <- rowMeans(gene_matrix)

# Create a summary of gene prevalence
prevalence_summary <- data.frame(
  Gene = rownames(gene_matrix),
  Prevalence = gene_prevalence,
  Percentage = gene_prevalence * 100
)

# ============================================================
# 5. Classify gene clusters according to prevalence
# ============================================================

# Summarize gene prevalence categories

prevalence_summary$Category <- ifelse(
  prevalence_summary$Prevalence >= 0.99,
  "Core",
  ifelse(
    prevalence_summary$Prevalence >= 0.95,
    "Soft-core",
    ifelse(
      prevalence_summary$Prevalence >= 0.15,
      "Shell",
      "Cloud"
    )
  )
)

# Count genes in each category
table(prevalence_summary$Category)

# Inspect soft-core gene clusters
soft_core_genes <- prevalence_summary %>%
  filter(Category == "Soft-core")

head(soft_core_genes)
nrow(soft_core_genes)

# Count genes in each category
category_summary <- as.data.frame(
  table(prevalence_summary$Category)
)

names(category_summary) <- c("Category", "Number_of_genes")

print(category_summary)

# ============================================================
# 6. Retain soft-core and shell gene clusters
# ============================================================

# Select genes present in at least 15% but less than 100% of genomes
selected_genes <- prevalence_summary$Gene[
  prevalence_summary$Prevalence >= 0.15 &
    prevalence_summary$Prevalence < 0.99
]

filtered_matrix <- gene_matrix[
  selected_genes,
  ,
  drop = FALSE
]

# Check the number of retained gene clusters
cat(
  "Number of retained gene clusters:",
  nrow(filtered_matrix),
  "\n"
)

# ============================================================
# 7. Reconstruct the filtered matrix including ecological origin
# ============================================================

# Add the Origin row
filtered_matrix_with_origin <- rbind(
  Origin = origin[colnames(filtered_matrix)],
  filtered_matrix
)

# Convert to data frame
filtered_df <- as.data.frame(
  filtered_matrix_with_origin,
  check.names = FALSE
)

# Add gene identifiers as the first column
filtered_df <- data.frame(
  Gene = rownames(filtered_df),
  filtered_df,
  check.names = FALSE
)

# ============================================================
# 8. Export filtered data
# ============================================================

write.table(
  filtered_df,
  file = "D:/NextCloud/USDA-ARS/Nueva carpeta/Matrix_pangenome_accessory_filtered.txt",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Export gene prevalence information
write.table(
  prevalence_summary,
  file = "D:/NextCloud/USDA-ARS/Nueva carpeta/Gene_prevalence_summary.txt",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# ============================================================
# End of script
# ============================================================
