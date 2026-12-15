# Part 1: Data Analysis
# Load the gene expression data (Excel file)
expression_data <- read_excel("C:/Users/kkbri/OneDrive/B473_Python/Gene_Expression_Data.xlsx")
 
# Load the gene information (CSV file)
gene_information <- read.csv("C:/Users/kkbri/OneDrive/B473_Python/Gene_Information.csv")
 
# Load the sample information (TSV file)
sample_information <- read.delim("C:/Users/kkbri/OneDrive/B473_Python/Sample_Information.tsv")

# View column names in the gene expression dataset
colnames(expression_data)

# View column names in the sample information dataset
colnames(sample_information)

# Preview the sample information
head(sample_information)

# Create a mapping between sample IDs and phenotypes
phenotype_map <- setNames(
  sample_information$group,
  rownames(sample_information)
)

# Display the mapping
phenotype_map

# Save the original column names
old_names <- colnames(expression_data)

# Identify the sample columns (excluding Probe_ID)
sample_cols <- old_names != "Probe_ID"

# Match sample IDs with their phenotypes
sample_groups <- phenotype_map[old_names[sample_cols]]

# Check that all samples have a matching phenotype
stopifnot(!any(is.na(sample_groups)))

# Rename the sample columns to include tumor or normal
colnames(expression_data)[sample_cols] <- paste0(
  old_names[sample_cols], "_", sample_groups
)

# Display the updated column names
colnames(expression_data)

# Check the column names in gene_information
colnames(gene_information)

# Merge gene expression data with gene information
merged_data <- merge(
  expression_data,
  gene_information,
  by = "Probe_ID"
)

# Identify columns containing tumor and normal samples
tumor_cols <- grep("_tumor$", colnames(merged_data), value = TRUE)
normal_cols <- grep("_normal$", colnames(merged_data), value = TRUE)

# Create a dataset containing tumor samples
tumor_data <- merged_data[, c("Probe_ID", tumor_cols)]


# Create a dataset containing normal samples
normal_data <- merged_data[, c("Probe_ID", normal_cols)]

# Check the dimensions of each dataset
dim(tumor_data)
dim(normal_data)

# Display column names
colnames(tumor_data)
colnames(normal_data)

# Identify tumor sample columns
tumor_cols <- grep("_tumor$", colnames(tumor_data), value = TRUE)

# Identify normal sample columns
normal_cols <- grep("_normal$", colnames(normal_data), value = TRUE)

# Calculate average tumor expression for each gene
tumor_data$Tumor_Mean <- rowMeans(
  tumor_data[, tumor_cols, drop = FALSE],
  na.rm = TRUE
)

# Calculate average normal expression for each gene
normal_data$Normal_Mean <- rowMeans(
  normal_data[, normal_cols, drop = FALSE],
  na.rm = TRUE
)

# Display average tumor expression
head(tumor_data[, c("Probe_ID", "Tumor_Mean")])

# Display average normal expression
head(normal_data[, c("Probe_ID", "Normal_Mean")])

# Combine tumor and normal average expression by Probe_ID
fold_change_data <- merge(
  tumor_data[, c("Probe_ID", "Tumor_Mean")],
  normal_data[, c("Probe_ID", "Normal_Mean")],
  by = "Probe_ID"
)

# Calculate (Tumor - Control) / Control
fold_change_data$Fold_Change <- (
  fold_change_data$Tumor_Mean - fold_change_data$Normal_Mean
) / fold_change_data$Normal_Mean

# Calculate log2 fold change
fold_change_data$Log2_Fold_Change <- log2(
  fold_change_data$Fold_Change
)

# Display results
head(fold_change_data)

# Check for undefined values
sum(is.nan(fold_change_data$Log2_Fold_Change))

# Calculate the absolute value of the fold change
fold_change_data$Absolute_Fold_Change <- abs(
  fold_change_data$Fold_Change
)

# Identify probes with an absolute fold change greater than 5
significant_genes <- fold_change_data[
  !is.na(fold_change_data$Absolute_Fold_Change) &
  fold_change_data$Absolute_Fold_Change > 5,
]

# Merge significant genes with gene information
significant_genes <- merge(
  significant_genes,
  gene_information,
  by = "Probe_ID",
  all.x = TRUE
)

# Sort genes by absolute fold change, highest to lowest
significant_genes <- significant_genes[
  order(-significant_genes$Absolute_Fold_Change),
]

# Display results
head(significant_genes)

# Count the number of identified probes
nrow(significant_genes)

# Display gene symbols and fold changes
significant_genes[, c(
  "Probe_ID",
  "Symbol",
  "Chromosome",
  "Fold_Change",
  "Absolute_Fold_Change"
)]

# Compare average expression between tumor and normal samples
significant_genes$Expression_Direction <- ifelse(
  significant_genes$Tumor_Mean > significant_genes$Normal_Mean,
  "Tumor",
  "Normal"
)

# Display the first 6 rows with expression direction
head(significant_genes[, c(
  "Probe_ID",
  "Symbol",
  "Tumor_Mean",
  "Normal_Mean",
  "Expression_Direction"
)])

# Count genes with higher expression in Tumor or Normal
table(significant_genes$Expression_Direction)


# Part 2: Exploratory Data Analysis

# Part 2a: Exploratory Data Analysis
# View the first 6 rows of significant genes
head(significant_genes)

# Check the dimensions of the dataset
dim(significant_genes)

# View the column names
colnames(significant_genes)

# Check the structure of the dataset
str(significant_genes)

# Count the total number of differentially expressed probes
nrow(significant_genes)

# Count probes with higher expression in Tumor or Normal
table(significant_genes$Expression_Direction)

# Calculate summary statistics for tumor expression
summary(significant_genes$Tumor_Mean)

# Calculate summary statistics for normal expression
summary(significant_genes$Normal_Mean)

# Calculate summary statistics for fold change
summary(significant_genes$Fold_Change)

# Check for missing values
colSums(is.na(significant_genes))

# Part 2b: Distribution of DEGs by chromosome
# Convert chromosome information to a factor
significant_genes$Chromosome <- as.factor(significant_genes$Chromosome)
 
# Create a bar chart showing the number of DEGs per chromosome
ggplot(significant_genes, aes(x = Chromosome)) +
  geom_bar(fill = "steelblue") +
  labs(
    title = "Distribution of DEGs by Chromosome",
    x = "Chromosome",
    y = "Number of DEGs"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Part 2c: DEGs by chromosome and expression direction
ggplot(
  significant_genes,
  aes(x = Chromosome, fill = Expression_Direction)
) +
  geom_bar(position = "dodge") +
  labs(
    title = "Distribution of DEGs by Chromosome and Sample Type",
    x = "Chromosome",
    y = "Number of DEGs",
    fill = "Higher Expression"
  ) +
  scale_fill_manual(
    values = c("Tumor" = "salmon", "Normal" = "lightblue")
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# Part 2d: Calculate percentages of upregulated and downregulated DEGs
# Count probes by expression direction
direction_counts <- table(significant_genes$Expression_Direction)

# Convert counts into percentages
direction_percent <- as.data.frame(
  prop.table(direction_counts) * 100
)

# Rename columns
colnames(direction_percent) <- c("Direction", "Percentage")

# Display percentages
direction_percent

# Create percentage bar chart
ggplot(
  direction_percent,
  aes(x = Direction, y = Percentage, fill = Direction)
) +
  geom_col() +
  geom_text(
    aes(label = paste0(round(Percentage, 1), "%")),
    vjust = -0.5
  ) +
  scale_fill_manual(
    values = c("Tumor" = "salmon", "Normal" = "lightblue")
  ) +
  labs(
    title = "Percentage of Upregulated and Downregulated DEGs",
    x = "Higher Expression Group",
    y = "Percentage of DEGs"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# Part 2e: Create a heatmap of raw gene expression data
# Identify sample columns
sample_cols <- grep(
  "_tumor$|_normal$",
  colnames(expression_data),
  value = TRUE
)

# Extract expression values
expression_matrix <- as.matrix(expression_data[, sample_cols])

# Convert values to numeric
storage.mode(expression_matrix) <- "numeric"

# Use Probe_ID as row names
rownames(expression_matrix) <- make.unique(
  as.character(expression_data$Probe_ID)
)

# Calculate variance for each probe
gene_variance <- apply(expression_matrix, 1, var, na.rm = TRUE)

# Select the 50 most variable probes
top_genes <- order(gene_variance, decreasing = TRUE)[
  1:min(50, nrow(expression_matrix))
]

# Create a smaller matrix for visualization
heatmap_data <- expression_matrix[top_genes, , drop = FALSE]

# Create a heatmap of gene expression by sample
pheatmap(
  heatmap_data,
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  main = "Heatmap of Gene Expression by Sample",
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize_col = 8
)

# Part 2f: Create a clustermap of gene expression by sample
pheatmap(
  heatmap_data,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  main = "Clustermap of Gene Expression by Sample",
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize_col = 8
)

# Part 2g:Overall, the analysis showed that gene expression varies across samples, although the tumor and normal groups may not have completely distinct expression profiles.