# Welcome to the EPP622-Test4 wiki!
# Set Up
Path: /lustre/isaac24/proj/UTK0505/kmcnutt6 
```
# Create new directory for my test 4 
mkdir mytest4
cd mytest 4 

# Create directories for raw data and analysis 
mkdir raw 
mkdir analyses

# Inport raw fastqc data 
nano download_fastq.slurm

#!/bin/bash
#SBATCH --job-name=FASTQ_download
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=24:00:00
#SBATCH --mem=4G
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kmcnutt6@utk.edu

cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4

mkdir -p fastq

runs=(
SRR9957288
SRR9957289
SRR9957290
SRR9957291
SRR9957292
SRR9957293
SRR11185728
SRR11185729
SRR11185730
SRR11185731
SRR11185732
SRR11185733
)

for run in "${runs[@]}"; do

    echo "Starting $run"

    curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&fields=fastq_ftp&format=tsv" |
    tail -n +2 |
    while IFS= read -r line; do

        IFS=';' read -ra urls <<< "$line"

        for url in "${urls[@]}"; do
            wget -c -P fastq "https://${url#ftp://}"
        done

    done

    echo "Finished $run"

done

echo "All FASTQ downloads completed!"

# Run it 
sbatch download_fastq.slurm
```
Downloaded direct fastq files into: /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/raw/fastq

# Step 1: FastQC 
Path /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses
```
# Copy data into analyses directory 
cp -r raw/fastq analyses/

# Make slurm script for fastqc 
nano fastqc.slurm 

#!/bin/bash
#SBATCH --job-name=FastQC
#SBATCH --account=ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=8
#SBATCH --output=fastqc_%j.out
# Move to analyses directory
cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses
# Load FastQC
module load FastQC
# Create output directory
mkdir -p fastqc
# Run FastQC on all 24 files
fastqc fastq/*.fastq.gz -o fastqc -t 8

# Run fastqc 
sbatch fastqc.slurm
```
# Step 2: Aligning w/ STAR
Path: /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses
```
mkdir mapping.stats 
cd mapping.stats 

# Download mouse reference genome 
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/GRCm38.primary_assembly.genome.fa.gz
wget -c http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.primary_assembly.annotation.gtf.gz

# Build reference genome STAR index 
nano build_star_index.slurm

#!/bin/bash
#SBATCH --job-name=STAR_index
#SBATCH --account=ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=12:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/star_index_%j.out

cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats

# Load STAR
module load star/2.7.6a

# Decompress reference files
gunzip -c GRCm38.primary_assembly.genome.fa.gz > GRCm38.fa
gunzip -c gencode.vM25.primary_assembly.annotation.gtf.gz > GRCm38.gtf

# Build STAR genome index
STAR \
    --runMode genomeGenerate \
    --runThreadN 8 \
    --genomeDir star_index \
    --genomeFastaFiles GRCm38.fa \
    --sjdbGTFfile GRCm38.gtf \
    --sjdbOverhang 150

# Run it 
sbatch build_star_index.slurm

# Create STAR alignment script for files
nano run_star.slurm

#!/bin/bash
#SBATCH --job-name=STAR_align
#SBATCH --account=ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=12:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=8
#SBATCH --output=star_align_%j.out

cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats

module load star/2.7.6a

FASTQ=/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/fastq

for R1 in "$FASTQ"/*_1.fastq.gz
do
    sample=$(basename "$R1" _1.fastq.gz)
    R2="$FASTQ/${sample}_2.fastq.gz"

    # Skip the three samples with truncated R2 files
    case "$sample" in
        SRR11185729|SRR11185731|SRR9957288)
            echo "Skipping $sample: truncated R2"
            continue
            ;;
    esac

    echo "Aligning $sample"

    STAR \
        --runThreadN 8 \
        --genomeDir star_index \
        --readFilesIn "$R1" "$R2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "${sample}." \
        --outSAMtype BAM SortedByCoordinate
done

# Run it 

sbatch run_star.slurm
```
# Step 3: Mapping with samtools and multiqc report
Path: /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats
```
# Create samtools slurm script 
nano samtools_stats.slurm

#!/bin/bash
#SBATCH --job-name=samtools_stats
#SBATCH --account=ISAAC-UTK0505
#SBATCH --partition=campus
#SBATCH --qos=campus
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --output=samtools_stats_%j.out

cd /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats

module load samtools/1.16.1-gcc

for bamfile in *.Aligned.sortedByCoord.out.bam
do
    SAMPLE=${bamfile%.Aligned.sortedByCoord.out.bam}

    echo "Processing $SAMPLE"

    samtools index "$bamfile"

    samtools stats -@ 4 "$bamfile" > "${SAMPLE}.stats.txt"

    samtools flagstat -@ 4 "$bamfile" > "${SAMPLE}.flagstat.txt"

    samtools coverage "$bamfile" > "${SAMPLE}.coverage.txt"

done

echo "All mapping statistics completed!"

# Run it 
sbatch samtools_stats.slurm

# Run multiqc 
multiqc . -o multiqc_STAR
```
# Step 4: DESeq2 analysis in RStudio 
Path: /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats
```
# Run featurecounts to prepare for R Studio 
featureCounts -T 4 -p --countReadPairs \
-a GRCm38.gtf \
-t exon \
-g gene_id \
-o gene_counts.txt \
*.Aligned.sortedByCoord.out.bam

# Download to laptop by using laptop terminal 
scp kmcnutt6@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats/gene_counts.txt ~/gene_counts.txt
```
*** Switch to RStudio here and create new R script 
```
# Install DESeq2 
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

if (!requireNamespace("DESeq2", quietly = TRUE)) {
    BiocManager::install("DESeq2")
}

library(DESeq2)

# Import count table 
counts <- read.delim(
  "~/gene_counts.txt",
  comment.char = "#",
  row.names = 1,
  check.names = FALSE
)

head(counts)

# Extract only the nine sample count columns
countData <- as.matrix(counts[, 6:14])

# Convert counts to integers
storage.mode(countData) <- "integer"

# Clean up sample names
colnames(countData) <- gsub(
  ".Aligned.sortedByCoord.out.bam",
  "",
  colnames(countData),
  fixed = TRUE
)

# Check the result
dim(countData)
colnames(countData)

sampleInfo <- data.frame(
  sample = colnames(countData),
  tissue = c(
    "Vestibular", "Vestibular", "Vestibular", "Vestibular",
    "Cochlear", "Cochlear", "Cochlear", "Cochlear", "Cochlear"
  ),
  genotype = c(
    "Het", "Het", "Hom", "Hom",
    "Het", "Het", "Hom", "Hom", "Hom"
  )
)

rownames(sampleInfo) <- sampleInfo$sample

sampleInfo$tissue <- factor(sampleInfo$tissue)
sampleInfo$genotype <- factor(
  sampleInfo$genotype,
  levels = c("Het", "Hom")
)

sampleInfo
table(sampleInfo$tissue, sampleInfo$genotype)

# Separate cochlear samples
cochlear_samples <- sampleInfo$tissue == "Cochlear"

cochlear_counts <- countData[, cochlear_samples]
cochlear_info <- droplevels(sampleInfo[cochlear_samples, ])

# Create DESeq2 dataset
dds_cochlear <- DESeqDataSetFromMatrix(
  countData = cochlear_counts,
  colData = cochlear_info,
  design = ~ genotype
)

# Remove genes with very low counts
dds_cochlear <- dds_cochlear[rowSums(counts(dds_cochlear)) >= 10, ]

# Run DESeq2
dds_cochlear <- DESeq(dds_cochlear)

# Compare Gfi1 deficient vs control
res_cochlear <- results(
  dds_cochlear,
  contrast = c("genotype", "Hom", "Het")
)

# Sort by adjusted p-value
res_cochlear <- res_cochlear[order(res_cochlear$padj), ]

# Summarize results
summary(res_cochlear)

# Apply significance thresholds
sig_cochlear <- as.data.frame(res_cochlear)

sig_cochlear <- subset(
  sig_cochlear,
  !is.na(padj) &
  padj < 0.05 &
  abs(log2FoldChange) >= 1
)

# Count upregulated and downregulated genes
cat("Total significant DEGs:", nrow(sig_cochlear), "\n")
cat("Upregulated:", sum(sig_cochlear$log2FoldChange > 0), "\n")
cat("Downregulated:", sum(sig_cochlear$log2FoldChange < 0), "\n")

# Separate vestibular samples
vestibular_samples <- sampleInfo$tissue == "Vestibular"

vestibular_counts <- countData[, vestibular_samples]
vestibular_info <- droplevels(sampleInfo[vestibular_samples, ])

# Create DESeq2 dataset
dds_vestibular <- DESeqDataSetFromMatrix(
  countData = vestibular_counts,
  colData = vestibular_info,
  design = ~ genotype
)

# Remove low-count genes
dds_vestibular <- dds_vestibular[
  rowSums(counts(dds_vestibular)) >= 10,
]

# Run DESeq2
dds_vestibular <- DESeq(dds_vestibular)

# Compare deficient vs control
res_vestibular <- results(
  dds_vestibular,
  contrast = c("genotype", "Hom", "Het")
)

# Sort results
res_vestibular <- res_vestibular[
  order(res_vestibular$padj),
]

# Summarize
summary(res_vestibular)

# Recalculate results using alpha = 0.05
res_cochlear <- results(
  dds_cochlear,
  contrast = c("genotype", "Hom", "Het"),
  alpha = 0.05
)

res_vestibular <- results(
  dds_vestibular,
  contrast = c("genotype", "Hom", "Het"),
  alpha = 0.05
)

# Convert to data frames
cochlear_df <- as.data.frame(res_cochlear)
vestibular_df <- as.data.frame(res_vestibular)

# Apply significance thresholds
sig_cochlear <- subset(
  cochlear_df,
  !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1
)

sig_vestibular <- subset(
  vestibular_df,
  !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1
)

# Count significant genes
cat("COCHLEAR\n")
cat("Total:", nrow(sig_cochlear), "\n")
cat("Upregulated:", sum(sig_cochlear$log2FoldChange > 0), "\n")
cat("Downregulated:", sum(sig_cochlear$log2FoldChange < 0), "\n")

cat("\nVESTIBULAR\n")
cat("Total:", nrow(sig_vestibular), "\n")
cat("Upregulated:", sum(sig_vestibular$log2FoldChange > 0), "\n")
cat("Downregulated:", sum(sig_vestibular$log2FoldChange < 0), "\n")

# Save complete results tables
write.csv(cochlear_df, "Cochlear_DESeq2_all_genes.csv")
write.csv(vestibular_df, "Vestibular_DESeq2_all_genes.csv")

# Save significant gene tables
write.csv(sig_cochlear, "Cochlear_significant_DEGs.csv")
write.csv(sig_vestibular, "Vestibular_significant_DEGs.csv")
```
# Step 5: Generate plots 
```
# Generate PCA Plots 
# Transform cochlear counts
vsd_cochlear <- vst(dds_cochlear, blind = FALSE)

# Cochlear PCA
p1 <- plotPCA(
  vsd_cochlear,
  intgroup = "genotype"
)

p1 + ggplot2::ggtitle("Cochlear Gene Expression PCA")

# Transform vestibular counts
vsd_vestibular <- vst(dds_vestibular, blind = FALSE)

# Vestibular PCA
p2 <- plotPCA(
  vsd_vestibular,
  intgroup = "genotype"
)

p2 + ggplot2::ggtitle("Vestibular Gene Expression PCA")

# Generate Volcano Plots 
library(ggplot2)

make_volcano <- function(df, title) {
  
  df$Significance <- "Not significant"
  
  df$Significance[
    !is.na(df$padj) &
      df$padj < 0.05 &
      df$log2FoldChange >= 1
  ] <- "Upregulated"
  
  df$Significance[
    !is.na(df$padj) &
      df$padj < 0.05 &
      df$log2FoldChange <= -1
  ] <- "Downregulated"
  
  df$negLogP <- -log10(pmax(df$padj, 1e-300))
  
  ggplot(df, aes(x = log2FoldChange, y = negLogP,
                 color = Significance)) +
    geom_point(alpha = 0.6, size = 1) +
    scale_color_manual(values = c(
      "Upregulated" = "firebrick",
      "Downregulated" = "royalblue",
      "Not significant" = "grey70"
    )) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(
      title = title,
      x = "Log2 Fold Change (Hom vs Het)",
      y = "-Log10 Adjusted P-value",
      color = "Gene status"
    ) +
    theme_classic()
}

volcano_cochlear <- make_volcano(
  cochlear_df,
  "Cochlear: Gfi1 Deficiency"
)

volcano_vestibular <- make_volcano(
  vestibular_df,
  "Vestibular: Gfi1 Deficiency"
)

volcano_cochlear
volcano_vestibular

# Make MA plots 
plotMA(
  res_cochlear,
  main = "Cochlear: Gfi1 Deficiency",
  ylim = c(-5, 5)
)

plotMA(
  res_vestibular,
  main = "Vestibular: Gfi1 Deficiency",
  ylim = c(-5, 5)
)

# Generate GO analysis of metabolic genes 
# Significant genes
sig_cochlear <- cochlear_df[
  !is.na(cochlear_df$padj) &
    cochlear_df$padj < 0.05,
]

# Remove Ensembl version numbers
genes_cochlear <- sub("\\..*$", "", rownames(sig_cochlear))

# Convert Ensembl IDs to Entrez IDs
cochlear_entrez <- bitr(
  genes_cochlear,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

# GO enrichment analysis
ego_cochlear <- enrichGO(
  gene = cochlear_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)

# Keep only metabolism-related GO terms
metabolism_cochlear <- ego_cochlear@result[
  grepl(
    "metabol",
    ego_cochlear@result$Description,
    ignore.case = TRUE
  ),
]

# View results
head(metabolism_cochlear)

# Number of metabolism terms detected
nrow(metabolism_cochlear)

# Same for vestibular 
sig_vestibular <- vestibular_df[
  !is.na(vestibular_df$padj) &
    vestibular_df$padj < 0.05,
]

genes_vestibular <- sub("\\..*$", "", rownames(sig_vestibular))

vestibular_entrez <- bitr(
  genes_vestibular,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)

ego_vestibular <- enrichGO(
  gene = vestibular_entrez$ENTREZID,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)

metabolism_vestibular <- ego_vestibular@result[
  grepl(
    "metabol",
    ego_vestibular@result$Description,
    ignore.case = TRUE
  ),
]

head(metabolism_vestibular)

nrow(metabolism_vestibular)

# Compare cochlear and vestibular 
head(
  metabolism_cochlear[order(metabolism_cochlear$p.adjust), ],
  10
)

head(
  metabolism_vestibular[order(metabolism_vestibular$p.adjust), ],
  10
)

# Cochlear plot 
library(ggplot2)

top_metabolism_cochlear <- metabolism_cochlear[
  order(metabolism_cochlear$p.adjust),
][1:min(10, nrow(metabolism_cochlear)), ]

ggplot(
  top_metabolism_cochlear,
  aes(
    x = -log10(p.adjust),
    y = reorder(Description, p.adjust)
  )
) +
  geom_col(fill = "firebrick") +
  theme_classic() +
  labs(
    title = "Cochlear Metabolic GO Enrichment",
    x = "-log10 Adjusted P-value",
    y = "GO Biological Process"
  )

# Vestibular plot 
top_metabolism_vestibular <- metabolism_vestibular[
  order(metabolism_vestibular$p.adjust),
][1:min(10, nrow(metabolism_vestibular)), ]

ggplot(
  top_metabolism_vestibular,
  aes(
    x = -log10(p.adjust),
    y = reorder(Description, p.adjust)
  )
) +
  geom_col(fill = "royalblue") +
  theme_classic() +
  labs(
    title = "Vestibular Metabolic GO Enrichment",
    x = "-log10 Adjusted P-value",
    y = "GO Biological Process"
  )
```

# Results 
PCA Plots 
<img width="455" height="339" alt="Screenshot 2026-12-09 at 6 09 24 PM" src="https://github.com/user-attachments/assets/dc330b2d-57c7-4279-9a48-cfd15d836fe7" />
<img width="455" height="279" alt="Screenshot 2026-12-09 at 6 10 09 PM" src="https://github.com/user-attachments/assets/ee27570f-3f97-4b55-981e-bcfe84c0878b" />

Volcano Plots 
<img width="452" height="426" alt="Screenshot 2026-12-09 at 7 27 55 PM" src="https://github.com/user-attachments/assets/860234ee-ad08-40bf-b5d9-20e295c6e602" />
<img width="454" height="426" alt="Screenshot 2026-12-09 at 7 28 14 PM" src="https://github.com/user-attachments/assets/e2faf040-6d6d-4c45-b62e-874bd01e35df" />

MA Plots 
<img width="443" height="394" alt="Screenshot 2026-12-09 at 7 32 39 PM" src="https://github.com/user-attachments/assets/7a983a90-094a-4cce-bfb7-4b8141be13fb" />
<img width="445" height="393" alt="Screenshot 2026-12-09 at 7 32 56 PM" src="https://github.com/user-attachments/assets/bcc71122-dc2c-47db-8667-26b6935cd3d0" />

Go Analysis Plots 
<img width="459" height="428" alt="Screenshot 2026-12-09 at 7 56 00 PM" src="https://github.com/user-attachments/assets/aeca32cf-084e-4125-b014-9811c2e32a31" />
<img width="583" height="426" alt="Screenshot 2026-12-09 at 7 57 16 PM" src="https://github.com/user-attachments/assets/91e95b43-fdf5-4199-a190-cb4144fc66a4" />

# Reflection
My RNA-seq analysis demonstrated that the Gif1 deficiency had an impact on gene expression in both the cochlear and vestibular tissues. Quality control from STAR and featureCounts are important for evaluating data reliability. Usually, a high percentage of uniquely mapped reads and assigned features indicate good sequencing quality, where multiple mapped or unassigned reads could indicate an issue. No major problems were observed in the data I used to run this analysis, however I struggled with the original download of 3 out of the 12 data sets. These 3 sets were considered truncated and I had difficulty with them so I left them out of the graphing analysis. 

The PCA plots indicate clear separation between heterozygous and homozygous samples with PC1 explaining 71% of variance in the cochlea and 74% in the vestibular system. The strong clustering indicates Gfi1 deficiency is a major driver of transcriptional differences. 

Annotation choice can influence which genes are identified as significant. Different annotations may vary in gene completeness, isoform representation, or assignment of reads spanning feature boundaries, which can alter gene counts or expression results. GO enrichment analysis revealed several changes in cochlear vs vestibular samples in multiple metabolic pathways. There was shared enrichment of serotonin and indole-containing compound metabolism, and tissue-specific enrichment of lipid, hormone, glutamate, and succinate metabolic processes. This suggests that Gfi1 deficiency may alter key metabolic function in cochlear and vestibular tissues. 