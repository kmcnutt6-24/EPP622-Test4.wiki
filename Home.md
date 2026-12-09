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
# Step 4: DESeq2 analysis 
Path: /lustre/isaac24/proj/UTK0505/kmcnutt6/mytest4/analyses/mapping.stats
```
# Run featurecounts to prepare for R Studio 
featureCounts -T 4 -p --countReadPairs \
-a GRCm38.gtf \
-t exon \
-g gene_id \
-o gene_counts.txt \
*.Aligned.sortedByCoord.out.bam
```

