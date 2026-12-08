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
```
# Step 3: Mapping with samtools and multiqc report

