#!/bin/bash
# -----------------------------------------------------------------------------
# GutTAVI — read processing with PacBio's HiFi full-length 16S workflow
# (HiFi-16S-workflow, formerly pb-16S-nf:
#  https://github.com/PacificBiosciences/HiFi-16S-workflow)
#
# Kinnex 16S HiFi reads (Revio, run PB393) -> primer trimming (cutadapt) ->
# DADA2 denoising (QIIME 2) -> VSEARCH taxonomy against GTDB.
# Files used downstream: dada2-ccs_table_merged.qza and taxonomy.vsearch.qza
# from $OUT_DIR; copy both to ../data/.
#
# Workflow version used for the paper: <fill in tag or commit of HiFi-16S-workflow>
# GTDB release used by VSEARCH:        <fill in, see the run's parameters>
#
# Usage (SLURM):  sbatch 00_preprocessing/run_pb16s_nf.sh
# Set the paths below first. The original job ran on UBELIX (University of Bern).
# -----------------------------------------------------------------------------
#SBATCH --job-name=GutTAVI_16S
#SBATCH --nodes=1
#SBATCH --time=0-06:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem-per-cpu=8G

set -euo pipefail

PIPELINE_DIR=/path/to/pb-16S-nf          # clone of the workflow
PROJECT_DIR=/path/to/GutTAVI             # this repository
FASTQ_DIR=$PROJECT_DIR/fastq             # reads downloaded from ENA (see README)
WORK_DIR=$PROJECT_DIR/work
OUT_DIR=$PROJECT_DIR/pb16s_results
CPUS=64

module load Java/17.0.6 2>/dev/null || true

# Sample sheet with absolute paths, built from the template in this folder
SAMPLES=$PROJECT_DIR/00_preprocessing/samples_abs.tsv
awk -v d="$FASTQ_DIR" 'BEGIN{FS=OFS="\t"} NR==1{print; next} {print $1, d"/"$2}' \
    "$PROJECT_DIR/00_preprocessing/samples_template.tsv" > "$SAMPLES"

cd "$PIPELINE_DIR"

# --skip_nb : no Naive Bayes classifier; taxonomy comes from VSEARCH only.
# The original job script passed the conda profile as "--profile conda";
# Nextflow expects "-profile conda" (single dash).
nextflow run main.nf \
  -work-dir "$WORK_DIR" \
  -profile conda \
  --input "$SAMPLES" \
  --metadata "$PROJECT_DIR/00_preprocessing/metadata_pb16s.tsv" \
  --seqkit_cpu $CPUS \
  --cutadapt_cpu $CPUS \
  --dada2_cpu $CPUS \
  --vsearch_cpu $CPUS \
  --skip_nb \
  --outdir "$OUT_DIR" \
  -resume
