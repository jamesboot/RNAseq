#!/bin/bash

# Script for running fastqc on fastq files
# Author: James Boot, Date: 22/08/2023
# This script is designed to run on QMUL HPC

# Job settings (cores, memory, time, array size): see README.md

# SECTION 1: Load module
module load fastqc

# SECTION 2: Loop through files
for INPUT_FILE in *.fastq.gz; do
  fastqc ${INPUT_FILE}
done

# SECTION 3: Run multiqc on above output
# Load gcenv containing multiqc
. /data/WHRI-GenomeCentre/gcenv/bin/activate

# Run multiqc
multiqc .
