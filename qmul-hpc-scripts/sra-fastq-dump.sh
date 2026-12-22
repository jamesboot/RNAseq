#!/bin/bash 
 
# Script to download fastq files using SRA toolkit from NCBI
# Author: James Boot, 21/08/2023
# This script is designed to run on QMUL HPC

# Job settings (cores, memory, time, array size): see README.md

module load sratools/2.10.8

for SRR in $(cat GSE159_SRR_Acc_List.txt)
do
	fasterq-dump --split-files $SRR
done

for SRR in $(cat GSE189_SRR_Acc_List.txt)
do
	fasterq-dump --split-files $SRR
done
