# RNAseq
README last updated 08/10/2024
## 📝 Description
- Functions and analysis scripts for bulk RNAseq analysis
## crick-pipeline:
- Contains functions and analysis scripts for  post crick RNAseq pipeline
### extract_count_mats.R
- Script for extracting count matrices from DESEq2 object output from pipeline
### extractPCA.R
- Function to extract PCA and meta data dataframe from RNAseq pipeline DESeq2 object
### GSEA_analysis.R
- Analysis script for GSEA
### runGSEA.R
- Function for running GSEA and creating plots
- Required inputs:
    - *DE_Table* = the differential expression results table for the comparison of interest
    - *pathways* = gmt file read in by gmtfile
    - *min* = minimum pathway size
    - *max* = maximum pathway size
    - *saveRes* = whether results should be saved as CSV (True or False)
    - *plotTop* = whether top results should be plotted (True or False)
    - *compName* = name of differential comparison name DE table is from
    - *saveDir* = where outputs should be saved 
## custom-scripts: 
- Contains any scripts that have been made for projects where some sort of custom analysis was required
## qmul-hpc-scripts: 
- Is an archive of old scripts previously run on QMUL HPC.
## nf-core-test: 
- Contains scripts for testing the nf-core pipeline

## Running the QMUL scripts

3 scripts here were written for QMUL's HPC (Apocrita), which used the SGE scheduler. Their SGE headers have been removed, and the settings they asked for are in the table below. Module names and `/data/...` paths are still QMUL's, so change those before running.

Some scripts read variables that SGE used to set. Without them they will fail or do the wrong thing, so set the ones listed for that script:

| Variable | Meaning |
|---|---|
| `NSLOTS` | number of cores |
| `SGE_TASK_ID` | which sample (line of the input list) to run |

To run one on a SLURM cluster without editing it:

```bash
sbatch --partition=ncpu --cpus-per-task=4 --mem=32G --time=24:00:00 --array=1-58 \
  --wrap 'export NSLOTS=$SLURM_CPUS_PER_TASK SGE_TASK_ID=$SLURM_ARRAY_TASK_ID; bash qmul-hpc-scripts/star-align.sh'
```

Memory is the total for the job: SGE asked for it per core, SLURM's `--mem` does not. A time of 240 hours was a ceiling, not an estimate. Array sizes match the original project, so change them to your number of samples.

| Script | Cores | Total memory | Time limit | Array | Needs |
|---|---|---|---|---|---|
| qmul-hpc-scripts/fastqc.sh | 1 | 2G | 240:00:00 | - | - |
| qmul-hpc-scripts/sra-fastq-dump.sh | 2 | 16G | 240:00:00 | - | - |
| qmul-hpc-scripts/star-align.sh | 4 | 32G | 24:00:00 | 1-58 | `NSLOTS`, `SGE_TASK_ID` |
