<img src="assets/wgs-somatic-logo.svg" alt="WGS_somatic logo" width="1000">

<p align="left">
  <a href="https://github.com/ClinicalGenomicsGBG/wgs_somatic/releases/">
    <img alt="WGS_somatic release badge" src="https://img.shields.io/github/v/release/ClinicalGenomicsGBG/wgs_somatic">
  </a>
  <a href="https://github.com/ClinicalGenomicsGBG/wgs_somatic/pulls">
    <img alt="Open pull requests" src="https://img.shields.io/github/issues-pr/ClinicalGenomicsGBG/wgs_somatic">
  </a>
</p>

## General description

Pipeline for analysis of Whole Genome Sequenced tumor and normal samples. Developed and in use at [Clinical Genomics Göteborg](https://www.scilifelab.se/units/clinical-genomics-goteborg/).

The pipeline takes paired-end Illumina short read sequencing FASTQs as input files from tumor and normal (germline) samples. Depending on the input, the pipeline will perform different tasks.

For paired tumor and normal FASTQs, the results contain:

- Somatic SNV/indels ([TNscope; Sentieon](https://support.sentieon.com/manual/TNscope_usage/tnscope/))
- Structural variants ([Manta; Illumina](https://github.com/Illumina/manta))
- Copy number variants ([Canvas; Illumina](https://github.com/Illumina/canvas))
- Germline SNV/indels ([DNAscope; Sentieon](https://support.sentieon.com/manual/DNAscope_usage/dnascope/))
- Breakpoints from large deletions and SVs ([Pindel](https://github.com/genome/pindel))
- Tumor mutation burden (in-house script; see [Wadensten et al., (2023)](https://doi.org/10.1200/PO.23.00039))
- Microsatellite instability detection ([msisensor-pro](https://github.com/xjtu-omics/msisensor-pro))

## Manual Usage

### Installation

- Clone the repository and submodules:

    `git clone --recurse-submodules https://github.com/ClinicalGenomicsGBG/wgs_somatic`

- The logs will end up in `/clinical/exec/wgs_somatic/logs`, unless changed in the launcher_config.json (and wrapper_config.yaml)
- If your samples are in slims you can perform a [standalone wrapper run](#standalone-wrapper-run); otherwise continue to [standalone-snakemake-run](#standalone-snakemake-run)

### Standalone wrapper run

```{bash}
#!/bin/bash -l
#$ -cwd
#$ -pe mpi 1
#$ -N wgs_somatic_standalone
#$ -q development.q

module load micromamba
micromamba activate /clinical/exec/wgs_somatic/env/wgs_somatic_env/

python wrapper.py \
  -t DNAtumor \
  [-n DNAnormal] \
  [-o outpath] \
  [--copyresults] \
  [--qcsummary] \
  [--send_email] \
  [--qc_stop]
```

- The wrapper will automatically download and decompress fastqs where necessary
- The output will be in `/clinical/data/wgs_somatic/manual/` unless specified with `-o`
- If you only specify -t or -n a tumor-only or normal-only run will be performed, respectively
- If `--copyresults` is included, the results will be copied to webstore `configs/launcher_config.json: "resultdir_hg38"`
- if `--qcsummary` is included, a QCsummary of the run is provided on webstore for the laboratory `configs/launcher_config.json: "wgsadmin_dir"`
- Email notifications are disabled by default. Use `--send_email` to enable them.
- To use email notifications, create `configs/mail_config.yaml` using `configs/mail_config.example.yaml` as a template. The configuration file is ignored by Git and must be created locally.
- If `--send_email` is specified but `mail_config.yaml` is missing, the wrapper will stop before starting the pipeline.
- Run pipeline with --qc_stop to stop pipeline if read thresholds are not met. Normally wanted for routine cron runs

### Standalone snakemake run

```{bash}
#!/bin/bash -l
#$ -cwd
#$ -pe mpi 1
#$ -N wgs_somatic_standalone
#$ -q development.q

module load micromamba
micromamba activate /clinical/exec/wgs_somatic/env/wgs_somatic_env

python launch_snakemake.py \
    --outputdir <Output directory; required> \
    --normalsample <e.g. "DNA123456", should match beginning of normal fastqs> \
    --normalfastqs <directory containing normal fastqs> \
    --tumorsample <e.g. "DNA654321", should match beginning of tumor fastqs> \
    --tumorfastqs <path to directory containing tumor fastqs> \
    --copyresults <copy results to resultdir_hg38 in launcher_config.json> \
    --notemp <Run the pipeline in notemp mode; all intermediate files kept>
    --send_email <Send email abut pipeline progress>
    --qc_stop <Stop pipeline if QC fail>
```

- Make sure the FASTQ file names follow the [FASTQ requirements](#fastq-requirements).
- For normal-only analysis (run only germline steps of pipeline), simply don't use arguments tumorsample and tumorfastqs.
- For tumor-only analysis, omit the `--normalsample` and `--normalfastqs` arguments.
- If you include `--notemp` the pipeline will keep intermediate files, allows rerunning parts of completed runs
- If the pipeline was run without `--copyresults`, but you want to copy the results afterwards you can run the command below:

  
    ```{bash}
    python launch_snakemake.py \
      --outputdir <Same directory as specified when running the pipeline> \
      --onlycopyresults
    ```
- Run pipeline with --qc_stop to stop pipeline if read thresholds are not met.

### Dependencies

The paths to the dependencies are in configs/config_hg38.json.

They consist of:

- Conda environment specified in `environment.yml`
- Singularity images for analysis tools (definition files in `singularities/`; incomplete)
- Genome, annotations, genelists and databases

When running on the CGG cluster, the dependencies should be set up correctly when cloning the repo.

### FASTQ requirements

For the pipeline to be able to run the following is required for the naming of the FASTQs:

- The filenames must end in `_R{1|2}_001.fastq.gz` or `_{1|2}.fastq.gz` for the `1` and `2` paired-end sequencing files, respectively.
- The provided names of the tumor and normal samples must match the beginning of the FASTQ file.
- When using multiple paired-end FASTQ files to be merged, they must all use the same tumor or normal sample name
  - e.g. `DNA123456_250101_CHIPCHIP_S12_R{1|2}_001.fastq.gz` and `DNA123456_241212_ABCDEFGH_{1|2}.fastq.gz` will be merged
- The pipeline will use the first three parts seperated by `_` to generate the output files
  - e.g, `DNA123456_250101_CHIPCHIP_S12_R{1|2}_001.fastq.gz` becomes `DNA123456_250101_CHIPCHIP`
- The FASTQ filenames cannot contain non-ASCII characters (å, ä, ö, etc.)

### Running only part of the pipeline

By defining which result files you want in the [result_files_config.yaml](configs/result_files_config.yaml), wgs-somatic will only run the rules required for that output. For example, if you remove all lines except for `- "{tumor}/realign/{tumorid}_REALIGNED.bam"` it will only run the mapping (and realignment) of the tumor fastq.

## Automatic start of pipeline

The pipeline is started automatically when new runs with GMS-BT/AL samples appear in novaseq_687_gc or novaseq_A01736 Demultiplexdirs.

Cron runs every 30 minutes (in crontab of cronuser)

Wrapper script `wrapper.py` looks for runs in Demultiplexdir. Every time there is a new run in Demultiplexdir, it is added to text file `/clinical/exec/wgs_somatic/runlists/novaseq_runlist.txt` to keep track of which runs that have already been analyzed. If a new run has GMS-BT/AL samples, the pipeline starts for these samples. Output is placed in working directory `/clinical/data/wgs_somatic/cron/` and the final result files are then copied to webstore. You can find a more detailed description of the automation on GMS-BT confluence page.

## wgsadmin QC stats

A summary of the QC stats is generated for WGSadmin, who will check to make sure the completed run adheres to the required specifications (e.g. coverage, match check). By default the wrapper generates a combined summary for all runs in the batch.

When running the wrapper manually it is also possible to specify `-q`|`--qcsummary` to generate the QCsummary.

For standalone snakemake runs you can run the `combine_wgsadmin_summary` module on the outputdirs:

```{bash}
module load micromamba
micromamba activate /clinical/exec/wgs_somatic/env/wgs_somatic_env

python -m tools.wgs_admin_summary.combine_wgsadmin_qc_summary \
  --qc-summary-directory /path/to/qc_summary_outputdir \
  -o outputdir1 -o outputdir2 -o outputdir3
```

## Yearly statistics

After running the pipeline for the first time, a yearly\_statistics text file is created in the repo. Every time the pipeline is run, sample name and date/time is added to this text file.

## Simplified DAG

<img src="assets/wgs_somatic_simplified_DAG.png" alt="Simplified DAG" width="1000">

## Goals

- Have a high quality analysis of all types of genetic abberations (starting with SNVs and InDels, CNVs and SVs).
- Which is fast (because some of these samples can help treatment of urgent pediatric cases).
- Automated and connected to hospital systems so that it is not relied upon bioinformatician working-hours.
- Packaged into Singularities so that it can in the future be run on a cloud-platform like AWS.
- Connected to HCP to upload results and download data for analysis.
- Robust and well-documented to fit into the clinical requirements.
