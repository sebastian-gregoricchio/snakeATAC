---
title: "changeLog"
---

# snakeATAC [<img src="https://raw.githubusercontent.com/sebastian-gregoricchio/snakeATAC/main/resources/snakeATAC_logo.svg" align="right" height = 150/>](https://sebastian-gregoricchio.github.io/snakeATAC)
[![forks](https://img.shields.io/github/forks/sebastian-gregoricchio/snakeATAC?style=social)](https://github.com/sebastian-gregoricchio/snakeATAC/fork)


<br>

#### [v0.1.4](https://github.com/sebastian-gregoricchio/snakeATAC/releases/tag/0.1.4) - not released yet
* **Genomes file** (all workflows): the genome can be described in a genomes file and chosen with two new top-level parameters, `genomes_file` and `genome_id`, also from the command line (`--config genomes_file="/path/to/snakeATAC_genomes.yaml" genome_id="hg38"`). Each genome entry has `fasta_path`, `blacklist`, `effective_genome_size`, `ignore_for_normalization` (string or list) and `dbSNP`; relative paths are read from the folder of the genomes file, and `~` and environment variables are expanded. When `genomes_file` is set, all genome values come from the entry: `genomic_annotations` and `somatic_variants > dbsnp_file` (analyses) and `genome_fasta` (reads mapping, CRAM-to-BAM) are ignored, and a missing key stops the pipeline. With `genomes_file: ""` (default) the configuration files work as before. The format is the same as the genomes file of [SPACCa](https://github.com/sebastian-gregoricchio/SPACCa), so one file can be used by both pipelines. In the analyses configuration `genome_id` moved from `genomic_annotations` to the top level; configuration files with the old layout still work.
* **Example genomes file** `config/snakeATAC_genomes.yaml` with hg38, hg19, hs1 (T2T-CHM13v2.0), mm10, mm9, mm39, dm6, dm3, danRer11, danRer10, ce11, TAIR10 and ASM294v2 (*S. pombe*): effective genome sizes for 50 bp reads from the [deepTools table](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), chromosomes to ignore for the normalization and placeholder paths. It replaces `resources/chromosomes_sizes_for_normalization.yaml`, which is removed. Compared with that file, the effective genome sizes are now the deepTools values for 50 bp reads (the file had mostly numbers of non-N bases, the same value, 2900338458, for hg19 and hg38, and the dm6 value for dm3). The wiki explains how to compute the value for other read lengths.
* **Checks at the start** (all workflows): the pipeline prints the genome that it uses and stops with a message when the genomes file or the genome is missing, when the effective genome size is not a whole number, when the FASTA, the blacklist or the dbSNP file (with `call_SNPs` or `call_indels`) does not exist, or when `call_CNV` is on with a genome that CopywriteR does not support (hg18, hg19, hg38, mm9 and mm10; ids such as `hg38_noalt` are accepted). Before, a missing blacklist or dbSNP file made only the steps that used it fail.
* **Optional blacklist** (analyses): `blacklist: ""` runs without blacklist (fragments not filtered for blacklisted regions, deepTools without `--blackListFileName`, peaks not de-blacklisted, TOBIAS without `--blacklist`).
* **New default effective genome size** (analyses configuration): `effective_genomeSize: 2708135512`, the deepTools value of hg38 for 50 bp reads (appropriate when reads are filtered by MAPQ); it was 2900338458. It is used only by MACS3 as genome size (`-g`, genome-wide background of the peak calling); the RPM and peak-based normalizations do not use it. To keep the previous value set `effective_genomeSize: 2900338458`.

#### [v0.1.3](https://github.com/sebastian-gregoricchio/snakeATAC/releases/tag/0.1.3) - November 22<sup>th</sup> 2026
* **Filtered BAMs keep complete read pairs only** (mapping and analyses workflows). The MAPQ filter and the removal of chrM/other chromosomes act on single reads, so a read whose mate was removed stayed in the BAM as an orphan that still carried the old proper-pair flag, mate position and TLEN: R1 and R2 counts differed in the `*_mapq*_sorted_woMT_*dup.bam` files and MACS3 (`-f BAMPE`) counted orphan R1 reads as complete fragments. After the chromosome filter, mates are now re-paired (`samtools collate` + `samtools fixmate -m`) and only primary, properly paired alignments are kept (`samtools view -f 2 -F 2828`) before duplicate marking. Secondary and supplementary alignments (e.g. `bwa mem -M` split hits) are removed as well. Output file names are unchanged; the step is streamed and leaves no intermediate files.
* Analyses workflow: `gatk FixMateInformation` removed from the BAM filtering (it leaves orphan reads unchanged). The mate CIGAR (MC) tags required by `MarkDuplicatesWithMateCigar` are now added by `samtools fixmate -m`.
* Analyses workflow, UMI-aware duplicate marking: the output BAM is now named `*_mapq*_sorted_woMT_*dup.bam` as expected by all downstream rules (it was `*_mapq*_*dup_sorted.bam`, which stopped UMI runs with a missing-input error).
* **Peak-based normalization** (default ON, with at least 2 samples): DESeq2-like median-of-ratios size factors computed on the consensus peaks (`03_Normalization/peakBased_normalized/peakBased_size_factors.tsv`) and the corresponding normalized bigWigs (RPM / size factor). Group averages are written in `03_Normalization/peakBased_normalized_merged/` when groups are defined. New config section `peak_calling > peak_based_normalization` (`perform_peak_based_normalization`, `bigWig_binSize`).
* **CNA correction fixed**: copy numbers are rounded to integers (round(ploidy x 2<sup>log2</sup>)), gains and losses beyond `CNA_threshold` are both corrected (CN = 0 is not corrected), the signal is divided by CN/ploidy and `CNA_threshold` is no longer truncated to an integer. New config parameter `copy_number_variation > ploidy` (default 2).
* Consensus peaks are built only from the declared `*_peaks.narrowPeak` files (the previous glob also included the `*_peaks_chr.narrowPeak` copies, duplicating every peak for genomes without the "chr" prefix).
* `ignore_for_normalization` is split on any whitespace.
* The "chr" prefix check before BINDetect no longer fails on genomes without "chr" chromosome names.

<br>

#### [v0.1.2](https://github.com/sebastian-gregoricchio/snakeATAC/releases/tag/0.1.2) - July 5<sup>th</sup> 2026
* Optimization of the differential TF footprint rules
* Fixing bugs in the plotting of the footprint profiles

<br>


#### [v0.1.1](https://github.com/sebastian-gregoricchio/snakeATAC/releases/tag/0.1.1) - November 3<sup>rd</sup> 2023
* A major updated will follow: this release is to stabilize the current version which will be deprecated later.

<br>

#### [v0.1.0](https://github.com/sebastian-gregoricchio/snakeATAC/releases/tag/0.1.0) - March 15<sup>th</sup> 2023
* First release
