#######################################
## SPACCa: Snakefile for CRAM to BAM ##
#######################################

import os
#conda_prefix = str(os.environ["CONDA_PREFIX"])

import sys
#sys.path.insert(1, conda_prefix+"/lib/python"+str(sys.version_info[0])+"."+str(sys.version_info[1])+"/site-packages")

from typing import List
import pathlib
import re
import numpy
import pandas as pd
import math
import glob
from itertools import combinations
import yaml


# Define general variables
### Genome FASTA: from 'genome_fasta' (config) or from the entry 'genome_id' of a genomes file ('genomes_file')
def genome_setting_error(message):
    sys.stdout.write("\033[1;31m\n!!! " + message + " !!!\n\n\033[0m")
    sys.stdout.flush()
    sys.exit(1)

def genome_config_string(value):
    # empty config values (e.g. 'genome_id:' with nothing after it) are read as None
    return "" if value is None else str(value).strip()

def genome_expand_path(path, base_dir = None):
    # '~' and $VARIABLES are expanded; relative paths of a genomes file are read from its folder (base_dir)
    path = os.path.expandvars(os.path.expanduser(genome_config_string(path)))
    if (path != "") and (base_dir is not None) and (not os.path.isabs(path)):
        path = os.path.normpath(os.path.join(base_dir, path))
    return path

genome_id = genome_config_string(config.get("genome_id"))
genomes_file = genome_config_string(config.get("genomes_file"))

if (genomes_file != ""):
    genomes_file = os.path.abspath(genome_expand_path(genomes_file))
    genome_source = "genome '" + genome_id + "' from " + genomes_file
    if not (os.path.isfile(genomes_file)):
        genome_setting_error("*genomes_file* does not exist: " + genomes_file)
    try:
        with open(genomes_file) as genomes_yaml:
            genomes_table = yaml.safe_load(genomes_yaml)
    except yaml.YAMLError as yaml_error:
        genome_setting_error("*genomes_file* is not a valid yaml file (" + genomes_file + "):\n" + str(yaml_error))
    if not (isinstance(genomes_table, dict) and (len(genomes_table) > 0)):
        genome_setting_error("*genomes_file* contains no genome: " + genomes_file)
    genomes_table = {str(k): v for k, v in genomes_table.items()}
    if (genome_id == ""):
        genome_setting_error("*genome_id* is empty: set it to one of the genomes in " + genomes_file + " (" + ", ".join(genomes_table) + ")")
    if not (genome_id in genomes_table):
        genome_setting_error("*genome_id* '" + genome_id + "' is not in " + genomes_file + "\nAvailable genomes: " + ", ".join(genomes_table))
    genome_entry = genomes_table[genome_id]
    if not (isinstance(genome_entry, dict) and ("fasta_path" in genome_entry)):
        genome_setting_error("The genome '" + genome_id + "' in " + genomes_file + " misses: fasta_path")
    genome_fasta = genome_expand_path(genome_entry["fasta_path"], os.path.dirname(genomes_file))
else:
    genome_source = "'genome_fasta' of the config"
    genome_fasta = genome_expand_path(config.get("genome_fasta"))


### working directory
home_dir = os.path.join(config["bam_out_directory"],"")
#shell('mkdir -p {home_dir}')
workdir: home_dir


### Check of the genome FASTA (after 'workdir': a relative path is checked as the rules will read it)
if (genome_fasta == ""):
    genome_setting_error("No genome FASTA given: set *genome_fasta*, or *genomes_file* and *genome_id*")
if not (os.path.isfile(genome_fasta)):
    genome_setting_error("The genome FASTA does not exist: '" + genome_fasta + "' (" + genome_source + ")")
sys.stdout.write("\033[1;36mGenome FASTA: " + genome_fasta + " (" + genome_source + ")\n\033[0m")
sys.stdout.flush()


# get the unique samples names and other variables
if not (os.path.exists(config["cram_directory"])):
    os.system("printf '\033[1;31m\\n!!! *cram_directory* does not exist !!!\\n\\n\033[0m'")


CRAMFILES = []
# Iterate directory
for file in os.listdir(config["cram_directory"]):
    # check only text files
    if file.endswith(".cram"):
        CRAMFILES.append(file)

CRAMNAMES = numpy.unique([re.sub("[.]cram$", "", i) for i in CRAMFILES])


### Generation of global wildcard_constraints
# Function to handle the values for the wilcards
def constraint_to(values: List[str]) -> str:
    """
    From a list, return a regular expression allowing each
    value and not other.
    ex: ["a", "b", "v"] -> (a|b|v)
    """
    if isinstance(values, str):
            raise ValueError("constraint_to(): Expected a list, got str instead")
    return "({})".format("|".join(values))

wildcard_constraints:
    CRAMS = constraint_to(CRAMNAMES)


# ruleorder: fastQC_filtered_BAM > normalized_bigWig > raw_bigWig

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================
# Function to run all funtions

rule A_initialization:
    input:
        bam = expand(os.path.join(config["bam_out_directory"], "{crams}.bam"), crams = CRAMNAMES),
        bam_bai = expand(os.path.join(config["bam_out_directory"], "{crams}.bam.bai"), crams = CRAMNAMES)
    threads: 1
    shell:
        """
        printf '\033[1;36mCrams converted to bams!\\n\033[0m'
        """

# ========================================================================================
# >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
# ========================================================================================


# samtools cram to bam -----------------------------------------------------------------------------
rule B_cram_to_bam:
    input:
        cram = os.path.join(config["cram_directory"], "{CRAMS}.cram")
    output:
        bam = os.path.join(config["bam_out_directory"], "{CRAMS}.bam"),
        bam_bai = os.path.join(config["bam_out_directory"], "{CRAMS}.bam.bai")
    params:
        sample = "{CRAMS}",
        genome_fasta = genome_fasta,
        log_dir = os.path.join(config["bam_out_directory"], "log_cramToBam/")
    threads:
        max(math.floor(workflow.cores/len(CRAMNAMES)), 1)
    log:
        out = os.path.join(config["bam_out_directory"], "log_cramToBam/{CRAMS}_cramToBam_samtools.log")
    shell:
        """
        printf '\033[1;36mProccessing: {params.sample}...\\n\033[0m'

        mkdir -p {params.log_dir}

        $CONDA_PREFIX/bin/samtools view -@ {threads} -b -T {params.genome_fasta} -o {output.bam} {input.cram} &> {log.out}
        $CONDA_PREFIX/bin/samtools index -@ {threads} -b {output.bam} {output.bam_bai}
        """


# ------------------------------------------------------------------------------
#                                 END pipeline
# ------------------------------------------------------------------------------
