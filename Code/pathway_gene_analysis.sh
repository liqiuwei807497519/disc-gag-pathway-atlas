#!/usr/bin/env bash
set -eu
# Run with the original public MAGMA executable, NCBI37.3 annotation and the EUR PLINK panel.
# Usage: bash pathway_gene_analysis.sh /path/magma /path/1000G_EUR /path/NCBI37.3.gene.loc /path/work
magma=$1
ld=$2
genes=$3
work=$4
"$magma" --annotate window=10,10 --snp-loc "$ld.bim" --gene-loc "$genes" --out "$work/mmap"
"$magma" --bfile "$ld" --pval "$work/r13_magma.pval" N=401038 --gene-annot "$work/mmap.genes.annot" --out "$work/R13_IDD"
"$magma" --gene-results "$work/R13_IDD.genes.raw" --set-annot "$work/GAG.sets" --out "$work/R13_GAG"

