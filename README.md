# Bacillus subtilis Whole-Genome Sequencing Analysis

## Project overview

A reproducible Nextflow workflow for bacterial whole-genome
sequencing analysis, using publicly available Illumina
paired-end sequencing data from Bacillus subtilis strain SB-14.

## Dataset

- SRA accession: SRR8560781
- BioProject: PRJNA438195
- Reference organism: Bacillus subtilis subsp. subtilis strain 168
- Reference assembly: GCF_000009045.1
- Reference chromosome: NC_000964.3

## Analysis workflow

1. Raw read quality assessment using FastQC.
2. Read trimming using fastp.
3. Post-trimming quality assessment.
4. Reference indexing using BWA.
5. Read alignment using BWA-MEM.
6. BAM sorting and indexing using SAMtools.
7. Variant calling using BCFtools.
8. Variant filtering.
9. Coding consequence annotation using BCFtools csq.
10. Preliminary variant read-level validation.

## Preliminary computational results

- Mean genome coverage: approximately 89.26%.
- Mean sequencing depth: approximately 293.55x.
- Filtered variant records: 246,235.
- Predicted frameshift annotations: 66.

These results are preliminary and require further quality
assessment and biological interpretation.

## Software

- Nextflow
- FastQC
- fastp
- BWA
- SAMtools
- BCFtools
- MultiQC
- Python

## Scientific limitations

The analysis compares strain SB-14 with reference strain 168.
Differences cannot automatically be interpreted as mutations
induced by a particular experimental treatment.

Matched controls and additional validation would be necessary
to establish treatment-associated mutations.

## Reproducibility

Large sequencing files, reference genome files and alignment
files are excluded from this Git repository. They must be
obtained separately using their respective accession numbers.
