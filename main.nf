nextflow.enable.dsl=2

// ======================================================
// 1. PARAMETERS
// ======================================================

params.reads      = "data/*_{R1,R2}.fastq.gz"
params.reference  = "reference/reference.fa"
params.outdir     = "results"

params.min_qual   = 30
params.min_depth  = 10


// ======================================================
// 2. RAW READ QUALITY CONTROL
// ======================================================

process FASTQC_RAW {

    tag "$sample_id"

    publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

    cpus 2

    input:
    tuple val(sample_id), path(reads)

    output:
    path("*_fastqc.zip"), emit: zip

    script:
    """
    fastqc --threads ${task.cpus} ${reads}
    """
}


// ======================================================
// 3. READ TRIMMING
// ======================================================

process TRIM_READS {

    tag "$sample_id"

    publishDir "${params.outdir}/trimmed", mode: 'copy'

    cpus 2

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1.trimmed.fastq.gz"),
          path("${sample_id}_R2.trimmed.fastq.gz"),
          emit: reads

    path("${sample_id}.fastp.html"), emit: html
    path("${sample_id}.fastp.json"), emit: json

    script:
    """
    fastp \
        --in1 ${reads[0]} \
        --in2 ${reads[1]} \
        --out1 ${sample_id}_R1.trimmed.fastq.gz \
        --out2 ${sample_id}_R2.trimmed.fastq.gz \
        --thread ${task.cpus} \
        --html ${sample_id}.fastp.html \
        --json ${sample_id}.fastp.json
    """
}


// ======================================================
// 4. QUALITY CONTROL AFTER TRIMMING
// ======================================================

process FASTQC_TRIMMED {

    tag "$sample_id"

    publishDir "${params.outdir}/fastqc_trimmed", mode: 'copy'

    cpus 2

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    path("*_fastqc.zip"), emit: zip

    script:
    """
    fastqc --threads ${task.cpus} ${read1} ${read2}
    """
}


// ======================================================
// 5. REFERENCE GENOME INDEXING
// ======================================================

process INDEX_REFERENCE {

    publishDir "${params.outdir}/reference_index", mode: 'copy'

    cpus 2

    input:
    path(reference)

    output:
    path("bwa_index"), emit: index_dir

    script:
    """
    mkdir -p bwa_index

    bwa index \
        -p bwa_index/reference \
        ${reference}
    """
}


// ======================================================
// 6. READ ALIGNMENT
// ======================================================

process ALIGN_READS {

    tag "$sample_id"

    publishDir "${params.outdir}/alignment", mode: 'copy'

    cpus 4
    memory '8 GB'

    input:
    tuple val(sample_id),
          path(read1),
          path(read2),
          path(index_dir)

    output:
    tuple val(sample_id),
          path("${sample_id}.sorted.bam"),
          path("${sample_id}.sorted.bam.bai"),
          emit: bam

    script:
    """
    bwa mem \
        -t ${task.cpus} \
        ${index_dir}/reference \
        ${read1} \
        ${read2} \
    | samtools sort \
        -@ 1 \
        -o ${sample_id}.sorted.bam -

    samtools index \
        ${sample_id}.sorted.bam
    """
}


// ======================================================
// 7. VARIANT CALLING
// ======================================================

process CALL_VARIANTS {

    tag "$sample_id"

    publishDir "${params.outdir}/variants_raw", mode: 'copy'

    cpus 2
    memory '6 GB'

    input:
    tuple val(sample_id),
          path(bam),
          path(bai),
          path(reference)

    output:
    tuple val(sample_id),
          path("${sample_id}.raw.vcf.gz"),
          path("${sample_id}.raw.vcf.gz.tbi"),
          emit: vcf

    script:
    """
    bcftools mpileup \
        -Ou \
        -f ${reference} \
        ${bam} \
    | bcftools call \
        --ploidy 1 \
        -mv \
        -Oz \
        -o ${sample_id}.raw.vcf.gz

    bcftools index -t ${sample_id}.raw.vcf.gz
    """
}


// ======================================================
// 8. VARIANT FILTERING
// ======================================================

process FILTER_VARIANTS {

    tag "$sample_id"

    publishDir "${params.outdir}/variants_filtered", mode: 'copy'

    cpus 2

    input:
    tuple val(sample_id),
          path(vcf),
          path(vcf_index)

    output:
    tuple val(sample_id),
          path("${sample_id}.filtered.vcf.gz"),
          path("${sample_id}.filtered.vcf.gz.tbi"),
          emit: filtered_vcf

    script:
    """
    bcftools filter \
        -i "QUAL >= ${params.min_qual} && INFO/DP >= ${params.min_depth}" \
        -Oz \
        -o ${sample_id}.filtered.vcf.gz \
        ${vcf}

    bcftools index -t ${sample_id}.filtered.vcf.gz
    """
}


// ======================================================
// 9. COMBINED QUALITY REPORT
// ======================================================

process MULTIQC {

    publishDir "${params.outdir}/multiqc", mode: 'copy'

    cpus 2

    input:
    path(qc_files)

    output:
    path("multiqc_report.html"), emit: report
    path("multiqc_report_data"), emit: data

    script:
    """
    multiqc . \
        --force \
        --filename multiqc_report.html
    """
}


// ======================================================
// 10. WORKFLOW: CONNECT ALL PROCESSES
// ======================================================

workflow {

    // Input channels
    read_pairs = Channel.fromFilePairs(
        params.reads,
        checkIfExists: true
    )

    reference = Channel.value(file(params.reference))


    // Raw quality control and trimming
    FASTQC_RAW(read_pairs)

    TRIM_READS(read_pairs)

    FASTQC_TRIMMED(TRIM_READS.out.reads)


    // Reference indexing
    INDEX_REFERENCE(reference)


    // Combine trimmed reads with the indexed reference
    indexed_reads = TRIM_READS.out.reads.combine(
        INDEX_REFERENCE.out.index_dir.first()
    )

    ALIGN_READS(indexed_reads)


    // Combine aligned BAM files with the reference FASTA
    bam_with_reference = ALIGN_READS.out.bam.combine(reference)

    CALL_VARIANTS(bam_with_reference)


    // Filter called variants
    FILTER_VARIANTS(CALL_VARIANTS.out.vcf)


    // Collect quality reports for MultiQC
    qc_reports = FASTQC_RAW.out.zip
        .flatten()
        .mix(
            FASTQC_TRIMMED.out.zip.flatten(),
            TRIM_READS.out.json
        )
        .collect()

    MULTIQC(qc_reports)
}