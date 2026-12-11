#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// Parameters
params.fastq_dir = "/home/projectadmin/isky20/01.projects/15.wgs"
params.outdir    = "/home/projectadmin/isky20/01.projects/15.wgs/results"
params.ref       = "/home/projectadmin/isky20/99.ref/ref_bwamem2_19_38/GRCh38"
params.threads   = 8

// Containers
params.bwamem2   = "/home/projectadmin/isky20/02.software/sifs/bwamem2_2.3.sif"
params.sambamba  = "/home/projectadmin/isky20/02.software/sifs/sambamba.sif"




// Input channel
Channel
    .fromFilePairs("${params.fastq_dir}/*_{1,2}.fq.gz", flat: true)
    .set { fastq_pairs }

// Workflow
workflow {
    aligned   = ALIGN(fastq_pairs)
    converted = CONVERT(aligned)
    sorted    = SORT(converted)
    final_bam = MARKDUP(sorted)
    INDEX(final_bam)
    FLAGSTAT(final_bam)
}

// Step 1 — Align
process ALIGN {
    tag "$sample_id"
    maxForks 4

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.sam")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.bwamem2} bwa-mem2 mem \
        -v 3 \
        -M \
        -c 250 \
        -t ${params.threads} \
        -R "@RG\\tID:${sample_id}\\tPL:illumina\\tPU:${sample_id}\\tSM:${sample_id}" \
        ${params.ref} \
        \$PWD/${r1} \
        \$PWD/${r2} \
        > ${sample_id}.sam
    """
}

// Step 2 — Convert SAM to BAM
process CONVERT {
    tag "$sample_id"
    maxForks 4

    input:
    tuple val(sample_id), path(sam)

    output:
    tuple val(sample_id), path("${sample_id}.bam")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.sambamba} sambamba view \
        -S -f bam \
        ${sam} \
        -o ${sample_id}.bam

    rm -f ${sam}
    """
}

// Step 3 — Sort BAM
process SORT {
    tag "$sample_id"
    maxForks 4

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_sorted.bam")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.sambamba} sambamba sort \
        -t ${params.threads} \
        -o ${sample_id}_sorted.bam \
        ${bam}

    rm -f ${bam}
    """
}

// Step 4 — Markdup
process MARKDUP {
    tag "$sample_id"
    maxForks 4
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample_id), path(sorted_bam)

    output:
    tuple val(sample_id), path("${sample_id}.bam")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.sambamba} sambamba markdup \
        -r \
        -t ${params.threads} \
        ${sorted_bam} \
        ${sample_id}.bam

    rm -f ${sorted_bam}
    """
}

// Step 5 — Index
process INDEX {
    tag "$sample_id"
    maxForks 4
    publishDir "${params.outdir}/bam", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    path("${sample_id}.bam.bai")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.sambamba} sambamba index \
        -t ${params.threads} \
        ${bam}
    """
}

// Step 6 — Flagstat
process FLAGSTAT {
    tag "$sample_id"
    maxForks 4
    publishDir "${params.outdir}/qc/flagstat", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    path("${sample_id}_flagstat.txt")

    script:
    """
    singularity exec \
        --bind /home/projectadmin/isky20/01.projects/13.bam_issue \
        --bind /mnt/datastore \
        ${params.sambamba} sambamba flagstat \
        -t ${params.threads} \
        ${bam} \
        > ${sample_id}_flagstat.txt
    """
}
