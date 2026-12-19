process WHITELISTS {
    publishDir "${params.outdir}/barcodes", mode: 'copy', overwrite: true

    input:
    val opt
    path barcodes, stageAs: 'input/*'

    output:
    tuple path('barcode_3prime_26bp.txt'), path('barcode_5prime_26bp.txt')

    script:
    """
    shopt -s dotglob
    ${opt.root}/target/release/generate_26bp_whitelists --barcode-list-10bp input/* \
        --out-3p barcode_3prime_26bp.txt --out-5p barcode_5prime_26bp.txt
    """
}

process GLYCINE {
    cpus { opt.cpus }
    publishDir "${params.outdir}/glycine", mode: 'copy', overwrite: true, pattern: '*.gz'
    publishDir "${params.outdir}/glycine", mode: 'copy', overwrite: true, pattern: '*.txt'
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'

    input:
    val opt
    path reads, stageAs: 'raw/*'

    output:
    path '*.full-length-plus-rescued.fq.gz', emit: fastq
    path '*.identifying_statistic.txt', emit: stats
    path '00_glycine.log', emit: log

    script:
    """
    shopt -s dotglob
    ${opt.root}/target/release/flora glycine --fastq raw/* --outdir . --sample ${opt.sample} \
        --total-threads ${task.cpus} ${opt.args} 2>&1 | tee 00_glycine.log
    """
}

process COMPRESS_FULL_LENGTH {
    input:
    path 'input.fastq'
    output:
    path 'full.fq.gz'
    script:
    'gzip -c input.fastq > full.fq.gz'
}

// Keep the producer and mapper together in light mode. In checkpoint mode
// the compressed cDNA is a required output and the mapper can restart alone.
process STREAM_ALIGN {
    cpus { opt.cpus }
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'upstream/*', saveAs: { name ->
        name.endsWith('/read_assigned_cell.csv.gz') ? null : name
    }
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'

    input:
    val opt
    path 'full.fq.gz'
    tuple path('bc3.txt'), path('bc5.txt')
    path 'genome.fa'
    path 'genes.bed'
    path index, stageAs: 'genome.mmi'

    output:
    path 'upstream/*', arity: '14', emit: tables
    tuple path('aligned.bam'), path('aligned.bam.bai'), emit: alignment
    path '01_alignment.log'

    script:
    """
    python3 ${opt.root}/nextflow/upstream.py stream --threads ${task.cpus} ${opt.args} 2>&1 | tee 01_alignment.log
    """
}

process ANALYZE {
    cpus { opt.cpus }
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'upstream/*', saveAs: { name ->
        name.endsWith('/read_assigned_cell.csv.gz') ? null : name
    }
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'

    input:
    val opt
    path 'full.fq.gz'
    tuple path('bc3.txt'), path('bc5.txt')

    output:
    path 'upstream/*', arity: '14', emit: tables
    path 'cdna.fastq.gz', emit: cdna
    path '02_dual_barcode.log'

    script:
    """
    python3 ${opt.root}/nextflow/upstream.py analyze --threads ${task.cpus} ${opt.args} 2>&1 | tee 02_dual_barcode.log
    """
}

process ALIGN {
    cpus { opt.cpus }
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    path 'cdna.fastq.gz'
    path 'genome.fa'
    path 'genes.bed'
    path index, stageAs: 'genome.mmi'

    output:
    tuple path('aligned.bam'), path('aligned.bam.bai'), emit: alignment
    path '01_alignment.log'

    script:
    """
    python3 ${opt.root}/nextflow/upstream.py align --threads ${task.cpus} ${opt.args} 2>&1 | tee 01_alignment.log
    """
}

process READ_TAGS {
    input:
    val opt
    path tables, stageAs: 'upstream/*'
    output:
    path 'read_tags.tsv'
    script:
    """
    ${opt.root}/target/release/prepare_read_tags --input upstream/read_assigned_cell.csv.gz --output read_tags.tsv
    """
}

process TAG_BAM {
    cpus { opt.cpus }
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path 'read_tags.tsv'

    output:
    tuple path('cb.bam'), path('cb.bam.bai'), emit: tagged
    path '03_bam_tagging.log'

    script:
    """
    ${opt.root}/target/release/add_cb_ur_tags --bam aligned.bam --tags read_tags.tsv \
        --output cb.bam --threads ${task.cpus} 2>&1 | tee 03_bam_tagging.log
    """
}
