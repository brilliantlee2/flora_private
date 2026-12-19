process UMI_CLUSTER {
    cpus { opt.cpus }
    publishDir "${params.outdir}/matrix", mode: 'copy', overwrite: true, pattern: '*.bam*'
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    tuple path('features.bam'), path('features.bam.bai')

    output:
    tuple path('*.filtered.tagged.sorted.bam'), path('*.filtered.tagged.sorted.bam.bai'), emit: bam
    path '04_umi.log'

    script:
    """
    ${opt.root}/target/release/cluster_umis_allbam --output ${opt.sample}.filtered.tagged.sorted.bam \
        --ref_interval ${opt.interval} --cell_gene_max_reads ${opt.cap} --threads ${task.cpus} \
        features.bam 2>&1 | tee 04_umi.log
    """
}

process GENE_COUNTS {
    publishDir "${params.outdir}/matrix", mode: 'copy', overwrite: true, pattern: '*.gene_expression.tsv'
    input:
    val opt
    tuple path('tagged.bam'), path('tagged.bam.bai')
    output:
    path 'cell_umi_gene.tsv', emit: cells
    path '*.gene_expression.tsv', emit: gene
    script:
    """
    ${opt.root}/target/release/cell_umi_gene_table --output cell_umi_gene.tsv \
        --gene-expression-output ${opt.sample}.gene_expression.tsv tagged.bam
    """
}

process ISOFORM_COUNTS {
    publishDir "${params.outdir}/matrix", mode: 'copy', overwrite: true, pattern: '*.isoform_expression.tsv'
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    tuple path('tagged.bam'), path('tagged.bam.bai')
    path 'transcript.tsv'
    output:
    path '*.isoform_expression.tsv', emit: isoform
    path '05_isoform.log'
    script:
    """
    ${opt.root}/target/release/isoform_expression --output ${opt.sample}.isoform_expression.tsv \
        tagged.bam transcript.tsv 2>&1 | tee 05_isoform.log
    """
}

process MEX {
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    val opt
    path 'gene.tsv'
    path 'isoform.tsv'
    output:
    // Four MEX sets of barcodes, features and matrix plus the processing summary.
    path 'matrix/*/*', arity: '12'
    path 'matrix/*.matrix_processing.json'
    script:
    """
    python3 ${opt.root}/scripts/ont_matrices.py --gene-tsv gene.tsv --transcript-tsv isoform.tsv \
        --output-dir matrix --sample ${opt.sample}
    """
}

process RNA_CLUSTER {
    cpus { opt.cpus }
    publishDir "${params.outdir}/matrix", mode: 'copy', overwrite: true
    input:
    val opt
    path 'gene.tsv'
    output:
    path '*.rna_cluster.tsv'
    script:
    """
    NUMBA_NUM_THREADS=${task.cpus} python3 ${opt.root}/scripts/rna_cluster_analysis.py \
        --input gene.tsv --output ${opt.sample}.rna_cluster.tsv
    """
}

process SATURATION {
    publishDir "${params.outdir}/qc", mode: 'copy', overwrite: true
    input:
    val opt
    path 'cell_umi_gene.tsv'
    output:
    tuple path('*.saturation.tsv'), path('*.saturation_curves.png')
    script:
    """
    ${opt.root}/target/release/saturation --input cell_umi_gene.tsv --output-tsv ${opt.sample}.saturation.tsv
    python3 ${opt.root}/scripts/Saturation.py --plot-existing-tsv ${opt.sample}.saturation.tsv \
        --output-png ${opt.sample}.saturation_curves.png
    """
}

process RNA_QC {
    cpus { opt.cpus }
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'qc/*'
    publishDir "${params.outdir}/upstream", mode: 'copy', overwrite: true, pattern: 'knees/*', saveAs: { name -> name.tokenize('/').last() }
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'

    input:
    val opt
    path tables, stageAs: 'upstream/*'
    path 'cell_umi_gene.tsv'
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path 'full.fq.gz'
    path 'read_tags.tsv'
    path 'transcript.tsv'
    tuple path('bc3.txt'), path('bc5.txt')
    path stats, stageAs: 'glycine.stats'
    path glylog, stageAs: 'glycine.log'

    output:
    path 'qc/*', arity: '6', emit: metrics
    path 'knees/*', arity: '2', emit: knees
    path '06_qc.log'
    script:
    """
    python3 ${opt.root}/nextflow/qc.py metrics --sample ${opt.sample} --threads ${task.cpus} \
        ${opt.knee} 2>&1 | tee 06_qc.log
    """
}

process REPORT {
    publishDir "${params.outdir}/qc", mode: 'copy', overwrite: true
    input:
    val opt
    path metrics, stageAs: 'qc/*'
    path knees, stageAs: 'knees/*'
    path tables, stageAs: 'upstream/*'
    tuple path('saturation.tsv'), path('saturation.png')
    path 'cluster.tsv'
    path stats, stageAs: 'glycine.stats'

    output:
    path '*.single_cell_report.html'
    path 'metrics_summary.xlsx'
    path '*.parameters.tsv'
    script:
    """
    printf '%s' ${opt.table} > parameters.tsv
    python3 ${opt.root}/nextflow/qc.py report --sample ${opt.sample} --species ${opt.species}
    mv parameters.tsv ${opt.sample}.parameters.tsv
    """
}
