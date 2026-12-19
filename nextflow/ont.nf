// The whole-stage and scatter/gather variants expose the same three downstream files.
def featureCommand(opt, threads, mode) {
    """
    python3 ${opt.root}/scripts/ont_features.py ${mode} --bam aligned.bam ${opt.source} \
        --genome genome.fa --gtf genes.gtf --sample ${opt.sample} --threads ${threads} \
        --output-dir transcriptome --output-bam features.bam --gene-assigns gene.tsv \
        --transcript-assigns transcript.tsv ${opt.args} 2>&1 | tee 04_gene.log
    test -s features.bam && test -s features.bam.bai
    """
}

process ONT_FEATURES {
    cpus { opt.cpus }
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'transcriptome/*'
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path tag_input
    path 'genome.fa'
    path 'genes.gtf'

    output:
    tuple path('features.bam'), path('features.bam.bai'), emit: bam
    path 'transcript.tsv', emit: tx
    path 'gene.tsv'
    path 'transcriptome/*', arity: '4'
    path '04_gene.log'

    script:
    'samtools faidx genome.fa\n' + featureCommand(opt, task.cpus, "--jobs ${opt.jobs}")
}

process ONT_PREPARE {
    input:
    val opt
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path 'genome.fa'
    path 'genes.gtf'

    output:
    path 'plan', emit: directory
    path 'plan/manifest.json'
    path 'plan/reference.fa.fai'

    script:
    """
    python3 ${opt.root}/scripts/ont_features.py prepare --bam aligned.bam --genome genome.fa \
        --gtf genes.gtf --output-dir plan
    """
}

process ONT_CHROMOSOME {
    tag "${number}"
    cpus { opt.cpus }

    input:
    val opt
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path 'genome.fa'
    path 'plan'
    val number

    output:
    // Also declare the contents. A directory alone survives removal of individual files.
    path 'shard_*', type: 'dir', emit: directory
    path 'shard_*/features.tsv.gz'
    path 'shard_*/transcriptome.fa'
    path 'shard_*/gffcompare.annotated.gtf'
    path 'shard_*/complete.json'

    script:
    def name = String.format('shard_%05d', number)
    """
    python3 ${opt.root}/scripts/ont_features.py chromosome --plan plan --number ${number} --bam aligned.bam \
        --genome genome.fa --threads ${task.cpus} ${opt.args} --output-dir ${name}
    test -s ${name}/complete.json
    """
}

process ONT_GATHER {
    cpus { opt.cpus }
    publishDir params.outdir, mode: 'copy', overwrite: true, pattern: 'transcriptome/*'
    publishDir "${params.outdir}/logs", mode: 'copy', overwrite: true, pattern: '*.log'
    input:
    val opt
    tuple path('aligned.bam'), path('aligned.bam.bai')
    path tag_input
    path 'genome.fa'
    path 'genes.gtf'
    path 'plan'
    path parts, stageAs: 'shards/*'

    output:
    tuple path('features.bam'), path('features.bam.bai'), emit: bam
    path 'transcript.tsv', emit: tx
    path 'gene.tsv'
    path 'transcriptome/*', arity: '4'
    path '04_gene.log'

    script:
    'mkdir -p shards\n' + featureCommand(opt, task.cpus, 'gather --plan plan --shards shards')
}
