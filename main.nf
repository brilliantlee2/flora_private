nextflow.enable.dsl = 2

include { WHITELISTS; GLYCINE; COMPRESS_FULL_LENGTH; STREAM_ALIGN; ANALYZE; ALIGN; READ_TAGS; TAG_BAM } from './nextflow/upstream'
include { ONT_FEATURES; ONT_PREPARE; ONT_CHROMOSOME; ONT_GATHER } from './nextflow/ont'
include { UMI_CLUSTER; GENE_COUNTS; ISOFORM_COUNTS; MEX; RNA_CLUSTER; SATURATION; RNA_QC; REPORT } from './nextflow/counts'

// Resolve paths on the launch host every time, even on -resume. Pass options
// and executable fingerprints to just the tasks that depend on them.
def settings(options) {
    def helper = projectDir.resolve('nextflow/resolve.py').toString()
    def proc = new ProcessBuilder('python3', helper).redirectError(ProcessBuilder.Redirect.INHERIT).start()
    proc.outputStream.withWriter('UTF-8') { writer -> writer.write(groovy.json.JsonOutput.toJson(options)) }
    def result = proc.inputStream.text
    if (proc.waitFor() != 0) error 'Flora preflight failed. See the error above.'
    return new groovy.json.JsonSlurper().parseText(result)
}

def optionsFor(cfg, keys, threads = 1, extra = [:]) {
    def fingerprints = keys.tokenize().collectEntries { k -> [(k): cfg.hashes[k]] }
    return [root: cfg.root, sample: cfg.p.sample_id, cpus: threads, versions: fingerprints] + extra
}

workflow {
    if (params.containsKey('help') && params.help) {
        log.info """Flora | single-species ONT
nextflow run main.nf --fastq_dir DIR --ref_dir DIR --sample_id NAME --barcode_list_10bp FILE --outdir DIR
  --fastq FILE or --full_length_fastq FILE may replace --fastq_dir.
  --mode light|checkpoint       stream cDNA or cache it for a separate alignment
  --ont_mode chromosome|stage   restart individual chromosomes or the whole ONT stage
  --ont_writeback stream|sqlite use ordered shards (chromosome default) or rebuild indexes
  --threads N --cluster_threads N --glycine_threads N --ont_jobs N
  -resume [session-id]          reuse completed tasks in the same work directory
See docs/nextflow.md for setup, parameters and cache retention."""
        return
    }
    def cfg = settings(params)
    def p = cfg.p
    def genome = file(p.gene_fasta)
    def gtf = file(p.isoform_gtf)
    def bed = file(p.junction_bed)
    def index = p.genome_mmi ? file(p.genome_mmi) : []
    def lists = WHITELISTS(optionsFor(cfg, 'generate_26bp_whitelists'), file(p.barcode_list_10bp))
    def full
    def stats
    def glylog
    if (p.skip_glycine) {
        def supplied = file(p.full_length_fastq)
        full = p.full_length_fastq.toLowerCase().endsWith('.gz') ? supplied : COMPRESS_FULL_LENGTH(supplied)
        stats = []
        glylog = []
    } else {
        def gly = GLYCINE(optionsFor(cfg, 'flora', p.glycine_threads, [args: cfg.gly]), cfg.reads.collect { f -> file(f) })
        full = gly.fastq
        stats = gly.stats
        glylog = gly.log
    }

    def tables
    def alignment
    def tools = "upstream.py python samtools ${p.genome_aligner}"
    if (p.mode == 'light') {
        def stream = STREAM_ALIGN(optionsFor(cfg, "flora ${tools}", p.threads, [args: cfg.analyze + ' ' + cfg.align + ' ' + cfg.temp]),
                                  full, lists, genome, bed, index)
        tables = stream.tables
        alignment = stream.alignment
    } else {
        def analyzed = ANALYZE(optionsFor(cfg, 'upstream.py python flora', p.threads, [args: cfg.analyze + ' ' + cfg.temp]), full, lists)
        tables = analyzed.tables
        alignment = ALIGN(optionsFor(cfg, tools, p.threads, [args: cfg.align + ' ' + cfg.temp]), analyzed.cdna, genome, bed, index).alignment
    }
    def tags = READ_TAGS(optionsFor(cfg, 'prepare_read_tags'), tables)
    def tagInput = p.ont_inline_cb_ur ? tags : TAG_BAM(optionsFor(cfg, 'add_cb_ur_tags', p.cluster_threads), alignment, tags).tagged
    def source = p.ont_inline_cb_ur ? '--read-tags read_tags.tsv' : '--tagged-bam cb.bam'
    def ontTools = 'ont_features.py python pysam stringtie gffread gffcompare minimap2 samtools'
    def outputTools = p.ont_writeback == 'stream' ? ontTools + ' ont_read_ids.py' : ontTools
    def ontOpts = optionsFor(cfg, outputTools, p.cluster_threads, [source: source, args: cfg.ont])
    def features
    if (p.ont_mode == 'stage') {
        features = ONT_FEATURES(ontOpts + [jobs: p.ont_jobs], alignment, tagInput, genome, gtf)
    } else {
        def plan = ONT_PREPARE(optionsFor(cfg, 'ont_features.py python pysam'), alignment, genome, gtf).directory
        def numbers = plan.flatMap { dir ->
            def manifest = new groovy.json.JsonSlurper().parseText(dir.resolve('manifest.json').text)
            manifest.chromosomes.collect { row -> row.number }
        }
        def perChrom = Math.max(1, p.cluster_threads.intdiv(p.ont_jobs))
        def shards = ONT_CHROMOSOME(optionsFor(cfg, ontTools, perChrom, [args: cfg.ont]), alignment, genome, plan, numbers)
        // toList emits an empty list for a sample with no mapped chromosomes.
        def ordered = shards.directory.toList().map { paths -> paths.sort { item -> item.name } }
        features = ONT_GATHER(ontOpts, alignment, tagInput, genome, gtf, plan, ordered)
    }

    def umi = UMI_CLUSTER(optionsFor(cfg, 'cluster_umis_allbam', p.cluster_threads,
                                     [cap: p.cell_gene_max_reads, interval: p.ref_interval]), features.bam)
    def counts = GENE_COUNTS(optionsFor(cfg, 'cell_umi_gene_table'), umi.bam)
    def iso = ISOFORM_COUNTS(optionsFor(cfg, 'isoform_expression'), umi.bam, features.tx)
    MEX(optionsFor(cfg, 'ont_matrices.py python scipy numpy'), counts.gene, iso.isoform)
    def clusters = RNA_CLUSTER(optionsFor(cfg, 'rna_cluster_analysis.py python numpy pandas scipy scanpy anndata leidenalg igraph',
                                          p.cluster_threads), counts.gene)
    def sat = SATURATION(optionsFor(cfg, 'saturation Saturation.py python pandas numpy scipy matplotlib'), counts.cells)
    def qc = RNA_QC(optionsFor(cfg, 'qc.py rna_qc_metrics rna_violin_plot.py generate_knee_plots.py python pandas numpy matplotlib seaborn',
                               Math.min(8, p.threads), [knee: cfg.knee]),
                    tables, counts.cells, alignment, full, tags, features.tx, lists, stats, glylog)
    REPORT(optionsFor(cfg, 'qc.py metrics_summary.py build_report.py report_template.html plotly-2.26.0.min.js python pandas numpy',
                      1, [table: cfg.table, species: cfg.species]),
           qc.metrics, qc.knees, tables, sat, clusters, stats)
}
