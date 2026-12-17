//! The Python ONT smoke test checks every input record against this same
//! synthetic fixture. Run the actual Rust counting stages even without ONT tools.

use std::ffi::OsStr;
use std::fs;
use std::path::Path;

use anyhow::Result;
use clap::Parser;
use flora::{
    stage_cell_umi_gene_table as table, stage_cluster_umis_allbam as cluster,
    stage_isoform_expression as isoform,
};
use rust_htslib::bam;
use tempfile::tempdir;

#[test]
fn count_ont_assignments() -> Result<()> {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/ont_counting");
    let temp = tempdir()?;
    let tagged = temp.path().join("tagged.bam");
    fs::copy(fixture.join("tagged.bam"), &tagged)?;
    bam::index::build(&tagged, None, bam::index::Type::Bai, 1)?;
    let corrected = temp.path().join("corrected.bam");
    let reads = temp.path().join("table.tsv");
    let genes = temp.path().join("gene_matrix.tsv");
    let transcripts = temp.path().join("tx_matrix.tsv");
    cluster::run(cluster::Cli::try_parse_from([
        OsStr::new("cluster_umis_allbam"),
        OsStr::new("--cell_gene_max_reads"),
        OsStr::new("0"),
        OsStr::new("--output"),
        corrected.as_os_str(),
        tagged.as_os_str(),
    ])?)?;
    table::run(table::Cli::try_parse_from([
        OsStr::new("cell_umi_gene_table"),
        OsStr::new("--output"),
        reads.as_os_str(),
        OsStr::new("--gene-expression-output"),
        genes.as_os_str(),
        corrected.as_os_str(),
    ])?)?;
    isoform::run(isoform::Cli::try_parse_from([
        OsStr::new("isoform_expression"),
        OsStr::new("--output"),
        transcripts.as_os_str(),
        corrected.as_os_str(),
        fixture.join("tx.tsv").as_os_str(),
    ])?)?;

    for output in [&reads, &genes, &transcripts] {
        let expected = fixture.join(output.file_name().unwrap());
        assert_eq!(fs::read_to_string(output)?, fs::read_to_string(expected)?);
    }
    Ok(())
}
