use std::io::Write;
use std::path::{Path, PathBuf};

use anyhow::Result;
use clap::Parser;
use flora::annotation::{
    assign_transcript, for_each_split_bed_block, load_exon_gtf, write_annotation_output,
    write_transcript_assignment, BedRecord, ExonIndex,
};

#[derive(Debug, Parser)]
#[command(
    version,
    about = "Assign reads in BAM to transcripts using split BED blocks and GTF exons"
)]
struct Cli {
    bam: PathBuf,
    gtf: PathBuf,

    #[arg(long = "output", default_value = "read_transcript_assigns.tsv")]
    output: PathBuf,

    #[arg(short = 'q', long = "mapq", default_value_t = 30)]
    mapq: i32,

    #[arg(short = 'c', long = "chunk_size", default_value_t = 200_000)]
    _chunk_size: usize,

    #[arg(long = "verbosity", default_value_t = 2)]
    _verbosity: u8,
}

pub fn main() -> Result<()> {
    let cli = Cli::parse();
    run_cli(cli)
}

fn run_cli(cli: Cli) -> Result<()> {
    let exons = load_exon_gtf(&cli.gtf)?;
    write_annotation_output(&cli.output, &[&cli.bam, &cli.gtf], |writer| {
        if !exons.is_empty() {
            run(&cli.bam, writer, &exons, cli.mapq)?;
        }
        Ok(())
    })
}

fn run(path: &Path, writer: &mut impl Write, exons: &ExonIndex, mapq: i32) -> Result<()> {
    let mut blocks = Vec::<BedRecord>::new();
    for_each_split_bed_block(path, |block| {
        if blocks.first().is_some_and(|first| first.name != block.name) {
            let row = assign_transcript(&blocks, exons, mapq);
            write_transcript_assignment(&mut *writer, &row)?;
            blocks.clear();
        }
        blocks.push(block);
        Ok(())
    })?;
    if !blocks.is_empty() {
        let row = assign_transcript(&blocks, exons, mapq);
        write_transcript_assignment(writer, &row)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::record::{Cigar, CigarString};
    use std::fs;
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;
    use tempfile::tempdir;

    #[test]
    fn default_mapq_is_30() {
        let cli = Cli::try_parse_from(["assign_transcripts", "reads.bam", "genes.gtf"]).unwrap();
        assert_eq!(cli.mapq, 30);
    }

    fn fixture(root: &Path) -> Cli {
        let gtf = root.join("tx.gtf");
        fs::write(
            &gtf,
            concat!(
                "chr1\tx\texon\t1\t5\t.\t+\t.\tgene_name \"A\"; transcript_id \"tx1\";\n",
                "chr1\tx\texon\t101\t110\t.\t+\t.\tgene_name \"B\"; transcript_id \"tx2\";\n",
            ),
        )
        .unwrap();
        Cli {
            bam: root.join("reads with spaces.bam"),
            gtf,
            output: root.join("out.tsv"),
            mapq: 30,
            _chunk_size: 1,
            _verbosity: 2,
        }
    }

    fn write_bam(path: &Path, rows: &[(&str, i64, u16, u8)]) {
        let mut header = bam::Header::new();
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for &(name, pos, flags, mapq) in rows {
            let mut record = bam::Record::new();
            let cigar = CigarString(vec![Cigar::Match(10)]);
            record.set(name.as_bytes(), Some(&cigar), &[b'A'; 10], &[30; 10]);
            record.set_tid(0);
            record.set_pos(pos);
            record.set_mapq(mapq);
            record.set_flags(flags);
            writer.write(&record).unwrap();
        }
    }

    #[test]
    fn empty_exon_gtf_matches_python_empty_output_behavior() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        fs::write(&cli.gtf, "").unwrap();
        run_cli(cli).unwrap();
        assert_eq!(fs::read(dir.path().join("out.tsv")).unwrap(), b"");
    }

    #[test]
    fn groups_consecutive_mapped_blocks_and_flushes_last_read() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        write_bam(
            &cli.bam,
            &[
                ("r1", 0, 0, 60),
                ("skip", 0, 4, 0),
                ("r1", 100, 256, 20),
                ("r2", 100, 16, 60),
                ("r1", 0, 2048, 17),
                ("r3", 0, 65, 60),
                ("r3", 100, 129, 60),
            ],
        );
        run_cli(cli).unwrap();
        assert_eq!(
            fs::read_to_string(dir.path().join("out.tsv")).unwrap(),
            concat!(
                "r1\tAssigned\t60\tB\ttx2\n",
                "r2\tUnassigned_no_features\t60\tNA\tNA\n",
                "r1\tUnassigned_mapq\t17\tNA\tNA\n",
                "r3/1\tAssigned\t60\tA\ttx1\n",
                "r3/2\tAssigned\t60\tB\ttx2\n",
            )
        );
    }

    #[test]
    fn explicit_bed_export_uses_the_same_split_reader() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        write_bam(
            &cli.bam,
            &[("r1", 10, 0, 31), ("skip", 3, 4, 0), ("r2", 42, 144, 60)],
        );
        flora::annotation::bedtools_bamtobed_split(&cli.bam, &cli.output).unwrap();
        assert_eq!(
            fs::read_to_string(cli.output).unwrap(),
            "chr1\t10\t20\tr1\t31\t+\nchr1\t42\t52\tr2/2\t60\t-\n"
        );
    }

    #[test]
    fn invalid_position_after_valid_reads_keeps_previous_output() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        write_bam(
            &cli.bam,
            &[("r1", 0, 0, 60), ("r2", 5, 0, 60), ("invalid", -1, 0, 60)],
        );
        fs::write(&cli.output, "previous\n").unwrap();
        assert!(run_cli(cli).is_err());
        assert_eq!(
            fs::read_to_string(dir.path().join("out.tsv")).unwrap(),
            "previous\n"
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 3);
    }

    #[test]
    fn invalid_bam_keeps_existing_output_and_no_temporary_files() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        fs::write(&cli.bam, "invalid data\n").unwrap();
        fs::write(&cli.output, "previous\n").unwrap();
        assert!(run_cli(cli).is_err());
        assert_eq!(
            fs::read_to_string(dir.path().join("out.tsv")).unwrap(),
            "previous\n"
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 3);
    }

    #[cfg(unix)]
    #[test]
    fn empty_bam_replaces_output_preserving_permissions() {
        let dir = tempdir().unwrap();
        let cli = fixture(dir.path());
        write_bam(&cli.bam, &[]);
        let output = cli.output.clone();
        fs::write(&output, "previous\n").unwrap();
        fs::set_permissions(&output, fs::Permissions::from_mode(0o640)).unwrap();
        run_cli(cli).unwrap();
        assert_eq!(
            fs::metadata(&output).unwrap().permissions().mode() & 0o777,
            0o640
        );
        assert_eq!(fs::read(&output).unwrap(), b"");
    }

    #[cfg(unix)]
    #[test]
    fn refuses_overwriting_input_files_or_links() {
        let dir = tempdir().unwrap();
        for input in ["reads with spaces.bam", "tx.gtf", "link"] {
            let mut cli = fixture(dir.path());
            write_bam(&cli.bam, &[]);
            if input == "link" {
                std::os::unix::fs::symlink(&cli.gtf, dir.path().join("link")).unwrap();
            }
            cli.output = dir.path().join(input);
            let before = fs::read(&cli.output).unwrap();
            assert!(run_cli(cli).is_err());
            assert_eq!(fs::read(dir.path().join(input)).unwrap(), before);
        }
    }
}
