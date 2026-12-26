//! Run the real barcode pipeline on one core pair and its weaker reverse direction.
use std::{fs, path::Path, process::Command};

const X5: &str = "TAACAGCCAACCTTCCCTAAGAGTCC";
const X3: &str = "GGACTCTTAGGCTACCTTGGCTGTTA";
const Y5: &str = "CGCTGAATTCCCTTCCTGTGTGTAAC";
const Y3: &str = "GTTACACACAGCTACCGAATTCAGCG";

fn fixture(dir: &Path, weak: usize, diversity: usize) {
    fs::write(dir.join("3.txt"), format!("{X3}\n{Y3}\n")).unwrap();
    fs::write(dir.join("5.txt"), format!("{X5}\n{Y5}\n")).unwrap();
    let mut fq = String::new();
    for i in 0..1000 + weak {
        // Interleave the directions across batch boundaries.
        let (bc5, bc3, id) = if i % 2 == 0 && i / 2 < weak {
            (Y5, X3, (i / 2) % diversity)
        } else {
            (X5, Y3, i)
        };
        let suffix: String = (0..10)
            .map(|bit| if id >> bit & 1 == 0 { 'C' } else { 'T' })
            .collect();
        let seq = format!("{bc5}TGCTG{suffix}{}CTGCTGCTGCAGATC{bc3}", "CTG".repeat(30));
        fq.push_str(&format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
    }
    fs::write(dir.join("input.fq"), fq).unwrap();
}

fn run(dir: &Path, mode: &str, expected: usize) -> String {
    let out = dir.join(mode);
    fs::create_dir(&out).unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_flora"));
    cmd.current_dir(dir).args([
        "analyze",
        "input.fq",
        "--no-revcomp-whitelist",
        "--full-bc-whitelist-3p",
        "3.txt",
        "--full-bc-whitelist-5p",
        "5.txt",
        "--exp_cells",
        "1",
        "--threads",
        "2",
        "--batch_size",
        "113",
        "--assign_batchsize",
        "13",
        "--out_dir",
        mode,
    ]);
    if mode == "core" {
        cmd.args(["--barcode-whitelist-mode", "core"]);
    }
    let result = cmd.output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let tsv = fs::read_to_string(out.join("barcode_validity_summary.tsv")).unwrap();
    assert_eq!(
        tsv.lines().nth(1).unwrap().split('\t').nth(1).unwrap(),
        expected.to_string()
    );
    let reads = fs::read_to_string(out.join("read_assigned_cell.csv")).unwrap();
    assert_eq!(reads.lines().skip(1).count(), expected);
    assert!(reads
        .lines()
        .skip(1)
        .all(|line| line.ends_with(",cell_000001")));
    reads
}

#[test]
fn supplement_preserves_core_and_input_order() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fixture(dir, 20, 10);
    let core = run(dir, "core", 1000);
    let paired = run(dir, "paired", 1020);
    for name in [
        "barcode_to_cell.csv",
        "pair_counts_kept.csv",
        "whitelist_3p.csv",
        "whitelist_5p.csv",
    ] {
        assert_eq!(
            fs::read(dir.join("core").join(name)).unwrap(),
            fs::read(dir.join("paired").join(name)).unwrap()
        );
    }
    let mut before = core.lines().skip(1);
    for (i, line) in paired.lines().skip(1).enumerate() {
        assert!(line.starts_with(&format!("r{i},")));
        if i % 2 == 1 || i >= 40 {
            assert_eq!(before.next(), Some(line));
        }
    }
    assert!(before.next().is_none());
}

#[test]
fn both_support_thresholds_are_required() {
    for (weak, diversity) in [(19, 19), (20, 9)] {
        let tmp = tempfile::tempdir().unwrap();
        fixture(tmp.path(), weak, diversity);
        run(tmp.path(), "paired", 1000);
        let pairs = fs::read_to_string(tmp.path().join("paired/whitelist_pairs.tsv")).unwrap();
        assert_eq!(pairs.lines().count(), 1);
    }
}
