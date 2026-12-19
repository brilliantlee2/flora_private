use anyhow::{self, Context, Result};
use fxread::{self, FastxRead, Record};
use std::fs::File;
use std::io::BufReader;

// 读取输入的fastq文件
pub fn read_fq_file(fq_file_path: &str) -> Result<Box<dyn FastxRead<Item = Record>>> {
    // Directory discovery accepts mixed-case FASTQ suffixes. fxread's extension
    // dispatch is case-sensitive, so use the same reader on the original path.
    let lower = fq_file_path.to_ascii_lowercase();
    if !fq_file_path.ends_with(".fastq.gz")
        && !fq_file_path.ends_with(".fq.gz")
        && (lower.ends_with(".fastq.gz") || lower.ends_with(".fq.gz"))
    {
        let file = File::open(fq_file_path)
            .with_context(|| format!("Failed to open the input fastq file {}", fq_file_path))?;
        let input = BufReader::with_capacity(256 * 1024, flate2::read::MultiGzDecoder::new(file));
        return Ok(Box::new(fxread::FastqReader::new(input)));
    }
    let fq_reader = fxread::initialize_reader(fq_file_path)
        .with_context(|| format!("Failed to open the input fastq file {}", fq_file_path))?;
    anyhow::Ok(fq_reader)
}
