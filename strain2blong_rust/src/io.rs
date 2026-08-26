//! FASTA/FASTQ[.gz] streaming reader.

use anyhow::{bail, Result};
use flate2::read::GzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

pub struct FastxReader<R: Read> {
    inner: BufReader<R>,
    is_fastq: bool,
    line: String,
}

impl<R: Read> FastxReader<R> {
    pub fn new(inner: R) -> Result<Self> {
        let mut reader = BufReader::new(inner);
        let mut first = String::new();
        if reader.read_line(&mut first)? == 0 {
            bail!("empty input file");
        }
        let is_fastq = first.starts_with('@');
        if !is_fastq && !first.starts_with('>') {
            bail!("unrecognized sequence format");
        }
        Ok(Self {
            inner: reader,
            is_fastq,
            line: first,
        })
    }
}

impl<R: Read> Iterator for FastxReader<R> {
    type Item = (String, Vec<u8>);

    fn next(&mut self) -> Option<Self::Item> {
        if self.line.is_empty() {
            return None;
        }
        let name = self.line[1..].split_whitespace().next()?.to_string();
        self.line.clear();
        let mut seq = Vec::new();
        if self.is_fastq {
            // sequence line
            if self.inner.read_line(&mut self.line).ok()? == 0 {
                return None;
            }
            seq.extend_from_slice(self.line.trim().as_bytes());
            self.line.clear();
            // plus line
            self.inner.read_line(&mut self.line).ok()?;
            self.line.clear();
            // quality line
            self.inner.read_line(&mut self.line).ok()?;
            self.line.clear();
            // header for next record
            self.inner.read_line(&mut self.line).ok()?;
        } else {
            loop {
                if self.inner.read_line(&mut self.line).ok()? == 0 {
                    self.line.clear();
                    break;
                }
                if self.line.starts_with('>') {
                    break;
                }
                seq.extend_from_slice(self.line.trim().as_bytes());
                self.line.clear();
            }
        }
        // Uppercase ACGT only; other chars stay (will be checked later if needed).
        seq.make_ascii_uppercase();
        Some((name, seq))
    }
}

pub fn open_fastx(path: &str) -> Result<FastxReader<Box<dyn Read>>> {
    let file = File::open(path)?;
    let reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(GzDecoder::new(file))
    } else {
        Box::new(file)
    };
    FastxReader::new(reader)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fastq() {
        let data = b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n";
        let reader = FastxReader::new(&data[..]).unwrap();
        let recs: Vec<_> = reader.collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].0, "r1");
        assert_eq!(recs[0].1, b"ACGT");
    }

    #[test]
    fn test_fasta() {
        let data = b">r1\nACGT\nACGT\n>r2\nTGCA\n";
        let reader = FastxReader::new(&data[..]).unwrap();
        let recs: Vec<_> = reader.collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].1, b"ACGTACGT");
    }
}
