//! FASTA/FASTQ[.gz] streaming reader.

use anyhow::{bail, Result};
use flate2::read::MultiGzDecoder;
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

        if self.is_fastq {
            // Read multi-line sequence until the '+' line.
            let mut seq = Vec::new();
            loop {
                let n = self.inner.read_line(&mut self.line).ok()?;
                if n == 0 {
                    return None;
                }
                if self.line.starts_with('+') {
                    break;
                }
                seq.extend_from_slice(self.line.trim().as_bytes());
                self.line.clear();
            }
            self.line.clear();

            // Read multi-line quality until it matches the sequence length.
            let mut qual_len = 0;
            while qual_len < seq.len() {
                let n = self.inner.read_line(&mut self.line).ok()?;
                if n == 0 {
                    break;
                }
                qual_len += self.line.trim().len();
                self.line.clear();
            }

            // Header for the next record (if any).
            self.inner.read_line(&mut self.line).ok()?;
            seq.make_ascii_uppercase();
            Some((name, seq))
        } else {
            let mut seq = Vec::new();
            loop {
                let n = self.inner.read_line(&mut self.line).ok()?;
                if n == 0 {
                    self.line.clear();
                    break;
                }
                if self.line.starts_with('>') {
                    break;
                }
                seq.extend_from_slice(self.line.trim().as_bytes());
                self.line.clear();
            }
            seq.make_ascii_uppercase();
            Some((name, seq))
        }
    }
}

pub fn open_fastx(path: &str) -> Result<FastxReader<Box<dyn Read>>> {
    let file = File::open(path)?;
    let reader: Box<dyn Read> = if path.ends_with(".gz") {
        Box::new(MultiGzDecoder::new(file))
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
        assert_eq!(recs[1].1, b"TGCA");
    }

    #[test]
    fn test_fastq_multiline() {
        let data = b"@r1\nACG\nT\n+\nII\nII\n@r2\nTG\nCA\n+\nII\nII\n";
        let reader = FastxReader::new(&data[..]).unwrap();
        let recs: Vec<_> = reader.collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].1, b"ACGT");
        assert_eq!(recs[1].1, b"TGCA");
    }

    #[test]
    fn test_fasta() {
        let data = b">r1\nACGT\nACGT\n>r2\nTGCA\n";
        let reader = FastxReader::new(&data[..]).unwrap();
        let recs: Vec<_> = reader.collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].1, b"ACGTACGT");
    }

    #[test]
    fn test_multigzip() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;

        let mut member1 = GzEncoder::new(Vec::new(), Compression::default());
        member1.write_all(b"@r1\nACGT\n+\nIIII\n").unwrap();
        let mut buf = member1.finish().unwrap();

        let mut member2 = GzEncoder::new(Vec::new(), Compression::default());
        member2.write_all(b"@r2\nTGCA\n+\nIIII\n").unwrap();
        buf.extend(member2.finish().unwrap());

        let mut tmp = tempfile::NamedTempFile::new().unwrap();
        tmp.write_all(&buf).unwrap();
        let path = format!("{}.gz", tmp.path().to_str().unwrap());
        std::fs::rename(tmp.path(), &path).unwrap();

        let reader = open_fastx(&path).unwrap();
        let recs: Vec<_> = reader.collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].1, b"ACGT");
        assert_eq!(recs[1].1, b"TGCA");
    }
}
