//! TagIndex: binary loader, seed index, and S3 matching.

use crate::matching::edit_distance_banded;
use anyhow::{bail, Result};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Write};

pub struct TagIndex {
    pub seed_len: usize,
    pub genome_names: Vec<String>,
    pub tags: Vec<Vec<u8>>,
    pub owners: Vec<Vec<u32>>,
    pub genome_tag_ids: Vec<Vec<u32>>,
    pub seed_index: HashMap<[u8; 12], Vec<u32>>,
}

impl TagIndex {
    pub fn load(path: &str, seed_len: usize) -> Result<Self> {
        let mut f = File::open(path)?;
        let mut buf = Vec::new();
        f.read_to_end(&mut buf)?;
        let mut p = 0usize;

        // Header: magic 8, seed_len u32, n_genomes u32, n_tags u32
        if buf.len() < 8 + 12 {
            bail!("index file too small");
        }
        if &buf[p..p + 8] != b"S2BRIDX1" {
            bail!("bad index magic");
        }
        p += 8;
        let file_seed_len = read_u32(&buf, &mut p)? as usize;
        if file_seed_len != seed_len {
            bail!(
                "index seed_len {} != requested {}",
                file_seed_len,
                seed_len
            );
        }
        let n_genomes = read_u32(&buf, &mut p)? as usize;
        let n_tags = read_u32(&buf, &mut p)? as usize;

        let mut genome_names = Vec::with_capacity(n_genomes);
        for _ in 0..n_genomes {
            let len = read_u32(&buf, &mut p)? as usize;
            ensure_bytes(&buf, p, len)?;
            genome_names.push(String::from_utf8(buf[p..p + len].to_vec())?);
            p += len;
        }

        let mut tags = Vec::with_capacity(n_tags);
        for _ in 0..n_tags {
            let len = buf[p] as usize;
            p += 1;
            ensure_bytes(&buf, p, len)?;
            tags.push(buf[p..p + len].to_vec());
            p += len;
        }

        let mut owners = Vec::with_capacity(n_tags);
        for _ in 0..n_tags {
            let len = read_u32(&buf, &mut p)? as usize;
            ensure_bytes(&buf, p, len * 4)?;
            let mut v = Vec::with_capacity(len);
            for _ in 0..len {
                v.push(read_u32(&buf, &mut p)?);
            }
            owners.push(v);
        }

        let mut genome_tag_ids = Vec::with_capacity(n_genomes);
        for _ in 0..n_genomes {
            let len = read_u32(&buf, &mut p)? as usize;
            ensure_bytes(&buf, p, len * 4)?;
            let mut v = Vec::with_capacity(len);
            for _ in 0..len {
                v.push(read_u32(&buf, &mut p)?);
            }
            genome_tag_ids.push(v);
        }

        // Build seed index.
        let mut seed_index: HashMap<[u8; 12], Vec<u32>> = HashMap::new();
        for (tid, tag) in tags.iter().enumerate() {
            if tag.len() < seed_len {
                continue;
            }
            let tid = tid as u32;
            for seed in [&tag[..seed_len], &tag[tag.len() - seed_len..]] {
                let mut key = [0u8; 12];
                key.copy_from_slice(seed);
                seed_index.entry(key).or_default().push(tid);
            }
        }

        Ok(Self {
            seed_len,
            genome_names,
            tags,
            owners,
            genome_tag_ids,
            seed_index,
        })
    }

    /// S3 match: seed recall candidates + banded edit distance verification.
    /// Returns (best_tag_ids, best_edit_distance). Empty ids if no hit.
    pub fn match_edit(&self, tag: &[u8], max_edit: usize, max_candidates: usize) -> (Vec<u32>, Option<usize>) {
        let cands = self.match_anchors(tag);
        if cands.is_empty() {
            return (Vec::new(), None);
        }
        if cands.len() > max_candidates {
            return (Vec::new(), None);
        }
        let mut best: Option<usize> = None;
        let mut best_ids: Vec<u32> = Vec::new();
        for &tid in &cands {
            let d = edit_distance_banded(tag, &self.tags[tid as usize], max_edit);
            if d > max_edit {
                continue;
            }
            match best {
                None => {
                    best = Some(d);
                    best_ids = vec![tid];
                }
                Some(b) if d < b => {
                    best = Some(d);
                    best_ids = vec![tid];
                }
                Some(b) if d == b => {
                    best_ids.push(tid);
                }
                _ => {}
            }
        }
        (best_ids, best)
    }

    /// S2 single-anchor recall: union of prefix/suffix seed hits.
    pub fn match_anchors(&self, tag: &[u8]) -> Vec<u32> {
        if tag.len() < self.seed_len {
            return Vec::new();
        }
        let mut s1 = [0u8; 12];
        let mut s2 = [0u8; 12];
        s1.copy_from_slice(&tag[..self.seed_len]);
        s2.copy_from_slice(&tag[tag.len() - self.seed_len..]);
        let mut out: Vec<u32> = Vec::new();
        if let Some(c1) = self.seed_index.get(&s1) {
            out.extend(c1);
        }
        if let Some(c2) = self.seed_index.get(&s2) {
            out.extend(c2);
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

fn ensure_bytes(buf: &[u8], p: usize, n: usize) -> Result<()> {
    if p + n > buf.len() {
        bail!("unexpected EOF in index file");
    }
    Ok(())
}

fn read_u32(buf: &[u8], p: &mut usize) -> Result<u32> {
    ensure_bytes(buf, *p, 4)?;
    let v = u32::from_le_bytes([
        buf[*p],
        buf[*p + 1],
        buf[*p + 2],
        buf[*p + 3],
    ]);
    *p += 4;
    Ok(v)
}

/// Export helper used by tests (and conceptually by Python). Not used at runtime.
#[allow(dead_code)]
pub fn write_index(path: &str, index: &TagIndex) -> Result<()> {
    let mut f = File::create(path)?;
    f.write_all(b"S2BRIDX1")?;
    write_u32(&mut f, index.seed_len as u32)?;
    write_u32(&mut f, index.genome_names.len() as u32)?;
    write_u32(&mut f, index.tags.len() as u32)?;
    for name in &index.genome_names {
        let bytes = name.as_bytes();
        write_u32(&mut f, bytes.len() as u32)?;
        f.write_all(bytes)?;
    }
    for tag in &index.tags {
        f.write_all(&[tag.len() as u8])?;
        f.write_all(tag)?;
    }
    for owners in &index.owners {
        write_u32(&mut f, owners.len() as u32)?;
        for &o in owners {
            write_u32(&mut f, o)?;
        }
    }
    for ids in &index.genome_tag_ids {
        write_u32(&mut f, ids.len() as u32)?;
        for &id in ids {
            write_u32(&mut f, id)?;
        }
    }
    Ok(())
}

fn write_u32(f: &mut File, v: u32) -> Result<()> {
    f.write_all(&v.to_le_bytes())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tiny_index() -> TagIndex {
        TagIndex {
            seed_len: 12,
            genome_names: vec!["g1".to_string(), "g2".to_string()],
            tags: vec![vec![b'A'; 32], vec![b'C'; 32], vec![b'G'; 32]],
            owners: vec![vec![0, 1], vec![0], vec![1]],
            genome_tag_ids: vec![vec![0, 1], vec![0, 2]],
            seed_index: {
                let mut m = HashMap::new();
                let key_a = [b'A'; 12];
                let key_c = [b'C'; 12];
                let key_g = [b'G'; 12];
                m.insert(key_a, vec![0]);
                m.insert(key_c, vec![1]);
                m.insert(key_g, vec![2]);
                m
            },
        }
    }

    #[test]
    fn test_match_edit_substitution() {
        let idx = tiny_index();
        let probe: Vec<u8> = {
            let mut v = vec![b'A'; 32];
            v[16] = b'C';
            v
        };
        let (ids, d) = idx.match_edit(&probe, 6, 256);
        assert_eq!(d, Some(1));
        assert_eq!(ids, vec![0]);
    }

    #[test]
    fn test_match_edit_indel() {
        let idx = tiny_index();
        let probe = vec![b'A'; 31];
        let (ids, d) = idx.match_edit(&probe, 6, 256);
        assert_eq!(d, Some(1));
        assert_eq!(ids, vec![0]);
    }

    #[test]
    fn test_match_edit_beyond_threshold() {
        let idx = tiny_index();
        let probe = {
            let mut v = vec![b'A'; 16];
            v.extend(vec![b'T'; 16]);
            v
        };
        let (ids, d) = idx.match_edit(&probe, 6, 256);
        assert!(ids.is_empty());
        assert!(d.is_none());
    }

    #[test]
    fn test_roundtrip_binary_format() {
        let idx = tiny_index();
        let tmp = tempfile::NamedTempFile::new().unwrap();
        write_index(tmp.path().to_str().unwrap(), &idx).unwrap();
        let loaded = TagIndex::load(tmp.path().to_str().unwrap(), 12).unwrap();
        assert_eq!(loaded.tags, idx.tags);
        assert_eq!(loaded.owners, idx.owners);
        assert_eq!(loaded.genome_names, idx.genome_names);
        assert_eq!(loaded.genome_tag_ids, idx.genome_tag_ids);
    }
}
