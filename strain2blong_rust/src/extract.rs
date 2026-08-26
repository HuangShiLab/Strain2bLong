//! Read tag extraction and canonicalization.

use crate::patterns::{PatternSpec, TolerantSiteFinder};

const COMP: [u8; 256] = {
    let mut table = [0u8; 256];
    table[b'A' as usize] = b'T';
    table[b'C' as usize] = b'G';
    table[b'G' as usize] = b'C';
    table[b'T' as usize] = b'A';
    table
};

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| COMP[b as usize]).collect()
}

/// Canonicalize a tag: lexicographic min of forward and reverse-complement.
pub fn canonical(tag: &[u8]) -> Vec<u8> {
    let rc = revcomp(tag);
    if tag <= rc.as_slice() {
        tag.to_vec()
    } else {
        rc
    }
}

/// Extract all read tags using the tolerant site finder.
pub fn extract_read_tags(seq: &[u8], finder: &TolerantSiteFinder) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    for (start, pi) in finder.find_tags(seq) {
        let tag_len = finder.patterns()[pi].tag_len;
        let tag = &seq[start..start + tag_len];
        out.push(canonical(tag));
    }
    out
}

/// Reference-side exact extraction (for tiny test fixtures).
pub fn extract_tags_exact(seq: &[u8], patterns: &[PatternSpec]) -> Vec<Vec<u8>> {
    let mut out = std::collections::HashSet::new();
    let seq_str = std::str::from_utf8(seq).unwrap_or("");
    for spec in patterns {
        for m in spec.regex.find_iter(seq_str) {
            let tag = m.as_str().as_bytes();
            out.insert(canonical(tag));
        }
    }
    out.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::patterns::build_patterns;

    #[test]
    fn test_canonical() {
        assert_eq!(canonical(b"AAAA"), b"AAAA".to_vec());
        assert_eq!(canonical(b"TTTT"), b"AAAA".to_vec());
        let tag = b"ACGTACGT";
        let rc = revcomp(tag);
        assert_eq!(canonical(tag), std::cmp::min(tag.to_vec(), rc));
    }

    #[test]
    fn test_revcomp() {
        assert_eq!(revcomp(b"ACGT"), b"ACGT".to_vec());
        assert_eq!(revcomp(b"AAAC"), b"GTTT".to_vec());
    }

    #[test]
    fn test_extract_read_tags_canonical() {
        let patterns = build_patterns("BcgI").unwrap();
        let finder = TolerantSiteFinder::new(patterns.clone(), 2).unwrap();
        let body = ("A".repeat(10) + "CGA" + "CCCCCC" + "TGC" + &"G".repeat(10)).into_bytes();
        let mut seq = Vec::new();
        seq.extend_from_slice(b"NNNNN");
        seq.extend_from_slice(&body);
        seq.extend_from_slice(b"NNNNN");
        let tags = extract_read_tags(&seq, &finder);
        assert_eq!(tags, vec![canonical(&body)]);
    }
}
