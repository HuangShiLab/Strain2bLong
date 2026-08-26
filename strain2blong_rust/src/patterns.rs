//! Enzyme pattern parsing and tolerant site finding.
//!
//! Mirrors `strain2blong/tolerant.py`:
//! - 16 Type-IIB enzyme definitions,
//! - regex tokenization into per-position constraints,
//! - anchor pre-filter + core mismatch verification.

use anyhow::{bail, Result};
use regex::Regex;
use std::collections::HashSet;

const BASES: &[u8; 4] = b"ACGT";

#[derive(Debug, Clone)]
pub struct PatternSpec {
    pub enzyme: String,
    pub pattern: String,
    pub tag_len: usize,
    pub reverse: bool,
    /// Per-position constraint: None = gap (any base), Some(set) = allowed bases.
    pub constraints: Vec<Option<HashSet<u8>>>,
    pub core_start: usize,
    pub core_end: usize,
    /// Left/right anchor(s) within the core. Each is (offset_within_window, anchor_seq).
    pub anchors: Vec<(usize, Vec<u8>)>,
    /// Compiled regex of the full pattern for reference-side exact extraction.
    pub regex: Regex,
}

impl PatternSpec {
    pub fn new(enzyme: &str, pattern: &str, tag_len: usize, reverse: bool) -> Result<Self> {
        let tokens = tokenize(pattern)?;
        let mut constraints: Vec<Option<HashSet<u8>>> = Vec::new();
        for (bases, count) in tokens {
            let is_gap = bases.len() == 4 && BASES.iter().all(|b| bases.contains(b));
            let c = if is_gap { None } else { Some(bases) };
            constraints.resize(constraints.len() + count, c);
        }
        if constraints.len() != tag_len {
            bail!(
                "{}: parsed length {} != tag_len {}",
                enzyme,
                constraints.len(),
                tag_len
            );
        }
        let constrained_idx: Vec<usize> = constraints
            .iter()
            .enumerate()
            .filter_map(|(i, c)| if c.is_some() { Some(i) } else { None })
            .collect();
        let core_start = *constrained_idx.first().unwrap();
        let core_end = *constrained_idx.last().unwrap() + 1;
        let anchors = build_anchors(&constraints, core_start, core_end);
        let regex = Regex::new(pattern)?;
        Ok(Self {
            enzyme: enzyme.to_string(),
            pattern: pattern.to_string(),
            tag_len,
            reverse,
            constraints,
            core_start,
            core_end,
            anchors,
            regex,
        })
    }

    /// Count mismatches in the core constraint positions.
    pub fn core_mismatches(&self, window: &[u8]) -> usize {
        let mut mm = 0;
        for i in self.core_start..self.core_end {
            if let Some(ref allowed) = self.constraints[i] {
                if !allowed.contains(&window[i]) {
                    mm += 1;
                }
            }
        }
        mm
    }
}

fn tokenize(pattern: &str) -> Result<Vec<(HashSet<u8>, usize)>> {
    let re = Regex::new(r"\[([ACGT]+)\](?:\{(\d+)\})?|([ACGT]+)")?;
    let mut out = Vec::new();
    for caps in re.captures_iter(pattern) {
        if let Some(lit) = caps.get(3) {
            for b in lit.as_str().bytes() {
                let mut set = HashSet::new();
                set.insert(b);
                out.push((set, 1));
            }
        } else {
            let bases = caps.get(1).unwrap().as_str();
            let count: usize = caps
                .get(2)
                .map(|x| x.as_str().parse())
                .unwrap_or(Ok(1))?;
            let set: HashSet<u8> = bases.bytes().collect();
            out.push((set, count));
        }
    }
    Ok(out)
}

fn build_anchors(
    constraints: &[Option<HashSet<u8>>],
    core_start: usize,
    core_end: usize,
) -> Vec<(usize, Vec<u8>)> {
    let core_cons = &constraints[core_start..core_end];
    // Find runs of consecutive constrained positions.
    let mut runs: Vec<(usize, Vec<Vec<u8>>)> = Vec::new();
    let mut i = 0;
    while i < core_cons.len() {
        if core_cons[i].is_none() {
            i += 1;
            continue;
        }
        let run_start = i;
        let mut variants: Vec<Vec<u8>> = vec![vec![]];
        while i < core_cons.len() && core_cons[i].is_some() {
            let allowed = core_cons[i].as_ref().unwrap();
            let mut next: Vec<Vec<u8>> = Vec::new();
            for v in &variants {
                for b in BASES {
                    if allowed.contains(b) {
                        let mut nv = v.clone();
                        nv.push(*b);
                        next.push(nv);
                    }
                }
            }
            // Cap variants to keep combinatorics sane (same cap as Python: 8).
            variants = next.into_iter().take(8).collect();
            i += 1;
        }
        runs.push((run_start, variants));
    }

    let mut anchors: Vec<(usize, Vec<u8>)> = Vec::new();
    if !runs.is_empty() {
        let first = &runs[0];
        let last = runs.last().unwrap();
        for (run_start, variants) in [first, last] {
            // Python: longest variant (all same length) then [:8]. Deterministically pick first.
            let mut anchor = variants[0].clone();
            if anchor.len() > 8 {
                anchor.truncate(8);
            }
            if anchor.len() >= 2 {
                let dup = anchors.iter().any(|(_, a)| a == &anchor);
                if !dup {
                    anchors.push((core_start + *run_start, anchor));
                }
            }
        }
    }
    anchors
}

#[derive(Debug, Clone)]
pub struct TolerantSiteFinder {
    patterns: Vec<PatternSpec>,
    max_core_mm: usize,
    /// anchor string -> list of (pattern_idx, window_start_offset)
    anchor_map: std::collections::HashMap<Vec<u8>, Vec<(usize, usize)>>,
    /// Regex alternation of all anchors, long first.
    anchor_re: Regex,
}

impl TolerantSiteFinder {
    pub fn new(patterns: Vec<PatternSpec>, max_core_mm: usize) -> Result<Self> {
        let mut anchor_map: std::collections::HashMap<Vec<u8>, Vec<(usize, usize)>> =
            std::collections::HashMap::new();
        for (pi, spec) in patterns.iter().enumerate() {
            for (win_off, anchor) in &spec.anchors {
                // build_anchors already returns absolute window offset.
                anchor_map
                    .entry(anchor.clone())
                    .or_default()
                    .push((pi, *win_off));
            }
        }
        // Build alternation regex, long anchors first to prefer them.
        let mut anchors: Vec<Vec<u8>> = anchor_map.keys().cloned().collect();
        anchors.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
        let pattern_str = anchors
            .iter()
            .map(|a| regex::escape(std::str::from_utf8(a).unwrap()))
            .collect::<Vec<_>>()
            .join("|");
        let anchor_re = Regex::new(&pattern_str)?;
        Ok(Self {
            patterns,
            max_core_mm,
            anchor_map,
            anchor_re,
        })
    }

    pub fn patterns(&self) -> &[PatternSpec] {
        &self.patterns
    }

    /// Find all tag sites in a read sequence. Returns (start, pattern_idx).
    pub fn find_tags(&self, seq: &[u8]) -> Vec<(usize, usize)> {
        let n = seq.len();
        let mut out = Vec::new();
        let mut seen: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
        for m in self.anchor_re.find_iter(std::str::from_utf8(seq).unwrap_or("")) {
            let anchor = m.as_str().as_bytes();
            for (pi, win_off) in self.anchor_map.get(anchor).unwrap_or(&Vec::new()) {
                let start = m.start().saturating_sub(*win_off);
                if start + self.patterns[*pi].tag_len > n {
                    continue;
                }
                let key = (start, *pi);
                if seen.contains(&key) {
                    continue;
                }
                seen.insert(key);
                let window = &seq[start..start + self.patterns[*pi].tag_len];
                if self.patterns[*pi].core_mismatches(window) <= self.max_core_mm {
                    out.push((start, *pi));
                }
            }
        }
        out
    }
}

/// Enzyme definitions: (name, [patterns], tag_len).
/// Matches `tolerant.ENZYME_PATTERNS`.
pub const ENZYME_DEFINITIONS: &[(&str, &[&str], usize)] = &[
    ("CspCI", &[r"[ACGT]{11}CAA[ACGT]{5}GTGG[ACGT]{10}", r"[ACGT]{10}CCAC[ACGT]{5}TTG[ACGT]{11}"], 33),
    ("AloI", &[r"[ACGT]{7}GAAC[ACGT]{6}TCC[ACGT]{7}", r"[ACGT]{7}GGA[ACGT]{6}GTTC[ACGT]{7}"], 27),
    ("BsaXI", &[r"[ACGT]{9}AC[ACGT]{5}CTCC[ACGT]{7}", r"[ACGT]{7}GGAG[ACGT]{5}GT[ACGT]{9}"], 27),
    ("BaeI", &[r"[ACGT]{10}AC[ACGT]{4}GTA[CT]C[ACGT]{7}", r"[ACGT]{7}G[AG]TAC[ACGT]{4}GT[ACGT]{10}"], 28),
    ("BcgI", &[r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", r"[ACGT]{10}GCA[ACGT]{6}TCG[ACGT]{10}"], 32),
    ("CjeI", &[r"[ACGT]{8}CCA[ACGT]{6}GT[ACGT]{9}", r"[ACGT]{9}AC[ACGT]{6}TGG[ACGT]{8}"], 28),
    ("PpiI", &[r"[ACGT]{7}GAAC[ACGT]{5}CTC[ACGT]{8}", r"[ACGT]{8}GAG[ACGT]{5}GTTC[ACGT]{7}"], 27),
    ("PsrI", &[r"[ACGT]{7}GAAC[ACGT]{6}TAC[ACGT]{7}", r"[ACGT]{7}GTA[ACGT]{6}GTTC[ACGT]{7}"], 27),
    ("BplI", &[r"[ACGT]{8}GAG[ACGT]{5}CTC[ACGT]{8}"], 27),
    ("FalI", &[r"[ACGT]{8}AAG[ACGT]{5}CTT[ACGT]{8}"], 27),
    ("Bsp24I", &[r"[ACGT]{8}GAC[ACGT]{6}TGG[ACGT]{7}", r"[ACGT]{7}CCA[ACGT]{6}GTC[ACGT]{8}"], 27),
    ("HaeIV", &[r"[ACGT]{7}GA[CT][ACGT]{5}[AG]TC[ACGT]{9}", r"[ACGT]{9}GA[CT][ACGT]{5}[AG]TC[ACGT]{7}"], 27),
    ("CjePI", &[r"[ACGT]{7}CCA[ACGT]{7}TC[ACGT]{8}", r"[ACGT]{8}GA[ACGT]{7}TGG[ACGT]{7}"], 27),
    ("Hin4I", &[r"[ACGT]{8}GA[CT][ACGT]{5}[GAC]TC[ACGT]{8}", r"[ACGT]{8}GA[CTG][ACGT]{5}[AG]TC[ACGT]{8}"], 27),
    ("AlfI", &[r"[ACGT]{10}GCA[ACGT]{6}TGC[ACGT]{10}"], 32),
    ("BslFI", &[r"[ACGT]{6}GGGAC[ACGT]{14}", r"[ACGT]{14}GTCCC[ACGT]{6}"], 25),
];

/// Build PatternSpec list from enzyme list ("all" or comma-separated names).
pub fn build_patterns(enzymes: &str) -> Result<Vec<PatternSpec>> {
    let names: Vec<&str> = if enzymes == "all" {
        ENZYME_DEFINITIONS.iter().map(|(n, _, _)| *n).collect()
    } else {
        enzymes.split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect()
    };
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for name in names {
        if seen.contains(name) {
            continue;
        }
        seen.insert(name);
        let &(ename, pats, tag_len) = ENZYME_DEFINITIONS
            .iter()
            .find(|(n, _, _)| n == &name)
            .unwrap_or_else(|| panic!("unknown enzyme: {}", name));
        for (i, pat) in pats.iter().enumerate() {
            out.push(PatternSpec::new(ename, pat, tag_len, i > 0)?);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_build_patterns_all() {
        let pats = build_patterns("all").unwrap();
        assert_eq!(pats.len(), 29);
    }

    #[test]
    fn test_bcgi_parse_and_mismatch() {
        let spec = PatternSpec::new("BcgI", r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", 32, false).unwrap();
        assert_eq!(spec.core_start, 10);
        assert_eq!(spec.core_end, 22);
        let ok = bcgi_window("CGA", "CCCCCC", "TGC");
        assert_eq!(spec.core_mismatches(&ok), 0);
        let one_mm = bcgi_window("CAA", "CCCCCC", "TGC");
        assert_eq!(spec.core_mismatches(&one_mm), 1);
        let flank = bcgi_window("CGA", "CCCCCC", "TGC");
        // Flank mismatches don't count.
        assert_eq!(spec.core_mismatches(&flank), 0);
    }

    fn bcgi_window(left: &str, gap: &str, right: &str) -> Vec<u8> {
        ("A".repeat(10) + left + gap + right + &"G".repeat(10)).into_bytes()
    }

    #[test]
    fn test_degenerate_class() {
        let spec = PatternSpec::new("HaeIV", r"[ACGT]{7}GA[CT][ACGT]{5}[AG]TC[ACGT]{9}", 27, false).unwrap();
        let ok = b"AAAAAAAGACAAAAAATCAAAAAAAAA";
        assert_eq!(spec.core_mismatches(ok), 0);
        let bad = b"AAAAAAAGAAAAAAAATCAAAAAAAAA"; // [CT] replaced by A
        assert_eq!(spec.core_mismatches(bad), 1);
    }

    #[test]
    fn test_exact_site_found_tolerantly() {
        let spec = PatternSpec::new("BcgI", r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", 32, false).unwrap();
        let body = bcgi_window("CGA", "CCCCCC", "TGC");
        let mut site = b"GG".to_vec();
        site.extend_from_slice(&body);
        site.extend_from_slice(b"TT");
        let finder = TolerantSiteFinder::new(vec![spec], 2).unwrap();
        let hits = finder.find_tags(&site);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].0, 2);
    }

    #[test]
    fn test_one_core_mismatch_found() {
        let spec = PatternSpec::new("BcgI", r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", 32, false).unwrap();
        let body = bcgi_window("CAA", "CCCCCC", "TGC");
        let mut site = b"GG".to_vec();
        site.extend_from_slice(&body);
        site.extend_from_slice(b"TT");
        let finder2 = TolerantSiteFinder::new(vec![spec.clone()], 2).unwrap();
        assert_eq!(finder2.find_tags(&site).len(), 1);
        let finder0 = TolerantSiteFinder::new(vec![spec], 0).unwrap();
        assert_eq!(finder0.find_tags(&site).len(), 0);
    }

    #[test]
    fn test_split_mismatch_across_both_anchors_missed() {
        let spec = PatternSpec::new("BcgI", r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", 32, false).unwrap();
        let body = bcgi_window("CAA", "CCCCCC", "TAC");
        let mut site = b"GG".to_vec();
        site.extend_from_slice(&body);
        site.extend_from_slice(b"TT");
        let finder = TolerantSiteFinder::new(vec![spec], 2).unwrap();
        assert_eq!(finder.find_tags(&site).len(), 0);
    }

    #[test]
    fn test_three_core_mismatch_rejected() {
        let spec = PatternSpec::new("BcgI", r"[ACGT]{10}CGA[ACGT]{6}TGC[ACGT]{10}", 32, false).unwrap();
        let body = bcgi_window("AAA", "CCCCCC", "TAC");
        let mut site = b"GG".to_vec();
        site.extend_from_slice(&body);
        site.extend_from_slice(b"TT");
        let finder = TolerantSiteFinder::new(vec![spec], 2).unwrap();
        assert_eq!(finder.find_tags(&site).len(), 0);
    }
}
