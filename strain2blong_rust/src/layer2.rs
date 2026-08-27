//! CLR tolerant Layer-2: cluster deconvolution ported from `strain2blong/clrl2.py`.
//!
//! Implements the core V7 gates:
//! - cluster panel construction from manifest + members TSV,
//! - panel_stats with winsorized depth,
//! - species resolve gate,
//! - support / coverage / consistency gates,
//! - q25 divergence gate (absolute + relative),
//! - near-copy challenger filter,
//! - optional phase-aware q25 wrapper,
//! - strain-row abundance normalization.
//!
//! SV gate and Bayes gate are intentionally skipped in this first cut.

use crate::index::TagIndex;
use crate::matching::edit_distance_banded;
use anyhow::{Context, Result};
use serde::Serialize;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

// ---- Constants copied from clrl2.py -----------------------------------------

const MIN_SUPPORT_MARKERS: usize = 8;
const MIN_COVERAGE: f64 = 0.1;
const MIN_CONSISTENCY: f64 = 0.5;
const SINGLETON_SAFE_DEPTH: f64 = 3.0;
const TRIM_FRACTION: usize = 100;

const SP_DETECT: usize = 10;
const MIN_FLOOR_FRACTION: f64 = 0.25;

const ABS_DIV_MARGIN: f64 = 0.02;
const REL_DIV_MARGIN: f64 = 0.02;
const NEAR_COPY_EDIT: usize = 3;
const MIN_ANCHOR_HITS: usize = 45;
const MIN_PHASED_HITS: usize = 45;

const NEAR_COPY_MAX_CANDIDATES: usize = 256;

// ---- Data structures --------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ClusterPanel {
    pub unique: Vec<u32>, // sorted
    pub tags: BTreeSet<u32>,
}

#[derive(Debug, Clone)]
pub struct SpeciesPanels {
    pub name: String,
    pub specific: BTreeSet<u32>,
    pub clusters: HashMap<String, ClusterPanel>,
}

#[derive(Debug, Clone, Serialize)]
pub struct StrainRow {
    pub species: String,
    pub cluster: String,
    pub abundance: f64,
    pub coverage: f64,
    pub support: usize,
    pub depth: f64,
    pub global_abundance: f64,
    pub sample_fraction: f64,
    pub n_markers: usize,
    pub log_bf: Option<f64>,
    pub bayes_post: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct PanelStats {
    pub panel: usize,
    pub detected1: usize,
    pub detected2: usize,
    pub depth: f64,
}

#[derive(Debug, Clone, serde::Deserialize)]
pub struct ManifestSpecies {
    pub name: String,
    pub safe_name: String,
    #[serde(rename = "cluster_db")]
    pub _cluster_db: String,
    #[serde(rename = "members_tsv")]
    pub members_tsv: String,
    #[serde(rename = "genome_to_cluster")]
    pub genome_to_cluster: HashMap<String, String>,
}

#[derive(Debug, Clone, serde::Deserialize)]
pub struct Manifest {
    pub version: Option<u32>,
    pub tool: Option<String>,
    pub enzymes: Option<String>,
    pub panel_total_tags: Option<u64>,
    pub species: Vec<ManifestSpecies>,
}

#[derive(Debug, Clone, Serialize)]
pub struct SpeciesDecision {
    pub status: String,
    pub passed: bool,
    pub best_ani: f64,
    pub best_eff_cov: f64,
    pub tax_abund_sum: f64,
    pub reasons: Vec<String>,
    pub genomes: Vec<serde_json::Value>,
}

// ---- Manifest / members parsing ---------------------------------------------

pub fn load_manifest(db_dir: &Path) -> Result<Manifest> {
    let path = db_dir.join("db_manifest.json");
    let fh = File::open(&path)
        .with_context(|| format!("failed to open manifest {}", path.display()))?;
    let manifest: Manifest = serde_json::from_reader(fh)
        .with_context(|| format!("failed to parse manifest {}", path.display()))?;
    Ok(manifest)
}

#[allow(dead_code)]
fn parse_members_tsv(path: &Path) -> Result<HashMap<String, String>> {
    let fh = File::open(path)
        .with_context(|| format!("failed to open members TSV {}", path.display()))?;
    let reader = BufReader::new(fh);
    let mut out = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() >= 2 {
            out.insert(parts[0].to_string(), parts[1].to_string());
        }
    }
    Ok(out)
}

// ---- Panel construction -----------------------------------------------------

/// Build per-species cluster panels from manifest + index owners.
pub fn build_cluster_panels(
    index: &TagIndex,
    manifest: &Manifest,
    passed_species: &[String],
) -> Result<HashMap<String, SpeciesPanels>> {
    // genome_id -> (species, cluster)
    let mut g2c: HashMap<String, (String, String)> = HashMap::new();
    for sp in &manifest.species {
        for (gname, cid) in &sp.genome_to_cluster {
            g2c.insert(gname.clone(), (sp.name.clone(), cid.clone()));
        }
    }

    let want: HashSet<String> = passed_species.iter().cloned().collect();
    let mut out: HashMap<String, SpeciesPanels> = HashMap::new();
    for sp in passed_species {
        out.insert(
            sp.clone(),
            SpeciesPanels {
                name: sp.clone(),
                specific: BTreeSet::new(),
                clusters: HashMap::new(),
            },
        );
    }

    for (tid, owners) in index.owners.iter().enumerate() {
        let mut occ: HashSet<(String, String)> = HashSet::new();
        for &gi in owners {
            if let Some(name) = index.genome_names.get(gi as usize) {
                if let Some(hit) = g2c.get(name) {
                    occ.insert(hit.clone());
                }
            }
        }
        if occ.is_empty() {
            continue;
        }

        // Species set across all owners in the full DB (not just passed species).
        let all_sps: HashSet<String> = occ.iter().map(|(s, _)| s.clone()).collect();

        // Add tag to cluster tag sets.
        for (sp, cid) in &occ {
            if let Some(d) = out.get_mut(sp) {
                let cl = d.clusters.entry(cid.clone()).or_insert_with(|| ClusterPanel {
                    unique: Vec::new(),
                    tags: BTreeSet::new(),
                });
                cl.tags.insert(tid as u32);
            }
        }

        // Species-specific marker: owned only by genomes from a single species
        // (judged against the whole reference panel), and that species is wanted.
        if all_sps.len() == 1 {
            let sp = all_sps.iter().next().unwrap().clone();
            if want.contains(&sp) {
                if let Some(d) = out.get_mut(&sp) {
                    d.specific.insert(tid as u32);
                }
                let clus_of_sp: HashSet<String> =
                    occ.iter().filter(|(s, _)| *s == sp).map(|(_, c)| c.clone()).collect();
                if clus_of_sp.len() == 1 {
                    let cid = clus_of_sp.iter().next().unwrap().clone();
                    if let Some(d) = out.get_mut(&sp) {
                        if let Some(cl) = d.clusters.get_mut(&cid) {
                            cl.unique.push(tid as u32);
                        }
                    }
                }
            }
        }
    }

    // Sort unique vectors for deterministic output.
    for d in out.values_mut() {
        for cl in d.clusters.values_mut() {
            cl.unique.sort_unstable();
            cl.unique.dedup();
        }
    }

    Ok(out)
}

// ---- Statistical helpers ----------------------------------------------------

fn min_count_for(depth: f64) -> usize {
    if depth >= SINGLETON_SAFE_DEPTH {
        2
    } else {
        1
    }
}

fn detectable_fraction(lambda: f64) -> f64 {
    if lambda <= 0.0 {
        0.0
    } else {
        1.0 - (-lambda).exp()
    }
}

fn effective_min_coverage(depth: f64, min_coverage: f64) -> f64 {
    min_coverage * detectable_fraction(depth)
}

pub fn panel_stats(obs: &[u32]) -> PanelStats {
    let panel = obs.len();
    if panel == 0 {
        return PanelStats {
            panel: 0,
            detected1: 0,
            detected2: 0,
            depth: 0.0,
        };
    }
    let mut sorted = obs.to_vec();
    sorted.sort_unstable();
    let detected1 = panel - sorted.partition_point(|&x| x < 1);
    let detected2 = panel - sorted.partition_point(|&x| x < 2);
    if detected1 == 0 {
        return PanelStats {
            panel,
            detected1,
            detected2,
            depth: 0.0,
        };
    }
    let cap_idx = (panel - 1).saturating_sub(detected1 / TRIM_FRACTION);
    let cap = sorted[cap_idx];
    let depth = sorted.iter().map(|&c| c.min(cap) as f64).sum::<f64>() / panel as f64;
    PanelStats {
        panel,
        detected1,
        detected2,
        depth,
    }
}

pub fn species_resolve_gate(
    present: usize,
    panel: usize,
    lambda_sp: f64,
    detect: usize,
) -> (bool, usize) {
    // Scale the floor with panel size so small species panels are not permanently
    // guard_blocked, while keeping a cap to avoid over-relaxing large panels.
    let floor = (panel as f64 * 0.5).max(10.0).min(200.0);
    let reachable = detectable_fraction(lambda_sp).clamp(MIN_FLOOR_FRACTION, 1.0);
    let gate = ((floor * reachable).ceil() as usize).max(detect).max(1);
    (present >= gate, gate)
}

// ---- Divergence quantile ----------------------------------------------------

pub fn hit_div_quantile(
    tids: &[u32],
    counts: &[u32],
    divs: &[f64],
    q: f64,
) -> Option<f64> {
    let mut pairs: Vec<(f64, f64)> = Vec::new();
    let mut total_weight = 0.0;
    for &tid in tids {
        let t = tid as usize;
        if t >= counts.len() {
            continue;
        }
        let c = counts[t] as f64;
        if c <= 0.0 {
            continue;
        }
        let avg = divs[t] / c;
        pairs.push((avg, c));
        total_weight += c;
    }
    if pairs.is_empty() {
        return None;
    }
    pairs.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let target = q * total_weight;
    let mut acc = 0.0;
    for &(avg, w) in &pairs {
        acc += w;
        if acc >= target {
            return Some(avg);
        }
    }
    pairs.last().map(|(avg, _)| *avg)
}

/// Phase-aware q25 wrapper.
fn gate_q25(
    tids: &[u32],
    counts: &[u32],
    divs: &[f64],
    phased_counts: Option<&[u32]>,
    phased_divs: Option<&[f64]>,
) -> Option<f64> {
    if let (Some(pc), Some(pd)) = (phased_counts, phased_divs) {
        let n: u32 = tids.iter().map(|&t| pc.get(t as usize).copied().unwrap_or(0)).sum();
        if n >= MIN_PHASED_HITS as u32 {
            return hit_div_quantile(tids, pc, pd, 0.25);
        }
    }
    hit_div_quantile(tids, counts, divs, 0.25)
}

// ---- Near-copy filter -------------------------------------------------------

fn segment_index(tids: &[u32], tags: &[Vec<u8>], max_bucket: usize) -> HashMap<Vec<u8>, Vec<u32>> {
    let mut idx: HashMap<Vec<u8>, Vec<u32>> = HashMap::new();
    let mut sorted_tids = tids.to_vec();
    sorted_tids.sort_unstable();
    for t in sorted_tids {
        if t as usize >= tags.len() {
            continue;
        }
        let s = &tags[t as usize];
        if s.is_empty() {
            continue;
        }
        let l = s.len();
        for i in 0..4 {
            let start = i * l / 4;
            let end = (i + 1) * l / 4;
            let seg = s[start..end].to_vec();
            let bucket = idx.entry(seg).or_default();
            if bucket.len() < max_bucket {
                bucket.push(t);
            }
        }
    }
    idx
}

/// Drop tags from `tids` that have an edit-distance ≤ max_edit neighbour in `other_tids`.
pub fn drop_near_copies(
    tids: &[u32],
    other_tids: &[u32],
    index: &TagIndex,
    max_edit: usize,
) -> Vec<u32> {
    if other_tids.is_empty() {
        return tids.to_vec();
    }
    let seg_idx = segment_index(other_tids, &index.tags, NEAR_COPY_MAX_CANDIDATES);
    let mut out: Vec<u32> = Vec::new();
    for &t in tids {
        if t as usize >= index.tags.len() {
            continue;
        }
        let s = &index.tags[t as usize];
        if s.is_empty() {
            out.push(t);
            continue;
        }
        let l = s.len();
        let mut cands: HashSet<u32> = HashSet::new();
        let mut too_many = false;
        for i in 0..4 {
            let start = i * l / 4;
            let end = (i + 1) * l / 4;
            let seg = &s[start..end];
            if let Some(bucket) = seg_idx.get(seg) {
                cands.extend(bucket.iter().copied());
            }
            if cands.len() > NEAR_COPY_MAX_CANDIDATES {
                too_many = true;
                break;
            }
        }
        if too_many {
            // Conservative: keep tag when candidate set explodes.
            out.push(t);
            continue;
        }
        let has_near = cands.iter().any(|&u| {
            if u as usize >= index.tags.len() {
                return false;
            }
            edit_distance_banded(s, &index.tags[u as usize], max_edit) <= max_edit
        });
        if !has_near {
            out.push(t);
        }
    }
    out
}

// ---- Species gate (Layer-1 aggregation) -------------------------------------

#[derive(Debug, Clone, Default)]
pub struct GenomeRowLite {
    pub genome_id: String,
    pub species: String,
    pub ani: f64,
    pub eff_cov: f64,
    pub tax_abund: f64,
    pub common_tags: usize,
    pub total_tags: usize,
}

/// Build a genome_id -> species lookup from the manifest.
pub fn build_genome_lookup(manifest: &Manifest) -> HashMap<String, String> {
    let mut lookup = HashMap::new();
    for sp in &manifest.species {
        for gname in sp.genome_to_cluster.keys() {
            lookup.insert(gname.clone(), sp.name.clone());
        }
    }
    lookup
}

/// Apply species-level aggregation gates (max ANI / max eff_cov per species).
pub fn apply_species_gates(
    rows: &[GenomeRowLite],
    min_ani: f64,
    min_eff_cov: f64,
) -> HashMap<String, SpeciesDecision> {
    let mut by_species: HashMap<String, SpeciesDecision> = HashMap::new();
    for row in rows {
        let dec = by_species.entry(row.species.clone()).or_insert_with(|| SpeciesDecision {
            status: "pass".to_string(),
            passed: true,
            best_ani: 0.0,
            best_eff_cov: 0.0,
            tax_abund_sum: 0.0,
            reasons: Vec::new(),
            genomes: Vec::new(),
        });
        dec.tax_abund_sum += row.tax_abund;
        dec.genomes.push(serde_json::json!({
            "genome_id": row.genome_id,
            "ani": row.ani,
            "eff_cov": row.eff_cov,
            "tax_abund": row.tax_abund,
            "common_tags": row.common_tags,
            "total_tags": row.total_tags,
        }));
        if row.ani > dec.best_ani {
            dec.best_ani = row.ani;
        }
        if row.eff_cov > dec.best_eff_cov {
            dec.best_eff_cov = row.eff_cov;
        }
    }

    for dec in by_species.values_mut() {
        let mut reasons = Vec::new();
        if dec.best_ani < min_ani {
            reasons.push(format!(
                "species aggregated ANI {:.2} < min_ani {}",
                dec.best_ani, min_ani
            ));
        }
        if dec.best_eff_cov < min_eff_cov {
            reasons.push(format!(
                "species aggregated eff_cov {:.4} < min_eff_coverage {}",
                dec.best_eff_cov, min_eff_cov
            ));
        }
        dec.passed = reasons.is_empty();
        if dec.passed {
            dec.status = "pass".to_string();
            dec.reasons.clear();
        } else {
            dec.status = if dec.best_ani < min_ani {
                "novel_or_unresolved".to_string()
            } else {
                "low_coverage".to_string()
            };
            dec.reasons = reasons;
        }
    }

    by_species
}

// ---- Main deconvolution -----------------------------------------------------

#[derive(Debug, Clone)]
struct Candidate {
    species: String,
    cluster: String,
    abundance: f64,
    coverage: f64,
    support: usize,
    depth: f64,
    n_markers: usize,
    div_q25: f64,
    div_q25_phased: Option<f64>,
    n_hits: usize,
    n_hits_phased: usize,
    #[allow(dead_code)]
    obs: Vec<u32>,
    unique: Vec<u32>, // panel tag ids
}

/// Run the full Layer-2 deconvolution.
///
/// `counts` and `divs` are per-tag arrays aligned with `index.tags`.
/// `phased_counts`/`phased_divs` are optional per-tag arrays for phase-aware q25.
pub fn clr_strain_rows(
    index: &TagIndex,
    manifest: &Manifest,
    counts: &[u32],
    divs: &[f64],
    passed_species: &[String],
    total_tag_obs: u64,
    e_hat: f64,
    phased_counts: Option<&[u32]>,
    phased_divs: Option<&[f64]>,
) -> Result<(Vec<StrainRow>, HashMap<String, serde_json::Value>)> {
    let panels = build_cluster_panels(index, manifest, passed_species)?;

    let mut rows: Vec<StrainRow> = Vec::new();
    let mut status: HashMap<String, serde_json::Value> = HashMap::new();

    for sp in passed_species {
        let d = match panels.get(sp) {
            Some(d) if !d.clusters.is_empty() => d,
            _ => {
                status.insert(sp.clone(), serde_json::json!({"status": "no_cluster_db"}));
                continue;
            }
        };

        // Species resolve gate.
        let sp_obs: Vec<u32> = d.specific.iter().map(|&t| counts.get(t as usize).copied().unwrap_or(0)).collect();
        let sp_stats = panel_stats(&sp_obs);
        let mc = min_count_for(sp_stats.depth);
        let present: usize = sp_obs.iter().filter(|&&c| c >= mc as u32).count();
        let (ok, gate) = species_resolve_gate(present, sp_stats.panel, sp_stats.depth, SP_DETECT);
        let sp_info = serde_json::json!({
            "markers_seen": present,
            "markers_total": sp_stats.panel,
            "depth": round4(sp_stats.depth),
            "resolve_gate": gate,
        });
        if !ok {
            status.insert(
                sp.clone(),
                serde_json::json!({
                    "status": "guard_blocked",
                    "markers_seen": present,
                    "markers_total": sp_stats.panel,
                    "depth": round4(sp_stats.depth),
                    "resolve_gate": gate,
                }),
            );
            continue;
        }

        // Per-cluster panel stats.
        let mut candidates: Vec<Candidate> = Vec::new();
        let mut cluster_ids: Vec<String> = d.clusters.keys().cloned().collect();
        cluster_ids.sort();
        for cid in &cluster_ids {
            let cl = &d.clusters[cid];
            if cl.unique.is_empty() {
                continue;
            }
            let obs: Vec<u32> = cl.unique.iter().map(|&t| counts.get(t as usize).copied().unwrap_or(0)).collect();
            let stats = panel_stats(&obs);
            if stats.panel == 0 {
                continue;
            }
            let support_threshold = min_count_for(stats.depth);
            let support = if support_threshold == 2 {
                stats.detected2
            } else {
                stats.detected1
            };
            if support < MIN_SUPPORT_MARKERS {
                continue;
            }
            let coverage = stats.detected1 as f64 / stats.panel as f64;
            if coverage < effective_min_coverage(stats.depth, MIN_COVERAGE) {
                continue;
            }
            let expected = detectable_fraction(stats.depth);
            if expected > 0.0 && coverage / expected < MIN_CONSISTENCY {
                continue;
            }
            let n_hits: usize = obs.iter().map(|&c| c as usize).sum();
            let q25_u = hit_div_quantile(&cl.unique, counts, divs, 0.25).unwrap_or(1.0);
            let q25_p = gate_q25(&cl.unique, counts, divs, phased_counts, phased_divs);
            let n_ph = if let Some(pc) = phased_counts {
                cl.unique.iter().map(|&t| pc.get(t as usize).copied().unwrap_or(0) as usize).sum()
            } else {
                0
            };
            candidates.push(Candidate {
                species: sp.clone(),
                cluster: cid.clone(),
                abundance: 0.0,
                coverage,
                support,
                depth: stats.depth,
                n_markers: cl.tags.len(),
                div_q25: q25_u,
                div_q25_phased: q25_p,
                n_hits,
                n_hits_phased: n_ph,
                obs,
                unique: cl.unique.clone(),
            });
        }

        // q25 divergence gate + anchor/challenger selection.
        let mut calls: Vec<Candidate> = Vec::new();
        let mut rescued_info: Option<serde_json::Value> = None;
        if !candidates.is_empty() {
            let eligible: Vec<&Candidate> = candidates.iter().filter(|c| c.n_hits >= MIN_ANCHOR_HITS).collect();
            if eligible.is_empty() {
                let mut info = sp_info.clone();
                info["status"] = "resolved_no_call".into();
                info["n_candidates"] = candidates.len().into();
                info["note"] = "all candidate n_hits < anchor minimum evidence".into();
                status.insert(sp.clone(), info);
                continue;
            }
            // Anchor = lowest div_q25, tie-break by higher depth.
            let v7_anchor = *eligible
                .iter()
                .min_by(|a, b| {
                    let ord = a.div_q25.partial_cmp(&b.div_q25).unwrap();
                    ord.then_with(|| b.depth.partial_cmp(&a.depth).unwrap())
                })
                .unwrap();
            let v7_pass = v7_anchor.div_q25 <= e_hat + ABS_DIV_MARGIN;

            let mut rescue_anchor: Option<&Candidate> = None;
            if !v7_pass {
                if let (Some(_), Some(_)) = (phased_counts, phased_divs) {
                    let confirmed: Vec<&Candidate> = eligible
                        .iter()
                        .filter(|c| c.n_hits_phased >= MIN_PHASED_HITS)
                        .copied()
                        .collect();
                    if let Some(cand) = confirmed.iter().min_by(|a, b| {
                        let aq = a.div_q25_phased.unwrap_or(1.0);
                        let bq = b.div_q25_phased.unwrap_or(1.0);
                        let ord = aq.partial_cmp(&bq).unwrap();
                        ord.then_with(|| b.depth.partial_cmp(&a.depth).unwrap())
                    }) {
                        if cand.div_q25_phased.unwrap_or(1.0) <= e_hat + ABS_DIV_MARGIN {
                            rescue_anchor = Some(*cand);
                        }
                    }
                }
            }

            if !v7_pass && rescue_anchor.is_none() {
                status.insert(
                    sp.clone(),
                    serde_json::json!({
                        "status": "divergence_blocked",
                        "best_div_q25": round4(v7_anchor.div_q25),
                        "e_hat": round4(e_hat),
                        "markers_seen": present,
                        "markers_total": sp_stats.panel,
                        "depth": round4(sp_stats.depth),
                        "resolve_gate": gate,
                    }),
                );
                continue;
            }

            if !v7_pass {
                // Rescue branch: report only the rescued anchor.
                let anchor = rescue_anchor.unwrap();
                calls.push(anchor.clone());
                rescued_info = Some(serde_json::json!({
                    "rescued_by_phasing": true,
                    "anchor_phased_q25": round4(anchor.div_q25_phased.unwrap_or(1.0)),
                    "anchor_phased_hits": anchor.n_hits_phased,
                }));
            } else {
                let anchor = v7_anchor;
                calls.push(anchor.clone());
                let anchor_cl = d.clusters.get(&anchor.cluster).unwrap();
                let mut accepted_tags: Vec<u32> = anchor_cl.tags.iter().copied().collect();

                let mut challengers: Vec<&Candidate> =
                    candidates.iter().filter(|c| c.cluster != anchor.cluster).collect();
                challengers.sort_by(|a, b| b.depth.partial_cmp(&a.depth).unwrap());

                for c in challengers {
                    if c.div_q25 > anchor.div_q25 + REL_DIV_MARGIN {
                        continue;
                    }
                    let reduced = drop_near_copies(&c.unique, &accepted_tags, index, NEAR_COPY_EDIT);
                    let obs_red: Vec<u32> = reduced
                        .iter()
                        .map(|&t| counts.get(t as usize).copied().unwrap_or(0))
                        .collect();
                    let red_stats = panel_stats(&obs_red);
                    if red_stats.panel == 0 {
                        continue;
                    }
                    let sup_thr = min_count_for(red_stats.depth);
                    let support = if sup_thr == 2 { red_stats.detected2 } else { red_stats.detected1 };
                    let n_hits_red: usize = obs_red.iter().map(|&x| x as usize).sum();
                    let coverage = red_stats.detected1 as f64 / red_stats.panel as f64;
                    if support < MIN_SUPPORT_MARKERS
                        || n_hits_red < MIN_ANCHOR_HITS
                        || coverage < effective_min_coverage(red_stats.depth, MIN_COVERAGE)
                    {
                        continue;
                    }
                    let expected = detectable_fraction(red_stats.depth);
                    if expected > 0.0 && coverage / expected < MIN_CONSISTENCY {
                        continue;
                    }
                    let q25_red = hit_div_quantile(&reduced, counts, divs, 0.25).unwrap_or(1.0);
                    if q25_red > anchor.div_q25 + REL_DIV_MARGIN {
                        continue;
                    }
                    let challenger_cl = d.clusters.get(&c.cluster).unwrap();
                    accepted_tags.extend(challenger_cl.tags.iter().copied());
                    calls.push(Candidate {
                        species: c.species.clone(),
                        cluster: c.cluster.clone(),
                        abundance: 0.0,
                        coverage,
                        support,
                        depth: red_stats.depth,
                        n_markers: c.n_markers,
                        div_q25: q25_red,
                        div_q25_phased: c.div_q25_phased,
                        n_hits: n_hits_red,
                        n_hits_phased: c.n_hits_phased,
                        obs: obs_red,
                        unique: reduced,
                    });
                }
            }
        }

        // Within-species abundance = depth-normalized.
        let tot: f64 = calls.iter().map(|c| c.depth).sum();
        let n_calls = calls.len();
        let mut sp_calls: Vec<Candidate> = calls;
        for c in &mut sp_calls {
            c.abundance = if tot > 0.0 { c.depth / tot } else { 1.0 / n_calls as f64 };
        }

        // Append to global rows.
        for c in &sp_calls {
            rows.push(StrainRow {
                species: c.species.clone(),
                cluster: c.cluster.clone(),
                abundance: c.abundance,
                coverage: c.coverage,
                support: c.support,
                depth: c.depth,
                global_abundance: 0.0, // filled later
                sample_fraction: 0.0,  // filled later
                n_markers: c.n_markers,
                log_bf: None,
                bayes_post: None,
            });
        }

        let mut status_sp = sp_info.clone();
        status_sp["status"] = if sp_calls.is_empty() { "resolved_no_call" } else { "called" }.into();
        status_sp["n_calls"] = sp_calls.len().into();
        if let Some(r) = rescued_info {
            status_sp["rescued"] = r;
        }
        status.insert(sp.clone(), status_sp);
    }

    // Global abundance and sample fraction.
    let depth_sum: f64 = rows.iter().map(|r| r.depth).sum();
    for r in &mut rows {
        r.global_abundance = if depth_sum > 0.0 { r.depth / depth_sum } else { 0.0 };
        r.sample_fraction = if total_tag_obs > 0 {
            r.depth * r.n_markers as f64 / total_tag_obs as f64
        } else {
            0.0
        };
    }

    rows.sort_by(|a, b| {
        let species_ord = a.species.cmp(&b.species);
        species_ord.then_with(|| b.abundance.partial_cmp(&a.abundance).unwrap())
    });

    Ok((rows, status))
}

fn round4(v: f64) -> f64 {
    (v * 10000.0).round() / 10000.0
}

// ---- Output writers ---------------------------------------------------------

/// Write the strains TSV in the same column order as Python `write_strains_tsv`.
pub fn write_strains_tsv<P: AsRef<Path>>(
    path: P,
    rows: &[StrainRow],
    decisions: &HashMap<String, SpeciesDecision>,
) -> Result<()> {
    use std::io::Write;
    let mut fh = File::create(path.as_ref())?;
    writeln!(
        fh,
        "species\tcluster\tabundance\tcoverage\tsupport\tdepth\tglobal_abundance\tsample_fraction\tn_markers\tlayer1_best_ani\tlayer1_best_eff_cov\tgate_status\tlog_bf\tbayes_post"
    )?;
    for row in rows {
        let dec = decisions.get(&row.species);
        let best_ani = dec.map(|d| d.best_ani).unwrap_or(0.0);
        let best_cov = dec.map(|d| d.best_eff_cov).unwrap_or(0.0);
        let gate_status = dec.map(|d| d.status.as_str()).unwrap_or("");
        let log_bf = row.log_bf.map(|v| format!("{:.4}", v)).unwrap_or_default();
        let bayes = row.bayes_post.map(|v| format!("{:.4}", v)).unwrap_or_default();
        writeln!(
            fh,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{}\t{}",
            row.species,
            row.cluster,
            format_f64(row.abundance),
            format_f64(row.coverage),
            row.support,
            format_f64(row.depth),
            format_f64(row.global_abundance),
            format_f64(row.sample_fraction),
            row.n_markers,
            best_ani,
            best_cov,
            gate_status,
            log_bf,
            bayes,
        )?;
    }
    Ok(())
}

fn format_f64(v: f64) -> String {
    // Match Python repr precision without scientific notation for typical values.
    if v == 0.0 {
        return "0.0".to_string();
    }
    if v.fract() == 0.0 && v.abs() < 1e15 {
        return format!("{:.1}", v);
    }
    let s = format!("{:.6}", v)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string();
    if s.is_empty() || s == "-" {
        "0.0".to_string()
    } else {
        s
    }
}

// ---- Tests ------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::TagIndex;
    use std::collections::HashMap;

    fn tiny_index() -> TagIndex {
        TagIndex {
            seed_len: 12,
            genome_names: vec![
                "sp1__g1".to_string(),
                "sp1__g2".to_string(),
                "sp2__g3".to_string(),
            ],
            tags: vec![
                vec![b'A'; 32],
                vec![b'C'; 32],
                vec![b'G'; 32],
                vec![b'T'; 32],
            ],
            owners: vec![
                vec![0, 1], // shared within sp1
                vec![0],    // unique to g1 -> C0
                vec![1],    // unique to g2 -> C1
                vec![2],    // unique to sp2
            ],
            genome_tag_ids: vec![vec![0, 1], vec![0, 2], vec![3]],
            seed_index: Vec::new(),
        }
    }

    fn tiny_manifest() -> Manifest {
        let mut g2c1 = HashMap::new();
        g2c1.insert("sp1__g1".to_string(), "C0".to_string());
        g2c1.insert("sp1__g2".to_string(), "C1".to_string());
        let mut g2c2 = HashMap::new();
        g2c2.insert("sp2__g3".to_string(), "C0".to_string());
        Manifest {
            version: Some(1),
            tool: None,
            enzymes: None,
            panel_total_tags: None,
            species: vec![
                ManifestSpecies {
                    name: "sp1".to_string(),
                    safe_name: "sp1".to_string(),
                    _cluster_db: "species_dbs/sp1.tsv".to_string(),
                    members_tsv: "species_dbs/sp1.members.tsv".to_string(),
                    genome_to_cluster: g2c1,
                },
                ManifestSpecies {
                    name: "sp2".to_string(),
                    safe_name: "sp2".to_string(),
                    _cluster_db: "species_dbs/sp2.tsv".to_string(),
                    members_tsv: "species_dbs/sp2.members.tsv".to_string(),
                    genome_to_cluster: g2c2,
                },
            ],
        }
    }

    #[test]
    fn test_build_cluster_panels() {
        let idx = tiny_index();
        let manifest = tiny_manifest();
        let panels = build_cluster_panels(&idx, &manifest, &["sp1".to_string()]).unwrap();
        let sp1 = panels.get("sp1").unwrap();
        // Tag 0 owned only by sp1 genomes -> specific, but shared across C0 and C1 -> not unique.
        assert!(sp1.specific.contains(&0));
        assert!(!sp1.specific.contains(&3)); // tag 3 belongs to sp2
        let c0 = sp1.clusters.get("C0").unwrap();
        assert_eq!(c0.unique, vec![1]);
        assert_eq!(c0.tags, [0, 1].iter().copied().collect());
        let c1 = sp1.clusters.get("C1").unwrap();
        assert_eq!(c1.unique, vec![2]);
        assert_eq!(c1.tags, [0, 2].iter().copied().collect());
    }

    #[test]
    fn test_panel_stats() {
        let obs = vec![0, 1, 2, 3, 100, 5, 6, 7, 8, 9];
        let s = panel_stats(&obs);
        assert_eq!(s.panel, 10);
        assert_eq!(s.detected1, 9);
        assert_eq!(s.detected2, 8);
        // top 1% of 9 non-zero => cap at index 9 - 0 = 9 (0-based), cap = 9 (sorted 9th).
        // sorted: [0,1,2,3,5,6,7,8,9,100]; cap_idx = 9 - 0 = 9; cap = sorted[9] = 100.
        // Actually detected1=9, detected1//100 = 0, cap_idx = 9. depth = sum/10.
        let expected = (1.0 + 2.0 + 3.0 + 5.0 + 6.0 + 7.0 + 8.0 + 9.0 + 100.0) / 10.0;
        assert!((s.depth - expected).abs() < 1e-9);
    }

    #[test]
    fn test_hit_div_quantile() {
        let tids = vec![0, 1, 2];
        let counts = vec![2, 3, 1];
        let divs = vec![0.2, 0.3, 0.1]; // avg 0.1, 0.1, 0.1
        let q = hit_div_quantile(&tids, &counts, &divs, 0.25).unwrap();
        // vals = [0.1,0.1, 0.1,0.1,0.1, 0.1]; q25 index = 0 (6*0.25=1.5 -> min(5,1)=1 => vals[1]=0.1).
        assert!((q - 0.1).abs() < 1e-9);
    }

    #[test]
    fn test_species_resolve_gate() {
        // panel=400 -> floor capped at 200, behaves like the old hard-coded constant.
        let (ok, gate) = species_resolve_gate(200, 400, 5.0, 10);
        assert!(ok);
        assert_eq!(gate, 199); // ceil(200 * (1 - e^-5)) = ceil(198.65) = 199
        let (ok2, gate2) = species_resolve_gate(5, 400, 0.01, 10);
        assert!(!ok2);
        assert_eq!(gate2, 50); // ceil(200 * 0.25) = 50
    }

    #[test]
    fn test_species_resolve_gate_small_panel() {
        // panel=100 -> floor=50; with high depth and full detection it should pass.
        let (ok, gate) = species_resolve_gate(100, 100, 10.0, 10);
        assert!(ok);
        assert_eq!(gate, 50); // ceil(50 * 1.0) = 50
    }

    #[test]
    fn test_drop_near_copies() {
        let idx = tiny_index();
        let tids = vec![0, 1, 2, 3];
        let other = vec![0];
        // tag 0 identical to itself; tags 1-3 differ by >3 edits from A*32.
        let kept = drop_near_copies(&tids, &other, &idx, NEAR_COPY_EDIT);
        assert!(!kept.contains(&0));
        assert!(kept.contains(&1));
        assert!(kept.contains(&2));
        assert!(kept.contains(&3));
    }

    #[test]
    fn test_apply_species_gates() {
        let rows = vec![
            GenomeRowLite {
                genome_id: "g1".to_string(),
                species: "sp1".to_string(),
                ani: 99.5,
                eff_cov: 0.15,
                tax_abund: 10.0,
                common_tags: 100,
                total_tags: 1000,
            },
            GenomeRowLite {
                genome_id: "g2".to_string(),
                species: "sp1".to_string(),
                ani: 98.0,
                eff_cov: 0.20,
                tax_abund: 5.0,
                common_tags: 80,
                total_tags: 900,
            },
        ];
        let decisions = apply_species_gates(&rows, 95.0, 0.1);
        let d = decisions.get("sp1").unwrap();
        assert!(d.passed);
        assert_eq!(d.best_ani, 99.5);
        assert_eq!(d.best_eff_cov, 0.20);
    }
}
