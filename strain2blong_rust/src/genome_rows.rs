//! Genome-row aggregation and ANI model.

use crate::index::TagIndex;
use serde::Serialize;

#[derive(Serialize, Clone)]
pub struct GenomeRow {
    pub genome_id: String,
    pub sample_id: String,
    pub ani: f64,
    pub tax_abund: f64,
    pub seq_abund: f64,
    pub common_tags: usize,
    pub total_tags: usize,
    pub eff_cov: f64,
}

pub fn build_genome_rows(
    index: &TagIndex,
    sample_id: &str,
    counts: &[u32],
    divs: &[f64],
    e_hat: f64,
    min_shared_tags: usize,
) -> Vec<GenomeRow> {
    let n_genomes = index.genome_names.len();
    let mut common = vec![std::collections::HashSet::<u32>::new(); n_genomes];
    let mut obs = vec![0u64; n_genomes];
    let mut div_sum = vec![0.0; n_genomes];

    for (tid, &count) in counts.iter().enumerate() {
        if count == 0 {
            continue;
        }
        let div = divs[tid];
        for &gi in &index.owners[tid] {
            let gi = gi as usize;
            common[gi].insert(tid as u32);
            obs[gi] += count as u64;
            div_sum[gi] += div;
        }
    }

    let total_obs = obs.iter().sum::<u64>().max(1) as f64;
    let mut rows = Vec::new();
    for gi in 0..n_genomes {
        let n_common = common[gi].len();
        if n_common < min_shared_tags {
            continue;
        }
        let n_total = index.genome_tag_ids[gi].len();
        let mean_div = if obs[gi] > 0 {
            div_sum[gi] / obs[gi] as f64
        } else {
            1.0
        };
        let q = 1.0 - mean_div;
        let a = if e_hat < 1.0 {
            (q / (1.0 - e_hat)).min(1.0)
        } else {
            q
        };
        rows.push(GenomeRow {
            genome_id: index.genome_names[gi].clone(),
            sample_id: sample_id.to_string(),
            ani: 100.0 * a,
            tax_abund: 100.0 * obs[gi] as f64 / total_obs,
            seq_abund: 100.0 * obs[gi] as f64 / total_obs,
            common_tags: n_common,
            total_tags: n_total,
            eff_cov: if n_total > 0 {
                obs[gi] as f64 / n_total as f64
            } else {
                0.0
            },
        });
    }
    rows.sort_by(|a, b| b.tax_abund.partial_cmp(&a.tax_abund).unwrap());
    rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::TagIndex;
    use std::collections::HashMap;

    fn tiny_index() -> TagIndex {
        TagIndex {
            seed_len: 12,
            genome_names: vec!["g1".to_string(), "g2".to_string()],
            tags: vec![vec![b'A'; 32], vec![b'C'; 32], vec![b'G'; 32]],
            owners: vec![vec![0, 1], vec![0], vec![1]],
            genome_tag_ids: vec![vec![0, 1], vec![0, 2]],
            seed_index: HashMap::new(),
        }
    }

    #[test]
    fn test_rows() {
        let idx = tiny_index();
        let mut counts = vec![0u32; idx.tags.len()];
        let mut divs = vec![0.0; idx.tags.len()];
        counts[0] = 10;
        divs[0] = 0.1 * 10.0;
        counts[1] = 5;
        divs[1] = 0.1 * 5.0;
        let rows = build_genome_rows(&idx, "sample", &counts, &divs, 0.1, 0);
        assert_eq!(rows.len(), 2);
        let g1 = rows.iter().find(|r| r.genome_id == "g1").unwrap();
        assert_eq!(g1.common_tags, 2);
        assert!(g1.ani <= 100.0);
    }
}
