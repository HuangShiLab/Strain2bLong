use std::collections::HashMap;
use std::fs::File;
use std::io::BufWriter;
use std::path::Path;

use anyhow::{bail, Context, Result};
use clap::Parser;

use strain2blong_rust::extract::extract_read_tags;
use strain2blong_rust::genome_rows::build_genome_rows;
use strain2blong_rust::index::TagIndex;
use strain2blong_rust::io::open_fastx;
use strain2blong_rust::layer2::{
    apply_species_gates, build_genome_lookup, clr_strain_rows, load_manifest, write_strains_tsv,
    GenomeRowLite, SpeciesDecision, StrainRow,
};
use strain2blong_rust::patterns::build_patterns;

#[derive(Parser, Debug)]
#[command(name = "strain2blong_rust")]
#[command(about = "Rust CLR tolerant Layer-0/Layer-1/Layer-2 for Strain2bLong")]
struct Args {
    #[arg(long)]
    db: String,
    #[arg(long)]
    reads: String,
    #[arg(long, default_value = "all")]
    enzymes: String,
    #[arg(long)]
    out: String,
    #[arg(long, default_value_t = 2)]
    max_core_mm: usize,
    #[arg(long, default_value_t = 6)]
    max_edit: usize,
    #[arg(long, default_value_t = 10)]
    seed_len: usize,
    #[arg(long, default_value_t = 100)]
    min_shared_tags: usize,
    #[arg(long, default_value_t = 256)]
    max_candidates: usize,
    /// Run the full Layer-1 + Layer-2 pipeline and write profile_strains.tsv / run_report.json.
    #[arg(long, default_value_t = false)]
    layer2: bool,
    /// Minimum aggregated species ANI for the species gate (Layer-2 mode only).
    #[arg(long, default_value_t = 95.0)]
    min_ani: f64,
    /// Minimum aggregated species effective coverage for the species gate (Layer-2 mode only).
    #[arg(long, default_value_t = 0.1)]
    min_eff_coverage: f64,
}

#[derive(serde::Serialize)]
struct Stats {
    e_hat: f64,
    read_tags: u64,
    hit_events: u64,
}

#[derive(serde::Serialize)]
struct CountsOut {
    counts: HashMap<u32, u32>,
    divs: HashMap<u32, f64>,
    phased_counts: HashMap<u32, u32>,
    phased_divs: HashMap<u32, f64>,
    genome_rows: Vec<strain2blong_rust::genome_rows::GenomeRow>,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let index_path = Path::new(&args.db).join("clr_tag_index.bin");
    if !index_path.exists() {
        bail!(
            "Index file not found: {}. Generate it from Python with clr.export_tag_index().",
            index_path.display()
        );
    }

    let index = TagIndex::load(index_path.to_str().unwrap(), args.seed_len)?;
    let patterns = build_patterns(&args.enzymes)?;
    let finder = strain2blong_rust::patterns::TolerantSiteFinder::new(patterns, args.max_core_mm)?;

    let mut counts: HashMap<u32, u32> = HashMap::new();
    let mut divs: HashMap<u32, f64> = HashMap::new();
    let mut n_tags: u64 = 0;
    let mut hit_events: u64 = 0;
    let mut divs_per_hit: Vec<f64> = Vec::new();

    let sample_id = Path::new(&args.reads)
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "sample".to_string());

    let reader = open_fastx(&args.reads)?;
    for (_name, seq) in reader {
        let seq = seq.to_ascii_uppercase();
        for tag in extract_read_tags(&seq, &finder) {
            n_tags += 1;
            let (best_ids, best) = index.match_edit(&tag, args.max_edit, args.max_candidates);
            // Avoid inflating the abundance denominator when multiple tags tie for the
            // best edit distance: assign the whole read event to a single deterministic
            // tag (smallest tid) rather than counting it once per tied tag.
            if best_ids.is_empty() {
                continue;
            }
            let tid = *best_ids.iter().min().unwrap();
            let div = best.unwrap() as f64 / tag.len() as f64;
            hit_events += 1;
            divs_per_hit.push(div);
            *counts.entry(tid).or_insert(0) += 1;
            *divs.entry(tid).or_insert(0.0) += div;
        }
    }

    // Estimate the per-base sequencing-error divergence as the mean of all
    // per-hit divergences. This matches the Python prototype and avoids the
    // 10th-percentile collapsing to 0 on HiFi data, which breaks ANI correction.
    let e_hat = if divs_per_hit.is_empty() {
        0.0
    } else {
        divs_per_hit.iter().sum::<f64>() / divs_per_hit.len() as f64
    };

    // Flatten counts/divs into per-tag arrays aligned with index.
    let counts_vec: Vec<u32> = (0..index.tags.len() as u32)
        .map(|tid| *counts.get(&tid).unwrap_or(&0))
        .collect();
    let divs_vec: Vec<f64> = (0..index.tags.len() as u32)
        .map(|tid| *divs.get(&tid).unwrap_or(&0.0))
        .collect();

    let genome_rows = build_genome_rows(
        &index,
        &sample_id,
        &counts_vec,
        &divs_vec,
        e_hat,
        args.min_shared_tags,
    );

    let stats = Stats {
        e_hat,
        read_tags: n_tags,
        hit_events,
    };

    let out_counts = CountsOut {
        counts,
        divs,
        phased_counts: HashMap::new(),
        phased_divs: HashMap::new(),
        genome_rows: genome_rows.clone(),
    };

    let stats_path = format!("{}_clr_stats.json", args.out);
    let counts_path = format!("{}_counts.json", args.out);
    {
        let fh = BufWriter::new(File::create(&stats_path)?);
        serde_json::to_writer(fh, &stats)?;
    }
    {
        let fh = BufWriter::new(File::create(&counts_path)?);
        serde_json::to_writer(fh, &out_counts)?;
    }

    eprintln!(
        "Rust Layer-1 done: read_tags={}, hit_events={}, e_hat={:.4}, rows={}, stats->{}, counts->{}",
        n_tags,
        hit_events,
        e_hat,
        out_counts.genome_rows.len(),
        stats_path,
        counts_path
    );

    if args.layer2 {
        run_layer2(
            &args,
            &index,
            &genome_rows,
            &counts_vec,
            &divs_vec,
            n_tags,
            &stats,
        )?;
    }

    Ok(())
}

fn run_layer2(
    args: &Args,
    index: &TagIndex,
    genome_rows: &[strain2blong_rust::genome_rows::GenomeRow],
    counts_vec: &[u32],
    divs_vec: &[f64],
    n_tags: u64,
    stats: &Stats,
) -> Result<()> {
    let db_path = Path::new(&args.db);
    let manifest = load_manifest(db_path)
        .with_context(|| format!("failed to load manifest from {}", db_path.display()))?;
    let lookup = build_genome_lookup(&manifest);

    let lite_rows: Vec<GenomeRowLite> = genome_rows
        .iter()
        .map(|r| GenomeRowLite {
            genome_id: r.genome_id.clone(),
            species: lookup.get(&r.genome_id).cloned().unwrap_or_else(|| {
                format!("UNMAPPED:{}", r.genome_id)
            }),
            ani: r.ani,
            eff_cov: r.eff_cov,
            tax_abund: r.tax_abund,
            common_tags: r.common_tags,
            total_tags: r.total_tags,
        })
        .collect();

    let decisions = apply_species_gates(&lite_rows, args.min_ani, args.min_eff_coverage);
    let passed_species: Vec<String> = decisions
        .iter()
        .filter(|(_, d)| d.passed)
        .map(|(sp, _)| sp.clone())
        .collect();
    let blocked_species: Vec<String> = decisions
        .iter()
        .filter(|(_, d)| !d.passed)
        .map(|(sp, _)| sp.clone())
        .collect();

    eprintln!(
        "Rust Layer-2 species gate: {} passed, {} blocked",
        passed_species.len(),
        blocked_species.len()
    );

    let (strain_rows, l2_status) = clr_strain_rows(
        index,
        &manifest,
        counts_vec,
        divs_vec,
        &passed_species,
        n_tags,
        stats.e_hat,
        None,
        None,
    )?;

    let strains_path = format!("{}_profile_strains.tsv", args.out);
    write_strains_tsv(&strains_path, &strain_rows, &decisions)?;

    let report = build_run_report(args, stats, &decisions, &strain_rows, &l2_status);
    let report_path = format!("{}_run_report.json", args.out);
    std::fs::write(&report_path, serde_json::to_string_pretty(&report)?)?;

    eprintln!(
        "Rust Layer-2 done: {} strain calls, strains->{}, report->{}",
        strain_rows.len(),
        strains_path,
        report_path
    );

    Ok(())
}

fn build_run_report(
    args: &Args,
    stats: &Stats,
    decisions: &HashMap<String, SpeciesDecision>,
    strain_rows: &[StrainRow],
    l2_status: &HashMap<String, serde_json::Value>,
) -> serde_json::Value {
    let species_decisions: serde_json::Map<String, serde_json::Value> = decisions
        .iter()
        .map(|(sp, d)| {
            let val = serde_json::json!({
                "status": d.status,
                "passed": d.passed,
                "best_ani": d.best_ani,
                "best_eff_cov": d.best_eff_cov,
                "tax_abund_sum_pct": d.tax_abund_sum,
                "reasons": d.reasons,
                "genomes": d.genomes,
            });
            (sp.clone(), val)
        })
        .collect();

    serde_json::json!({
        "tool": "strain2blong_rust 0.1.0",
        "created": chrono::Local::now().to_rfc3339_opts(chrono::SecondsFormat::Secs, false),
        "inputs": {
            "db": args.db,
            "reads": args.reads,
            "out": args.out,
        },
        "parameters": {
            "enzymes": args.enzymes,
            "layer2": args.layer2,
            "min_ani": args.min_ani,
            "min_eff_coverage": args.min_eff_coverage,
            "min_shared_tags": args.min_shared_tags,
            "max_core_mm": args.max_core_mm,
            "max_edit": args.max_edit,
            "seed_len": args.seed_len,
        },
        "layer1": {
            "e_hat": stats.e_hat,
            "read_tags": stats.read_tags,
            "hit_events": stats.hit_events,
            "species_decisions": species_decisions,
        },
        "layer2": {
            "species_in": passed_sorted(decisions),
            "species_blocked": blocked_sorted(decisions),
            "n_strain_calls": strain_rows.len(),
            "species_status": l2_status,
        },
        "outputs": {
            "profile_strains": format!("{}_profile_strains.tsv", args.out),
            "run_report": format!("{}_run_report.json", args.out),
        },
    })
}

fn passed_sorted(decisions: &HashMap<String, SpeciesDecision>) -> Vec<String> {
    let mut v: Vec<String> = decisions
        .iter()
        .filter(|(_, d)| d.passed)
        .map(|(s, _)| s.clone())
        .collect();
    v.sort();
    v
}

fn blocked_sorted(decisions: &HashMap<String, SpeciesDecision>) -> Vec<String> {
    let mut v: Vec<String> = decisions
        .iter()
        .filter(|(_, d)| !d.passed)
        .map(|(s, _)| s.clone())
        .collect();
    v.sort();
    v
}
