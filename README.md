# Strain2bLong

> Rust-first, alignment-free strain-level profiling for long-read metagenomics using Type-IIB Genome Tags (TGT).

This repository contains the core Rust implementation of **Strain2bLong**. The Python orchestration prototype, analysis data, and manuscript materials are maintained separately and are not part of this repo.

---

## What is Strain2bLong?

Strain2bLong profiles strains in PacBio / Oxford Nanopore metagenomic reads without whole-genome alignment. It combines:

- **Type-IIB restriction tags** as fixed genomic anchors (~25–33 bp, multi-enzyme panel),
- **Tolerant tag extraction and S3 matching** for PacBio CLR / ONT raw reads,
- **A two-layer gate**: Layer-1 species gate (ANI + effective coverage) and Layer-2 strain deconvolution (unique/shared marker model),
- **A compact reference sketch** (`.syldb` / `.sylsp`) reused from Meta2bMap.

For the full method background and benchmarking data, see the companion analysis repository `Strain2bLong-paper`.

---

## Repository layout

```
.
├── Cargo.toml              # Rust crate manifest
├── src/
│   ├── main.rs             # CLI and full Layer-1 / Layer-2 pipeline
│   ├── lib.rs
│   ├── layer2.rs           # Strain deconvolution gates
│   ├── extract.rs          # Tolerant Type-IIB tag extraction
│   ├── patterns.rs         # Enzyme pattern definitions
│   ├── matching.rs         # Seed + banded edit-distance matching
│   ├── index.rs            # In-memory tag index
│   ├── genome_rows.rs      # Genome-row aggregation and ANI model
│   └── io.rs               # Binary / TSV / JSON I/O
└── README.md               # This file
```

---

## Build

Rust 1.70+ is required. The crate uses a project-local Cargo home by default to avoid interfering with other Rust tools:

```bash
cd strain2blong_rust
export CARGO_HOME="$PWD/.cargo_home"
cargo build --release
```

The binary is produced at:

```bash
strain2blong_rust/target/release/strain2blong_rust
```

---

## Quick start

A Strain2bLong database is built from reference genomes with `strain2blong build` (Python prototype, not included here) and contains at minimum:

- `db_manifest.json`
- `refpanel.syldb`
- `species_dbs/<species>.tsv` (cluster markers)
- `species_dbs/<species>.members.tsv` (genome → cluster mapping)

Run the full tolerant Layer-1 + Layer-2 pipeline on PacBio CLR reads:

```bash
./target/release/strain2blong_rust \
  --db /path/to/db \
  --reads /path/to/sample.clr.fastq.gz \
  --enzymes all \
  --out /path/to/output \
  --layer2
```

Outputs:

- `<out>_profile_strains.tsv` — strain-level calls and abundances
- `<out>_run_report.json` — gate decisions and timing
- `<out>_clr_stats.json` — `e_hat`, `read_tags`, `hit_events`
- `<out>_counts.json` — per-tag counts / divergences / genome rows

For HiFi or ONT data, the same binary is used; `--layer2` currently runs the tolerant path that is calibrated for CLR-level error rates and also works on higher-accuracy reads.

---

## CLI options

```text
      --db <DB>                        Path to Strain2bLong DB directory
      --reads <READS>                  Input FASTQ[.gz]
      --enzymes <ENZYMES>              Enzyme set: all or comma-separated list [default: all]
      --out <OUT>                      Output prefix
      --max-core-mm <MAX_CORE_MM>      Max mismatch in the enzyme core [default: 2]
      --max-edit <MAX_EDIT>            Max banded edit distance for S3 validation [default: 6]
      --seed-len <SEED_LEN>            Double-ended seed length [default: 12]
      --min-shared-tags <...>          Layer-1 species detection floor [default: 100]
      --max-candidates <...>           Max candidate tags per seed [default: 256]
      --layer2                         Run Layer-2 strain deconvolution
      --min-ani <MIN_ANI>              Species gate ANI threshold [default: 95]
      --min-eff-coverage <...>         Species gate coverage threshold [default: 0.1]
```

---

## Test

```bash
cd strain2blong_rust
export CARGO_HOME="$PWD/.cargo_home"
cargo test
```

Current status: 25 unit tests covering tag extraction, enzyme pattern matching, S3 edit-distance validation, panel statistics, and Layer-2 gates.

---

## Performance

On PacBio CLR mock-community samples (MSA-1002 / MSA-1003), the Rust Layer-1 + Layer-2 pipeline is **~30–35× faster** than the original Python Layer-1 alone, while producing identical strain calls and evaluation metrics:

| Sample | Depth | Rust wall time | Python Layer-1 only | Speed-up |
|--------|-------|----------------|---------------------|----------|
| MSA1002 | 5× | 6 s | 199 s | ~33× |
| MSA1002 | 10× | 12 s | 385 s | ~32× |
| MSA1002 | 50× | 53 s | 1963 s | ~37× |
| MSA1003 | 5× | 5 s | 159 s | ~32× |
| MSA1003 | 50× | 43 s | — | — |

See `Strain2bLong-paper/results/phase3_4_rust_l2/E2E_REPORT_RUST_L2.md` for the full report.

---

## Roadmap

- [x] Rust Layer-0 / Layer-1 tolerant tag extraction and S3 matching
- [x] Rust Layer-2 strain deconvolution with species gate
- [ ] Phase-aware Layer-2 using read-level tag co-occurrence
- [ ] SV-aware gate integration
- [ ] Top4 enzyme panel as a fast, accuracy-neutral resource mode
- [ ] Systematic benchmark against StrainGE / Lorikeet / INStrain / PanTax on real mock data

---

## License

MIT

---

## Related repositories

- [Meta2bMap](https://github.com/HuangShiLab/Meta2bMap) — Type-IIB tag extraction and species-level profiling
- [Strain2bScan](https://github.com/HuangShiLab/Strain2bScan) — strain-level marker model
- [Syn2bANI](https://github.com/HuangShiLab/Syn2bANI) — TGT / ANI / SV concepts
