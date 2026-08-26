# strain2blong_rust

Standalone Rust implementation of the Strain2bLong tolerant Layer-0 / Layer-1 / Layer-2 pipeline.

It mirrors and replaces the earlier Python `clr.py` / `clrl2.py` prototypes:

- tolerant Type-IIB tag extraction for 16 enzymes,
- 12 bp double-ended seed index,
- seed-recall + banded edit-distance (≤ 6) S3 matching,
- genome-row aggregation with the error-aware ANI model,
- Layer-2 strain deconvolution with support / coverage / consistency / q25 divergence gates.

## Build

Use the project-local Cargo home to avoid interfering with other Rust tools:

```bash
cd /Users/macstudio/Downloads/Strain2bLong/strain2blong_rust
export CARGO_HOME="$PWD/.cargo_home"
cargo build --release
```

The binary is produced at `target/release/strain2blong_rust`.

## Run Layer-1 only

```bash
./target/release/strain2blong_rust \
  --db results/e2e/db_all \
  --reads data/sim/MSA1002/pacbio/50x.fastq.gz \
  --enzymes all \
  --out results/phase3_4/profiles/MSA1002_pacbio_50x
```

Outputs:

- `<out>_clr_stats.json` — `e_hat`, `read_tags`, `hit_events`.
- `<out>_counts.json` — per-DB-tag `counts`, `divs`, `genome_rows`.

## Run Layer-1 + Layer-2

```bash
./target/release/strain2blong_rust \
  --db results/e2e/db_all \
  --reads data/sim/MSA1002/pacbio/50x.fastq.gz \
  --enzymes all \
  --out results/phase3_4_rust_l2/MSA1002_pacbio_50x \
  --layer2
```

Additional outputs:

- `<out>_profile_strains.tsv`
- `<out>_run_report.json`

## Test

```bash
export CARGO_HOME="$PWD/.cargo_home"
cargo test
```
