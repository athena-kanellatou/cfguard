# cfguard

**Speed up cfDNA fragment-feature extraction while checking that the evidence stays the same.**

Independent engineering prototype by **Athina Kanellatou**. Rust feature aggregation, a readable Python reference, a candidate-SNV BAM adapter, synthetic mixture benchmarks and a Nextflow regression workflow.

## Measured result

A local run on **1,000,000 synthetic fragment observations across 400 sites** measured **4.84× median speedup** for Rust over the Python reference. All seven integer feature statistics matched at every site and matched the generator-side expected-count oracle.

| Engine | Median wall time | Timed runs |
| --- | ---: | ---: |
| Python reference | 1.1765 s | 7 |
| Rust release build | 0.2432 s | 7 |

One warmup per engine; seeded randomized engine order within each repeat; identical input and filters; process startup and file I/O included. Timings are descriptive results on one shared Linux host, not a guarantee or a comparison with an optimized Python/C-backed library. The measured boundary is **normalized TSV → integer feature table**, excluding BAM conversion and downstream analysis. Full timings, input hash and software versions are in [benchmark.json](results/benchmark.json). Download [report.html](results/report.html) to view the standalone report.

## The problem this solves

Replacing an analysis component with faster code can change overlap handling, filtering or feature values. cfguard provides a narrow replacement boundary with exact checks: count reference/alternate fragments and retain their allele-specific length statistics in one aggregation pass, then fail a regression check if any statistic or site differs.

It demonstrates engineering applicable to cfDNA pipelines where allele support and fragment length matter. It does **not** implement fetal genotyping, claim clinical accuracy, or reproduce a proprietary platform. No patient data or company code is included.

## Run locally

Requirements: Python 3.12, Rust 1.85.0 (pinned by rust-toolchain.toml), Java 21 and Nextflow 25.10.2 for the workflow. The Rust kernel has no third-party dependencies. Pysam is needed for the BAM adapter and tests.

```bash
python3 -m pip install -r requirements.txt
make test
make demo
# Open build/demo-results/report.html
```

Run the actual Nextflow graph with execution tracing:

```bash
mkdir -p build
NXF_VER=25.10.2 nextflow run main.nf
NXF_VER=25.10.2 nextflow run main.nf -resume
```

The graph builds the Rust executable, generates a synthetic cohort, benchmarks both implementations, compares the oracle and publishes the evidence. Run outputs go to `build/nextflow-results/`; resource traces, timeline and execution report go to `build/`. A local executor uses host Python/Rust installations; this version does not claim container portability.

## Try an indexed BAM

Candidate TSV header: `site`, `chrom`, `pos`, `ref`, `alt` (tabs; 1-based position; biallelic SNVs).

```bash
python3 python/bam_to_observations.py sample.bam candidates.tsv observations.tsv
./target/release/cfguard observations.tsv rust.tsv 30 20 150
python3 python/reference.py observations.tsv python.tsv 30 20 150
python3 python/compare.py python.tsv rust.tsv --json concordance.json
```

The adapter counts agreeing overlapping mates once and drops conflicting templates. It handles alignment flags and CIGAR mapping with pysam. Its per-candidate indexed fetches prioritize clarity; adapter runtime is not included in the speedup above. No UMI consensus or indel/CNV support is implemented. Read the [precise feature contract](docs/contract.md) before adapting data.

## What the regression checks cover

- Hand-calculated expected counts and length statistics; threshold boundaries and unknown MAPQ.
- Rejection of duplicate/unsorted fragment keys and malformed input.
- Seeded toy mixtures at 4%, 8%, 12% and 20% fetal fraction, with four maternal/fetal allele scenarios.
- Synthetic indexed BAM with overlapping mates, conflicts, duplicates, secondary/supplementary records, soft clips, deletions and reference skips.
- Deliberate feature corruption and missing-site failures: the comparison CLI exits nonzero.
- A GitHub Actions workflow runs formatting, lint, behavioral checks and the Nextflow graph and saves evidence. Performance is reported, not used as a fragile shared-runner pass/fail threshold.

Feature parity is not variant-call concordance or clinical sensitivity. Fetal fractions are simulator inputs; no fetal fraction is estimated. A real integration would start with profiling the existing pipeline, match its feature definitions and assess internal truth samples before replacing a component. See [design, evidence and next experiment](docs/design.md).

## Project map

| Path | Purpose |
| --- | --- |
| `src/main.rs` | Validated streaming aggregation into per-site statistics |
| `python/reference.py` | Independent readable reference |
| `python/bam_to_observations.py` | Candidate-SNV BAM normalization and mate handling |
| `python/simulate.py` | Seeded mixtures and expected feature counts |
| `python/compare.py` | Exact regression gate |
| `python/benchmark.py` | Repeated timings, stratified checks and HTML/JSON evidence |
| `main.nf` | Executable build → simulation → validation workflow |
| `tests/test_pipeline.py` | Behavioral, BAM and negative tests |

MIT licensed. Independent portfolio work; no affiliation or endorsement.
