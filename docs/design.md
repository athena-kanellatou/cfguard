# Engineering rationale and next experiment

An engineering migration needs two independently assessed properties: faster execution and preserved biological evidence. A narrow, exact feature contract makes a Rust substitution reviewable before integrating a genotype model.

This prototype aggregates allele support and allele-specific fragment lengths together. It provides independent Python/Rust implementations, a generator-side expected-count oracle, hand-calculated fixtures, BAM overlap/CIGAR tests, fail-closed regression comparison and a runnable Nextflow graph. It does not implement or recreate FirstHelix, and does not establish an existing FGI bottleneck.

## Evidence tiers

1. Hand-calculated examples verify threshold boundaries and counting semantics.
2. Synthetic scenarios verify integer statistics under controlled mixtures at 4%, 8%, 12% and 20% fetal fraction. Scenarios are paternal heterozygous, maternal-only alternate, shared heterozygous and reference. Maternal-only is a toy mother-heterozygous/fetus-reference scenario, not a general inheritance model.
3. An indexed synthetic BAM verifies agreeing/conflicting overlapping mates, alignment flags, soft clipping, deletions and reference skips.
4. Seven alternating-order timings plus warmup measure local TSV aggregation performance. Startup and I/O are included. No machine-dependent speed threshold blocks CI.

Agreement with a reference catches implementation changes; it cannot establish clinical accuracy. A shared implementation assumption can be wrong in both engines. The generator and hand-computed fixtures reduce this risk but do not replace external truth.

## Integration experiment with an internal team

Start with their runtime trace and existing feature definitions. If alignment decoding or feature extraction dominates, investigate a Rust HTSlib/noodles implementation, indexed region batching, or avoiding repeated alignment-file scans. If the delay is scheduling, decompression or remote I/O, a language rewrite may have little impact.

Before replacing a production component, agree on overlap and UMI semantics, reference builds, candidate ordering, multiallelic/indel handling and exact or numerical tolerances. Compare full internal outputs by fetal fraction, coverage and variant class. Independently established truth samples are required to assess sensitivity/precision; use held-out patients and laboratory batches for any model evaluation. Measure end-to-end turnaround, cost per sample, peak memory and failure recovery under representative concurrency.

## Sources and scope

Public sources motivating the problem, not evidence that this implementation matches a proprietary pipeline:

- [FGI technology](https://firstgenomicinsights.com/technology/): exome-wide cfDNA, maternal/fetal mixture, allele fraction and fragment size.
- [Labcorp collaboration, December 10, 2026](https://www.labcorp.com/education-events/press-releases/labcorp-and-first-genomic-insights-collaborate-bring-next): development and scale-up context.
- [Brand et al., NEJM 2023](https://doi.org/10.1056/NEJMc2216144): proof-of-concept noninvasive fetal exome screening.
- [SAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf): flags, CIGAR and TLEN semantics.
- [Pysam API](https://pysam.readthedocs.io/en/latest/api.html): indexed alignment access.
- [Nextflow execution reports](https://docs.seqera.io/nextflow/reports): resource and scheduling traces.

Independent portfolio project. No affiliation, endorsement, patient data or proprietary code.
