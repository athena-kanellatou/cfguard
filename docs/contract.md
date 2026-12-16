# Feature contract v1

Input is UTF-8 TSV with exactly this header:

```
site fragment allele length mapq baseq
```

Fields above are TAB-separated, not space-separated. Keys `(site, fragment)` must be strictly increasing in lexical order. Duplicate keys fail instead of silently double-counting a molecule. Site identifiers should be unique across samples (e.g. sample + chromosome + position + alleles). A fragment is a sequencing template, not a UMI consensus family.

| Field | Meaning |
| --- | --- |
| site | Nonempty candidate SNV identifier |
| fragment | Nonempty unique template identifier within site |
| allele | R = reference, A = specified alternate, O = other base |
| length | Absolute SAM TLEN, integer 1–10,000 |
| mapq | Integer 0–255; 255 means unknown and is excluded |
| baseq | Phred quality integer 0–93 |

Default filters are MAPQ ≥30 and base quality ≥20; short fragments have length **strictly below** 150 bp. Thresholds are explicit CLI arguments for both engines. Adapter filtering currently uses these fixed defaults.

Output is sorted by site with seven exact integer sufficient statistics: reference count, alternate count, other-base count, reference length sum, alternate length sum, reference short count, alternate short count. Alternate fraction can be derived as `alt / (ref + alt + other)`; mean alternate length is `alt_length_sum / alt_count` when the denominator is nonzero. No floating-point genotype calculations are involved.

Sites with observations all filtered out receive zero statistics. Sites with no input observations have no output row; consumers needing the full candidate universe must left-join candidates and explicitly mark no coverage. Zero depth is not a negative finding.

## BAM boundary

The optional adapter accepts coordinate-sorted, indexed BAM and candidate TSV columns `site, chrom, pos, ref, alt`; positions are 1-based. Candidates must be biallelic SNVs. Pysam resolves CIGAR mapping, including soft clips and positions within deletion or reference-skip operations. Deleted/skipped bases contribute no observation.

The adapter requires proper paired primary alignments on the same reference, nonzero plausible TLEN and known MAPQ. It excludes duplicates, QC failures, secondary/supplementary records and low-quality bases. It groups by read group + query name within each candidate site. Agreeing overlapping mates contribute once; conflicting alleles or template lengths discard that template at that site. Quality is the minimum over qualifying mates. A mate that fails quality filters contributes no vote. No UMI deduplication, indel normalization, CNV analysis, fetal fraction estimation or maternal/fetal classification is performed.

The adapter fetches each candidate separately. It is an integration boundary and correctness demonstration, not a claim of a single-pass optimized BAM reader. Memory is proportional to templates at a locus. The Rust kernel streams observations but retains one accumulator per site, so memory is O(number of sites), not O(1). The benchmark starts at normalized TSV input and excludes adapter cost.
