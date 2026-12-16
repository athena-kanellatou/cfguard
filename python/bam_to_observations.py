"""Conservative candidate-SNV BAM adapter; one observation per read-group/template/site."""
import argparse
import csv
from collections import defaultdict
import pysam
from reference import HEADER


def convert(bam_path, candidates, output):
    """Use indexed locus fetches; overlapping agreeing mates count once, conflicts drop.

    This is a correctness-oriented adapter, not an optimized exome-wide BAM traversal.
    Only proper primary, nonduplicate pairs with known MAPQ and TLEN are supported.
    """
    with open(candidates, newline='') as h:
        reader = csv.DictReader(h, delimiter='\t')
        if reader.fieldnames != ['site', 'chrom', 'pos', 'ref', 'alt']:
            raise ValueError('invalid candidate header')
        sites = list(reader)
    if len({s['site'] for s in sites}) != len(sites):
        raise ValueError('duplicate candidate site')
    for s in sites:
        if not s['site'] or not s['site'].isascii() or int(s['pos']) < 1:
            raise ValueError('invalid site or position')
        if s['ref'] not in 'ACGT' or s['alt'] not in 'ACGT' or len(s['ref']) != 1 or len(s['alt']) != 1 or s['ref'] == s['alt']:
            raise ValueError('only biallelic SNVs are supported')
    with pysam.AlignmentFile(bam_path, 'rb') as bam, open(output, 'w', newline='') as h:
        if not bam.has_index():
            raise ValueError('indexed BAM required')
        w = csv.writer(h, delimiter='\t', lineterminator='\n')
        w.writerow(HEADER)
        for s in sorted(sites, key=lambda x: x['site']):
            position = int(s['pos']) - 1
            templates = defaultdict(list)
            for read in bam.fetch(s['chrom'], position, position + 1):
                if (read.is_unmapped or not read.is_proper_pair or read.is_secondary or
                        read.is_supplementary or read.is_duplicate or read.is_qcfail or
                        read.mate_is_unmapped or read.next_reference_id != read.reference_id or
                        read.mapping_quality == 255 or read.mapping_quality < 30 or
                        not 1 <= abs(read.template_length) <= 10000 or
                        read.query_qualities is None):
                    continue
                qpos = next((q for q, r in read.get_aligned_pairs(matches_only=True) if r == position), None)
                if qpos is None or read.query_qualities[qpos] < 20:
                    continue
                name = (read.get_tag('RG') if read.has_tag('RG') else '') + ':' + read.query_name
                if not name.isascii() or any(c in name for c in '\t\r\n'):
                    raise ValueError('fragment IDs must be ASCII without separators')
                templates[name].append((read.query_sequence[qpos], abs(read.template_length),
                                        read.mapping_quality, read.query_qualities[qpos]))
            for name in sorted(templates):
                obs = templates[name]
                # Reject discordant mates or inconsistent template-length metadata.
                if len({(o[0], o[1]) for o in obs}) != 1:
                    continue
                base, length = obs[0][:2]
                allele = 'R' if base == s['ref'] else 'A' if base == s['alt'] else 'O'
                w.writerow([s['site'], name, allele, length, min(o[2] for o in obs), min(o[3] for o in obs)])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('bam')
    p.add_argument('candidates')
    p.add_argument('output')
    a = p.parse_args()
    convert(a.bam, a.candidates, a.output)
