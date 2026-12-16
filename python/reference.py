"""Readable independent reference implementation of the version 1 contract."""
import argparse
import csv

HEADER = ['site', 'fragment', 'allele', 'length', 'mapq', 'baseq']
OUTPUT = ['site', 'ref_count', 'alt_count', 'other_count', 'ref_length_sum',
          'alt_length_sum', 'ref_short', 'alt_short']


def extract(source, target, min_mapq=30, min_baseq=20, short=150):
    """Validate unique sorted fragments and accumulate exact integer statistics."""
    if not (0 <= min_mapq <= 254 and 0 <= min_baseq <= 93 and short > 0):
        raise ValueError('invalid filter threshold')
    stats = {}
    previous = ('', '')
    with open(source, newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        if next(reader, None) != HEADER:
            raise ValueError('invalid observation header')
        for row in reader:
            if len(row) != 6 or not row[0] or not row[1]:
                raise ValueError('invalid observation')
            site, fragment, allele, length, mapq, baseq = row
            key = (site, fragment)
            if key <= previous:
                raise ValueError('duplicate or unsorted fragment')
            previous = key
            length, mapq, baseq = int(length), int(mapq), int(baseq)
            if not (1 <= length <= 10000 and 0 <= mapq <= 255 and 0 <= baseq <= 93 and allele in 'RAO' and len(allele) == 1):
                raise ValueError('invalid field')
            s = stats.setdefault(site, [0] * 7)
            if mapq == 255 or mapq < min_mapq or baseq < min_baseq:
                continue
            if allele == 'R':
                s[0] += 1
                s[3] += length
                s[5] += length < short
            elif allele == 'A':
                s[1] += 1
                s[4] += length
                s[6] += length < short
            else:
                s[2] += 1
    with open(target, 'w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(OUTPUT)
        for site in sorted(stats):
            writer.writerow([site] + stats[site])


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input')
    p.add_argument('output')
    p.add_argument('min_mapq', type=int, nargs='?', default=30)
    p.add_argument('min_baseq', type=int, nargs='?', default=20)
    p.add_argument('short', type=int, nargs='?', default=150)
    a = p.parse_args()
    extract(a.input, a.output, a.min_mapq, a.min_baseq, a.short)
