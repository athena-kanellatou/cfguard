"""Seeded toy cfDNA mixtures; not an assay model or clinical validation cohort."""
import argparse
import csv
import json
from pathlib import Path
import random
from reference import HEADER, OUTPUT


def simulate(outdir, loci=40, depth=500, seed=1729):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    manifest = []
    with (out / 'observations.tsv').open('w', newline='') as h, (out / 'oracle.tsv').open('w', newline='') as t:
        w, truth = (csv.writer(f, delimiter='\t', lineterminator='\n') for f in (h, t))
        w.writerow(HEADER)
        truth.writerow(OUTPUT)
        for fi, ff in enumerate([0.04, 0.08, 0.12, 0.20]):
            for i in range(loci):
                kind = ['paternal_het', 'maternal_only', 'shared_het', 'reference'][i % 4]
                site = f'ff{fi}_site{i:05d}'
                manifest.append({'site': site, 'fetal_fraction': ff, 'scenario': kind})
                counts = [0] * 7
                for j in range(depth):
                    fetal = rng.random() < ff
                    p_alt = {'paternal_het': 0.5 if fetal else 0,
                             'maternal_only': 0 if fetal else 0.5,
                             'shared_het': 0.5, 'reference': 0}[kind]
                    allele = 'A' if rng.random() < p_alt else 'R'
                    if rng.random() < 0.002:
                        allele = 'O'
                    length = max(60, min(250, round(rng.gauss(143 if fetal else 166, 15))))
                    mapq = 10 if rng.random() < 0.02 else 60
                    baseq = 10 if rng.random() < 0.02 else 35
                    w.writerow([site, f'fragment{j:08d}', allele, length, mapq, baseq])
                    # Generator-side oracle uses explicit contribution vectors rather than extraction.
                    if mapq >= 30 and baseq >= 20:
                        contribution = {'R': [1,0,0,length,0,int(length<150),0],
                                        'A': [0,1,0,0,length,0,int(length<150)],
                                        'O': [0,0,1,0,0,0,0]}[allele]
                        counts = [a+b for a,b in zip(counts, contribution)]
                truth.writerow([site] + counts)
    (out / 'manifest.json').write_text(json.dumps({'seed': seed, 'depth': depth, 'sites': manifest}, indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('outdir')
    p.add_argument('--loci', type=int, default=40)
    p.add_argument('--depth', type=int, default=500)
    p.add_argument('--seed', type=int, default=1729)
    a = p.parse_args()
    if a.loci <= 0 or a.depth <= 0:
        p.error('loci and depth must be positive')
    simulate(a.outdir, a.loci, a.depth, a.seed)
