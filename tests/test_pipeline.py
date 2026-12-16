"""Behavioral checks: hand-calculated features, malformed input, BAM semantics, regression gates."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'python'))
from reference import extract, HEADER, OUTPUT
from compare import compare
from simulate import simulate
from bam_to_observations import convert
import pysam

BIN = ROOT/'target/release/cfguard'


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.p = Path(self.tmp.name)

    def write(self, rows):
        p = self.p/'input.tsv'
        with p.open('w', newline='') as h:
            w = csv.writer(h, delimiter='\t', lineterminator='\n')
            w.writerow(HEADER)
            w.writerows(rows)
        return p

    def rust(self, source, output=None):
        return subprocess.run([str(BIN),str(source),str(output or self.p/'rust.tsv'),'30','20','150'],capture_output=True)

    def test_hand_calculated_features_and_boundary_filters(self):
        src = self.write([['s','a','R',149,30,20],['s','b','A',150,60,35],
                          ['s','c','A',100,29,35],['s','d','O',160,60,35],
                          ['s','e','A',120,255,35],['s','f','R',130,60,19]])
        extract(src, self.p/'python.tsv')
        self.assertEqual(self.rust(src).returncode,0)
        expected = '\t'.join(OUTPUT)+'\ns\t1\t1\t1\t149\t150\t1\t0\n'
        self.assertEqual((self.p/'python.tsv').read_text(),expected)
        self.assertEqual((self.p/'rust.tsv').read_text(),expected)

    def test_malformed_duplicate_and_unsorted_input_fail(self):
        for rows in ([['s','a','R',0,60,35]], [['s','a','Z',150,60,35]],
                     [['s','a','R',150,60,94]], [['s','a','R',150,256,35]],
                     [['s','a','R',150,60,35]]*2,
                     [['z','a','R',150,60,35],['a','a','R',150,60,35]]):
            src = self.write(rows)
            with self.assertRaises(ValueError):
                extract(src,self.p/'python.tsv')
            self.assertNotEqual(self.rust(src).returncode,0)

    def test_header_only_and_filtered_sites(self):
        for rows in ([],[['s','a','R',150,0,35]]):
            src = self.write(rows)
            extract(src,self.p/'python.tsv')
            self.assertEqual(self.rust(src).returncode,0)
            self.assertTrue(compare(self.p/'python.tsv',self.p/'rust.tsv')['passed'])

    def test_seeded_mixtures_match_generator_oracle(self):
        for seed in (1,1729,923):
            simulate(self.p,loci=8,depth=100,seed=seed)
            src = self.p/'observations.tsv'
            extract(src,self.p/'python.tsv')
            self.assertEqual(self.rust(src).returncode,0)
            for engine in ('python','rust'):
                self.assertTrue(compare(self.p/'oracle.tsv',self.p/f'{engine}.tsv')['passed'])

    def test_nondefault_thresholds_agree(self):
        src=self.write([['s','a','R',149,20,10],['s','b','A',150,60,35]])
        extract(src,self.p/'python.tsv',20,10,151)
        result=subprocess.run([str(BIN),str(src),str(self.p/'rust.tsv'),'20','10','151'])
        self.assertEqual(result.returncode,0)
        self.assertTrue(compare(self.p/'python.tsv',self.p/'rust.tsv')['passed'])

    def test_regression_gate_rejects_changed_and_missing_sites(self):
        a=self.p/'a.tsv'; b=self.p/'b.tsv'
        a.write_text('\t'.join(OUTPUT)+'\ns\t1\t1\t0\t150\t150\t0\t0\n')
        for payload in (a.read_text().replace('s\t1\t1','s\t1\t2'),'\t'.join(OUTPUT)+'\n'):
            b.write_text(payload)
            self.assertFalse(compare(a,b)['passed'])
            result=subprocess.run([sys.executable,str(ROOT/'python/compare.py'),str(a),str(b)],capture_output=True)
            self.assertEqual(result.returncode,1)

    def make_bam(self):
        raw=self.p/'raw.bam'; bam=self.p/'input.bam'
        header={'HD':{'VN':'1.6'},'SQ':[{'SN':'chr1','LN':1000}]}
        with pysam.AlignmentFile(raw,'wb',header=header) as out:
            # Both mates overlap position 101. Cases are independent templates.
            for name,bases,extra,cigar in [('agree',('G','G'),0,[(0,20)]),
                                         ('conflict',('A','G'),0,[(0,20)]),
                                         ('duplicate',('G','G'),1024,[(0,20)]),
                                         ('secondary',('G','G'),256,[(0,20)]),
                                         ('supplementary',('G','G'),2048,[(0,20)]),
                                         ('clipped',('A','A'),0,[(4,2),(0,18)]),
                                         ('deletion',('A','A'),0,[(0,5),(2,1),(0,15)]),
                                         ('refskip',('A','A'),0,[(0,5),(3,1),(0,15)])]:
                for mate,base in enumerate(bases):
                    read=pysam.AlignedSegment()
                    read.query_name=name
                    read.flag=(99 if mate==0 else 147)|extra
                    read.reference_id=0; read.reference_start=95
                    read.mapping_quality=60
                    read.cigartuples=cigar
                    read.query_sequence=base*20
                    read.query_qualities=pysam.qualitystring_to_array('D'*20)
                    read.next_reference_id=0; read.next_reference_start=95
                    read.template_length=150 if mate==0 else -150
                    out.write(read)
        pysam.sort('-o',str(bam),str(raw)); pysam.index(str(bam))
        return bam

    def test_bam_overlaps_conflicts_flags_and_cigar(self):
        bam=self.make_bam()
        candidates=self.p/'sites.tsv'
        candidates.write_text('site\tchrom\tpos\tref\talt\ns\tchr1\t101\tA\tG\n')
        out=self.p/'obs.tsv'
        convert(str(bam),str(candidates),str(out))
        with out.open() as h:
            rows=list(csv.DictReader(h,delimiter='\t'))
        self.assertEqual([(r['fragment'],r['allele']) for r in rows],[(':agree','A'),(':clipped','R')])
        extract(out,self.p/'python.tsv')
        self.assertEqual(self.rust(out).returncode,0)
        self.assertTrue(compare(self.p/'python.tsv',self.p/'rust.tsv')['passed'])


if __name__ == '__main__':
    unittest.main()
