"""Alleles, positions and headers in the vcf output, checked on reads simulated with known SVs.

An allele is right when writing ALT over REF at POS gives the sequence that the reads were made from."""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

import pysam

from dysgu.map_set_utils import EventResult
from dysgu.post_call import get_ref_base

READ_LEN = 150
CHROM_LEN = 60000


def rev_comp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


class Simulation:
    """A chromosome with homozygous SVs. Reads are cut from the sample and aligned from the known truth, so no aligner
    is needed. `blocks` maps the sample to the reference: (sample start, reference start, length)."""

    def __init__(self, svs, homology=0):
        rng = random.Random(1)
        ref = rng.choices("ACGT", k=CHROM_LEN)
        for pos, svtype, size in svs:
            if svtype == "DEL" and homology:  # the same bases at the start of the deletion and after its end
                ref[pos + size: pos + size + homology] = ref[pos: pos + homology]
        self.ref = "".join(ref)
        sample, self.blocks, last = [], [], 0
        for pos, svtype, size in svs + [(CHROM_LEN, None, 0)]:
            self.blocks.append((sum(map(len, sample)), last, pos - last))
            sample.append(self.ref[last:pos])
            last = pos
            if svtype == "DEL":
                last += size
            elif svtype == "INS":
                sample.append("".join(rng.choices("ACGT", k=size)))
        self.sample = "".join(sample)
        self.svs = svs
        self.rng = rng

    def align(self, start, length, spanning):
        """Alignments of sample[start: start + length] as (reference start, cigar), longest first."""
        seq = self.sample[start: start + length]
        parts = []
        for s, r, n in self.blocks:
            a, b = max(s, start), min(s + n, start + length)
            if a < b:
                parts.append([a - start, r + a - s, b - a])  # query start, reference start, length
        if spanning:
            cigar, q, r = [], 0, None
            for i, (qs, rs, n) in enumerate(parts):
                if i == 0:
                    if qs:
                        cigar.append((4, qs))
                else:
                    if qs > q:
                        cigar.append((1, qs - q))
                    if rs > r:
                        cigar.append((2, rs - r))
                cigar.append((0, n))
                q, r = qs + n, rs + n
            if q < length:
                cigar.append((4, length - q))
            return [(parts[0][1], cigar)]
        out = []
        for qs, rs, n in parts:
            while qs and rs and seq[qs - 1] == self.ref[rs - 1]:  # aligners extend through matching bases
                qs, rs, n = qs - 1, rs - 1, n + 1
            while qs + n < length and seq[qs + n] == self.ref[rs + n]:
                n += 1
            if n >= 25:
                cigar = ([(4, qs)] if qs else []) + [(0, n)] + ([(4, length - qs - n)] if qs + n < length else [])
                out.append((rs, cigar))
        return sorted(out, key=lambda x: -max(n for op, n in x[1] if op == 0))

    def write(self, path, long_reads=False, paired=True, supplementary=True):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CHROM_LEN}],
                  "RG": [{"ID": "a", "SM": "samp"}]}
        header = pysam.AlignmentHeader.from_dict(header)
        reads = []
        step = 400 if long_reads else 13
        for n, start in enumerate(range(0, len(self.sample) - 5000, step)):
            if long_reads:
                reads += self.make_reads(header, f"r{n}", [(start, 5000, 0)], True, supplementary)
                continue
            fragment = self.rng.randint(400, 500)
            ends = [(start, READ_LEN, 99), (start + fragment - READ_LEN, READ_LEN, 147)]
            reads += self.make_reads(header, f"r{n}", ends if paired else [(start, READ_LEN, 0)], False, supplementary)
        reads.sort(key=lambda r: r.reference_start)
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for r in reads:
                out.write(r)
        pysam.index(path)

    def make_reads(self, header, name, ends, spanning, supplementary):
        aligned = [(start, n, flag, self.align(start, n, spanning)) for start, n, flag in ends]
        if not all(a[3] for a in aligned):
            return []
        reads = []
        for idx, (start, n, flag, alns) in enumerate(aligned):
            mate = aligned[1 - idx][3][0] if len(aligned) == 2 else None
            strand = "-" if flag & 16 else "+"
            for k, (pos, cigar) in enumerate(alns if supplementary else alns[:1]):
                r = pysam.AlignedSegment(header)
                r.query_name = name
                r.query_sequence = self.sample[start: start + n]
                r.query_qualities = pysam.qualitystring_to_array("I" * n)
                r.flag = flag | (2048 if k else 0)
                r.reference_id, r.reference_start, r.mapping_quality, r.cigartuples = 0, pos, 60, cigar
                r.set_tag("NM", sum(x for op, x in cigar if op in (1, 2)))
                r.set_tag("AS", sum(x for op, x in cigar if op == 0))
                r.set_tag("RG", "a")
                if mate:
                    r.next_reference_id, r.next_reference_start = 0, mate[0]
                    lo = min(aligned[0][3][0][0], aligned[1][3][0][0])
                    hi = max(a[3][0][0] + sum(x for op, x in a[3][0][1] if op in (0, 2)) for a in aligned)
                    r.template_length = (hi - lo) * (-1 if flag & 16 else 1)
                others = [a for j, a in enumerate(alns) if j != k] if supplementary else []
                if others:
                    r.set_tag("SA", "".join(
                        f"chr1,{p + 1},{strand},{''.join(f'{x}{chr(77) if op == 0 else chr(83)}' for op, x in c)},60,0;"
                        for p, c in others))
                reads.append(r)
        return reads


class TestVcfOutput(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def path(self, name):
        return os.path.join(self.dir, name)

    def dysgu(self, *args):
        p = subprocess.run([sys.executable, "-c", "from dysgu.main import cli; cli()", *args], cwd=self.dir,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        self.assertEqual(p.returncode, 0, p.stderr[-2000:])
        return p.stdout

    def call(self, sim, *args, name="a", **kwargs):
        with open(self.path("ref.fa"), "w") as f:
            f.write(f">chr1\n{sim.ref}\n")
        pysam.faidx(self.path("ref.fa"))
        sim.write(self.path(f"{name}.bam"), **kwargs)
        out = self.path(f"{name}.vcf")
        self.dysgu("run", "-x", "--clean", "--drop-gaps", "False", *args, "-o", out, "ref.fa", f"wd_{name}", f"{name}.bam")
        return out

    def check_alleles(self, sim, vcf, resolved):
        """Every SV is found, and every allele with sequence is exact. `resolved` is the least number of these"""
        found, exact = set(), 0
        with pysam.VariantFile(vcf) as f:
            for r in f:
                near = [s for s in sim.svs if abs(s[0] - r.start) < 50]
                self.assertEqual(len(near), 1, str(r))
                pos, svtype, size = near[0]
                found.add(pos)
                self.assertEqual(r.ref, sim.ref[r.start: r.start + len(r.ref)], "REF does not match the reference")
                self.assertEqual(r.info["SVTYPE"], svtype)
                if r.alts[0][0] == "<":
                    continue
                self.assertEqual(r.ref[0], r.alts[0][0], "no anchor base")
                self.assertEqual(r.info["SVLEN"], size)
                self.assertEqual(r.stop, r.start + len(r.ref), "END is not the last base of REF")
                made = sim.ref[pos - 1000: r.start] + r.alts[0] + sim.ref[r.start + len(r.ref): pos + 3000]
                # the same stretch of the sample
                shift = sum((n if t == "INS" else -n) for p, t, n in sim.svs if p < pos)
                begin = pos - 1000 + shift
                self.assertEqual(made, sim.sample[begin: begin + len(made)], f"wrong allele {str(r)[:200]}")
                exact += 1
        self.assertEqual(found, {s[0] for s in sim.svs})
        self.assertGreaterEqual(exact, resolved)

    dels = [(8000, "DEL", 60), (16000, "DEL", 100), (24000, "DEL", 200), (32000, "DEL", 400), (40000, "DEL", 900)]
    mixed = [(8000, "DEL", 60), (16000, "INS", 60), (24000, "DEL", 300), (32000, "INS", 200), (40000, "DEL", 1000)]

    def test_split_reads(self):
        sim = Simulation(self.dels)
        self.check_alleles(sim, self.call(sim), 5)

    def test_split_reads_with_homology(self):
        sim = Simulation(self.dels, homology=8)
        self.check_alleles(sim, self.call(sim), 5)

    def test_clipped_reads_only(self):
        """Without supplementary alignments the clipped ends are mapped by dysgu"""
        sim = Simulation(self.dels[:4])
        self.check_alleles(sim, self.call(sim, supplementary=False), 4)

    def test_long_reads(self):
        sim = Simulation(self.mixed)
        self.check_alleles(sim, self.call(sim, "--mode", "pacbio-revio", long_reads=True), 5)

    def test_single_end(self):
        """--mode pe --paired False stopped with UnboundLocalError"""
        sim = Simulation(self.dels)
        self.check_alleles(sim, self.call(sim, "--mode", "pe", "--paired", "False", paired=False), 5)

    def test_merge_keeps_alleles(self):
        sim = Simulation(self.mixed)
        vcf = self.call(sim, "--mode", "pacbio-revio", long_reads=True)
        with open(vcf) as f, open(self.path("b.vcf"), "w") as out:
            out.write(f.read().replace("\tFORMAT\tsamp\n", "\tFORMAT\tsamp2\n"))
        self.dysgu("merge", vcf, "b.vcf", "-o", "merged.vcf")
        self.check_alleles(sim, self.path("merged.vcf"), 5)

    def test_filter_against_normal(self):
        """Stopped with 'header not available in closed files'"""
        sim = Simulation(self.dels)
        vcf = self.call(sim)
        with open(vcf) as f, open(self.path("tumour.vcf"), "w") as out:
            out.write(f.read().replace("\tFORMAT\tsamp\n", "\tFORMAT\ttumour\n"))
        reference_only = Simulation([])
        reference_only.ref = reference_only.sample = sim.ref
        reference_only.write(self.path("normal.bam"))
        for bam, kept in (("normal.bam", 5), ("a.bam", 0)):
            self.dysgu("filter", "tumour.vcf", bam, "-o", "filtered.vcf")
            with pysam.VariantFile(self.path("filtered.vcf")) as f:
                self.assertEqual(len(list(f)), kept, bam)

    def test_no_svs(self):
        """The header needs the sample column, and the file has to be read by other tools"""
        sim = Simulation([])
        for name, args, kwargs in (("pe", [], {}), ("lr", ["--mode", "pacbio-revio"], {"long_reads": True})):
            vcf = self.call(sim, *args, name=name, **kwargs)
            with pysam.VariantFile(vcf) as f:
                self.assertEqual(list(f.header.samples), ["samp"])
                self.assertEqual(len(list(f)), 0)
        self.dysgu("merge", "pe.vcf", "lr.vcf", "-o", "merged.vcf")
        self.dysgu("merge", "--wd", "wd_merge", "pe.vcf", "lr.vcf", "-o", "merged_wd.vcf")
        for name in ("merged.vcf", "merged_wd.vcf"):
            with pysam.VariantFile(self.path(name)) as f:
                self.assertEqual(len(f.header.samples), 2)
                self.assertEqual(len(list(f)), 0)

    def test_start_of_chromosome(self):
        """No base before the event, so the base after is used"""
        with open(self.path("s.fa"), "w") as f:
            f.write(">chr1\nACGTTGCAAC\n")
        pysam.faidx(self.path("s.fa"))
        for svtype, pos_b, svlen, seq, expected in (("DEL", 3, 3, None, (0, "ACGT", "T")),
                                                    ("INS", 0, 2, "gg", (0, "A", "GGA")),
                                                    ("DUP", 3, 3, None, (0, "A", "ACGA"))):
            e = EventResult()
            e.chrA = e.chrB = "chr1"
            e.posA, e.posB, e.svlen, e.svtype, e.variant_seq = 0, pos_b, svlen, svtype, seq
            e.cipos95A = e.cipos95B = 0
            with pysam.FastaFile(self.path("s.fa")) as ref:
                get_ref_base([e], ref, 50000)
            self.assertEqual((e.posA, e.ref_seq, e.variant_seq), expected)


if __name__ == "__main__":
    unittest.main()
