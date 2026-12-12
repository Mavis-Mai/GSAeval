"""Regression tests for the public CSQ tools and shared algorithms."""
import csv
import itertools
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"script"))
import CSQ2batch as batch
import CSQ2batchv2 as backend
from csq_inputs import build_library, models, protein, reverse_complement, translated
from csq_calculation import calc_csq
from csq_homology import HIT_COLUMNS, choose, read_table
from csq_pairs import csq_calculation2db
from csq_sites import summarize_sites
from csq_assessment import species_weights, weighted_stats
from dtw_match import find_unique_top_matches, phase_matrix
from loaddata import load_junction_data


def record(sizes, dna=None, motifs=("GT", "AG"), phase=0):
    blocks, parts = [], []
    if dna is None:
        dna = "ATG"*sum(sizes)
    pos = 0
    for i, length in enumerate(sizes):
        blocks.append([(phase-pos) % 3, length, motifs[1] if i else ".",
                       motifs[0] if i < len(sizes)-1 else "."])
        parts.append(dna[pos:pos+length])
        pos += length
    return {"cds": blocks, "cds_count": len(blocks), "cds_len": pos, "seq": parts}


class ScoreTest(unittest.TestCase):
    def test_top_paths(self):
        for n, m in itertools.product(range(1, 5), repeat=2):
            cost = np.random.default_rng(10*n+m).uniform(0, 3, size=(n,m))
            def value(path):
                return n+m-2*len(path) + sum(cost[i,j] for i,j in path)
            expected = []
            for k in range(min(n, m)+1):
                for x in itertools.combinations(range(n), k):
                    for y in itertools.combinations(range(m), k):
                        expected.append(value(list(zip(x,y))))
            actual = find_unique_top_matches(cost, top_k=6)
            self.assertEqual(len(set(map(tuple, actual))), len(actual))
            np.testing.assert_allclose(list(map(value, actual)), sorted(expected)[:6])
            self.assertEqual(find_unique_top_matches(cost, top_k=1), actual[:1])
        self.assertTrue(np.isinf(phase_matrix([0], [0,0], window=0)[0,1]))

    def test_intron_sites(self):
        x = record([60,60])
        for motifs, expected in [(("GT","AG"),1.), (("GC","AG"),.5), (("GC","AC"),0.)]:
            y = record([60,60], motifs=motifs)
            s = calc_csq(x,y,"plant","1.2")
            self.assertEqual(s["Intron_site_score"], expected)
            self.assertEqual(s["Legacy_Intron_site_score"], (expected+1)/2)
        unknown = record([60,60], motifs=("NN","."))
        self.assertEqual(calc_csq(unknown, unknown, "plant", "1.2")["Intron_site_score"], 0.)

    def test_symmetric(self):
        for size in ([42,50], [12,23,15,67], [72,11,16,72,15,84,27,22]):
            x, y = record([33,78,59]), record(size)
            for version in ("1.1","1.2","2.0"):
                a = calc_csq(x,y,"animal",version)
                b = calc_csq(y,x,"animal",version)
                for key in ("CSQ","Phase_match_score","Intron_site_score","Intron_position_score"):
                    self.assertEqual(a.get(key), b.get(key))

    def test_shifts(self):
        for shift in (1,2,3,6,9,30,-1,-2,-3,-6,-9,-30):
            sites = []
            a, b = record([90,90]), record([90+shift,90-shift])
            result = calc_csq(a,b,"plant","2.0",sites)
            self.assertEqual(result["Abnormal_sites"],1)
            self.assertEqual(sites[0]["Shift_nt"],shift)
            self.assertEqual(sites[0]["B_codon_phase"],shift%3)
            self.assertEqual(result["Intron_position_score"],0.)
        n = record([90,90], "N"*180)
        unknown = calc_csq(n,n,"plant","2.0")
        self.assertIsNone(unknown["Intron_position_score"])
        self.assertEqual(unknown["Callable_fraction"],0)

    def test_protein(self):
        self.assertEqual(reverse_complement("aCgTrySwkmbdhvn"),"NBDHVKMWSRYACGT")
        self.assertEqual(translated("AATGAAATGATAAGG",1),"MKX")
        self.assertEqual(protein(record([4,6],"AATGAAATAA",phase=1)), "MK")

    def test_homology(self):
        a = pd.DataFrame([["q","x",100,0,90,90,90], ["q","y",100,0,90,90,90],
                          ["q","z",99,0,80,90,90]], columns=HIT_COLUMNS)
        b = pd.DataFrame([["z","q",99,0,80,90,90]], columns=HIT_COLUMNS)
        refs = {"x":{"genes":["g"]}, "y":{"genes":["g"]}}
        c = choose(a,b,refs,"candidates")
        self.assertEqual(list(c[c.Selected].Gene_R),["z"])
        self.assertEqual(c.Isoform_duplicate.sum(),1)
        self.assertFalse(c.Ambiguous.any())
        self.assertTrue(choose(a,b,{},"forward").Ambiguous.all())
        self.assertFalse(choose(a,b,refs,"reciprocal").Selected.any())

    def test_grading(self):
        s = pd.DataFrame({"01":[.98,1,np.nan,np.nan,np.nan],
                          "02":[.98,np.nan,.98,np.nan,np.nan],
                          "03":[.9]*5}, index=["X a","X b","Y c","Z d","W e"])
        thresholds, _, near, far = batch.calculate_assessment_thresholds(s,None,"plant",None,"t")
        df = batch.classify_genes(s,None,SimpleNamespace(),thresholds,near,far,
                                  {"01":("a","b"), "02":"c","03":"d"})
        self.assertEqual(list(df.Rule_A), ["Good","Good","Good","Check"])
        self.assertEqual(list(df.Rule_B), ["NA","NA","NA","Check"])
        self.assertEqual(list(df.Rule_C), ["NA","NA","Good","Check"])
        self.assertTrue(df.Gene_phylogenetic_label.eq("NA").all())
        df = batch.classify_genes(s,None,SimpleNamespace(),thresholds,["X a"],["Z d"])
        self.assertEqual(list(df.Gene_phylogenetic_label), ["NA","NA","consistent"])
        q, _, _ = weighted_stats(s.to_numpy(), np.ones(5))
        np.testing.assert_allclose(q,s.quantile(.75))

    def test_locus(self):
        table = pd.DataFrame({"GeneID":["a","a","b","b","c","c"],
                              "Gene_label":["Check","NA","Good","Check","Check","Check"],
                              "CSQ-Q3":[.94,.6,.91,.93,.8,.9]})
        out = batch.summarize_gene_loci(table)
        self.assertEqual(list(out.label),["NA","Good","Check"])
        self.assertEqual(list(out["CSQ-Q3"]),[.6,.91,.9])


class FilesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.p = Path(tmp.name)
        self.fa = self.p/"seq.fa"
        self.gff = self.p/"x.gff"
        self.fa.write_text(">chr\nTTAGGTTTCATT\n")
        self.gff.write_text("chr\t.\tgene\t1\t12\t.\t-\t.\tID=g\n"
                            "chr\t.\tmRNA\t1\t12\t.\t-\t.\tID=01;Parent=g\n"
                            "chr\t.\tmRNA\t1\t12\t.\t-\t.\tID=02;Parent=g\n"
                            "chr\t.\tCDS\t1\t3\t.\t-\t0\tParent=01,02\n"
                            "chr\t.\tCDS\t7\t12\t.\t-\t1\tParent=01,02\n")
        self.lib = self.p/"built.tsv"
        self.pairs = self.p/"pairs.tsv"
        self.pairs.write_text("GeneA\tGeneB\n01\t02\n")

    def test_gff(self):
        self.fa.write_text(self.fa.read_text().lower())
        build_library(self.fa,self.gff,"CDS",self.lib)
        data = load_junction_data(self.lib)
        self.assertEqual(list(data),["01","02"])
        self.assertEqual([b[0] for b in data["01"]["cds"]],[1,1])
        self.assertEqual(data["01"]["seq"],["AATGAA","TAA"])
        self.assertTrue(all("phase_recalculated" in r["Reason"] for r in models(self.lib)))
        self.assertEqual(tuple(read_table(self.pairs).iloc[0]),("01","02"))

    def test_gtf_and_exons(self):
        self.gff.write_text("".join(f'chr\t.\t{kind}\t{start}\t{end}\t.\t+\t.\tgene_id "g"; transcript_id "t";\n'
                                  for kind,start,end in (("CDS",2,4),("CDS",8,10),
                                                         ("exon",1,4),("exon",8,12))))
        build_library(self.fa,self.gff,"exon",self.lib)
        data = load_junction_data(self.lib)
        self.assertEqual(data["t"]["genes"],["g"])
        self.assertEqual(protein(data["t"]),translated("TAGTCA"))
        self.assertIn("first_phase_fallback_zero",next(models(self.lib))["Reason"])

    def test_invalid(self):
        self.gff.write_text(self.gff.read_text().replace("7\t12", "3\t12"))
        build_library(self.fa,self.gff,"CDS",self.lib)
        self.assertTrue(all(x["Status"] == "Invalid_structure" for x in models(self.lib)))
        self.assertEqual(load_junction_data(self.lib),{})
        self.lib.write_text("x\t2\t5\t(0,1,.,GT)|(0,2,AG,.)\tT|AA\n")
        with self.assertRaisesRegex(ValueError,"inconsistent"):
            load_junction_data(self.lib)

    def test_tree(self):
        t = self.p/"tree.nwk"
        t.write_text("((X_a:1,X_b:1):4,Y_c:2);")
        np.testing.assert_allclose(species_weights(["X a","X b","Y c"],t),[3,3,2])
        with self.assertRaises(ValueError):
            species_weights(["Missing"],t)

    def test_site_aggregation(self):
        x, y = record([60,60]), record([63,57])
        pairs = pd.DataFrame([["a","x"],["a","y"]])
        csq_calculation2db({"a":x},{"x":x,"y":y},pairs,self.p/"pair","plant","2.0")
        summarize_sites([("ref",self.p/"pair.sites.tsv")], self.p/"summary")
        with (self.p/"summary").open() as f:
            result = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual((result["Support"],result["Conflict"],result["Uncallable"]),("0","0","1"))

    def test_duplicate_locus(self):
        self.gff.write_text(self.gff.read_text()+"chr\t.\tgene\t1\t12\t.\t-\t.\tID=g\n")
        build_library(self.fa,self.gff,"CDS",self.lib)
        self.assertEqual(len(load_junction_data(self.lib)),2)
        self.gff.write_text(self.gff.read_text()+"chr\t.\tgene\t1\t11\t.\t-\t.\tID=g\n")
        build_library(self.fa,self.gff,"CDS",self.lib)
        self.assertEqual(len(load_junction_data(self.lib)),0)

    def test_manual_order(self):
        path = self.p/"outputs"
        path.write_text("GeneA\tGeneB\tCSQ\tAlgorithm_version\n01\t02\t0.1\t1.1\n01\t03\t1\t1.1\n")
        score, mapping = batch.load_pair_result(path,"species","1.1")
        self.assertEqual((score["01"],mapping["01"]),(.1,"02"))

    def test_cache(self):
        args = SimpleNamespace(target_gtf=self.gff,target_fasta=self.fa,target_name="test",
                               type="CDS",weight_type="plant",threads=1,reuse=True)
        row = SimpleNamespace(species="other",gtf=self.gff,fasta=self.fa,lib="",genepairs=self.pairs)
        d = self.p/"pairwise"/"other"
        path = backend.run_pairwise(row,args,d)
        with patch.object(backend,"csq_calculation2db",wraps=csq_calculation2db) as score:
            backend.run_pairwise(row,args,d)
            score.assert_not_called()
            path.write_text("corrupt\n")
            backend.run_pairwise(row,args,d)
            self.assertEqual(score.call_count,1)
            self.pairs.write_text("02\t01\n")
            backend.run_pairwise(row,args,d)
            self.assertEqual(score.call_count,2)
            args.algorithm_version = "1.2"
            backend.run_pairwise(row,args,d)
            self.assertEqual(score.call_count,3)
            self.fa.write_text(">chr\nTTAGGTTTCATC\n")
            backend.run_pairwise(row,args,d)
            self.assertEqual(score.call_count,4)
        with self.assertRaises(ValueError):
            batch.load_pair_result(path,"other","1.1")

    def test_zero_batch(self):
        self.pairs.write_text("00\tmissing\n")
        manifest = self.p/"m.tsv"
        manifest.write_text("species\tfasta\tgtf\tgenepairs\nref\tseq.fa\tx.gff\tpairs.tsv\n")
        out = self.p/"out"
        out.mkdir()
        (out/"species_consensus.nwk").write_text("stale")
        with patch.object(batch,"plot_locus_outputs"):
            backend.main(["-f",str(self.fa),"-g",str(self.gff),"-w","plant","-m",str(manifest),"-o",str(out)])
        self.assertFalse((out/"species_consensus.nwk").exists())
        self.assertTrue(pd.read_csv(out/"gene_assessment.tsv",sep="\t").empty)
        self.assertIn("No_hit",(out/"gene_locus_classify.tsv").read_text())
        self.assertEqual(len((out/"species_groups.tsv").read_text().splitlines()),1)


if __name__ == "__main__":
    unittest.main()
