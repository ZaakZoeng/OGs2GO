import tempfile
from pathlib import Path
from io import StringIO
import unittest
import numpy as np
from Bio import Phylo
from ogs2go.plotting import classify,intersections,load_counts,ordered_tree,cafe_tree,parse_annotations

class PlotStatisticsTests(unittest.TestCase):
    def test_single_copy_is_strict_across_all_species(self):
        counts=np.array([[1,1,1],[1,2,1],[1,0,1],[2,0,1],[0,0,4]])
        occupancy,classes=classify(counts)
        self.assertEqual([int(v.sum()) for v in classes.values()],[1,1,1,1,1])
        self.assertEqual(sum(intersections(counts).values()),5)
        self.assertEqual(intersections(counts)[(1,0,1)],2)
        self.assertEqual(np.stack(list(classes.values())).sum(axis=0).tolist(),[1]*5)
    def test_total_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'counts.tsv';path.write_text('Orthogroup\ta\tb\tTotal\nf1\t1\t2\t4\n')
            with self.assertRaisesRegex(ValueError,'Total mismatch'):load_counts(path,['a','b'])
    def test_ordering_preserves_topology_and_lengths(self):
        tree=Phylo.read(StringIO('(c:3,(b:1,a:1):2);'),'newick')
        ordered_tree(tree,['a','b','c'])
        self.assertEqual([t.name for t in tree.get_terminals()],['a','b','c'])
        self.assertEqual([tree.distance(t) for t in tree.get_terminals()],[3,3,3])
    def test_cafe_ids_are_read_from_report_not_assumed_preorder(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'report').write_text('# IDs of nodes:(a<2>,(b<7>,c<3>)<19>)<10>\n')
            (root/'tree').write_text('(a:2,(b:1,c:1):1);')
            tree=cafe_tree(root/'report',root/'tree',['a<2>','b<7>','c<3>','<19>','<10>'])
            self.assertEqual(tree.root.clades[1].name,'<19>')
            self.assertEqual(tree.root.clades[1].branch_length,1)
            self.assertEqual([tree.distance(t) for t in tree.get_terminals()],[2,2,2])
            (root/'tree').write_text('(b:2,(a:1,c:1):1);')
            with self.assertRaisesRegex(ValueError,'topology differs'):cafe_tree(root/'report',root/'tree',['a<2>','b<7>','c<3>','<19>','<10>'])
    def test_multilabel_annotation_counts_each_protein_once_per_term(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'ann';p.write_text('#query\tGOs\tKEGG_ko\tCOG_category\tEC\tPFAMs\na__p1\tGO:1,GO:1,GO:2\tko:1,ko:1\tAB\t-\tPF1\na__p2\t-\t-\t-\t-\t-\n')
            coverage,cog,go,ko,pairs=parse_annotations(p,['a'],{'a':3})
            self.assertEqual(coverage['a']['Annotation'],2)
            self.assertEqual(coverage['a']['GO'],1)
            self.assertEqual(pairs,2)
            self.assertEqual(go['GO:1'],1)
            self.assertEqual(ko['ko:1'],1)
            self.assertEqual(dict(cog['a']),{'A':1,'B':1})
            with p.open('a') as stream:stream.write('a__p1\t-\t-\t-\t-\t-\n')
            with self.assertRaisesRegex(ValueError,'duplicate query'):parse_annotations(p,['a'],{'a':3})

if __name__=='__main__':unittest.main()
