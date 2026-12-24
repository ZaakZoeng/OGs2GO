import csv
import json
import tempfile
import unittest
from pathlib import Path
from ogs2go import Enrich4NMS
from ogs2go.core import rscript_for
from ogs2go.enrich4nms import map_proteins_to_ogs


class EnrichTests(unittest.TestCase):
    def test_protein_lookup_exact_species_and_unassigned(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'og').write_text('Orthogroup\tA\tB\no1\tA__x, A__y\tB__x\no2\tA__z\t\n')
            (root/'ids').write_text('species\tquery_id\toriginal_id\nA\tA__x\tx\nA\tA__y\ty\nA\tA__z\tz\nA\tA__u\tu\nB\tB__x\tx\n')
            rows, bg = map_proteins_to_ogs(proteins=['x','A__y','u','unknown','x'],species='A',orthogroups=root/'og',protein_ids=root/'ids')
            self.assertEqual(bg, {'o1','o2'})
            self.assertEqual(len(rows),4)
            mapped = {r['input_protein']:r for r in rows}
            self.assertEqual(mapped['x']['query_id'],'A__x')
            self.assertEqual(mapped['u']['status'],'present_unassigned')
            self.assertEqual(mapped['unknown']['status'],'not_in_species_proteome')

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        files = {
            'og': 'Orthogroup\tA\tB\no1\ta1, a2\tb1\no2\ta3\t\no3\ta4\t\no4\ta5\t\no5\t\tb2\n',
            'go': 'gene\tGO\na1\tGO:0000001\na2\tGO:0000001\na3\tGO:0000001\na4\tGO:0000002\nb1\tGO:0000002\n',
            'fg': 'og_id\no1\no2\n', 'bg': 'og_id\no1\no2\no3\no4\n',
            'obo': 'format-version: 1.2\n\n[Term]\nid: GO:0000001\nname: first\nnamespace: biological_process\n\n[Term]\nid: GO:0000002\nname: second\nnamespace: molecular_function\n'}
        for key, text in files.items():
            (self.root/key).write_text(text)
        self.params = dict(backend='python_reference',species='A', orthogroups=self.root/'og', gene_go=self.root/'go',
                           foreground_ogs=self.root/'fg', background_ogs=self.root/'bg', go_obo=self.root/'obo', min_term_size=1)

    def run_analysis(self, **kwargs):
        result = Enrich4NMS(**(self.params | kwargs), output_dir=self.root/'result')
        with Path(result['enrichment']).open() as stream:
            rows = {r['GO']: r for r in csv.DictReader(stream, delimiter='\t')}
        return result, rows

    def test_og_dedup_species_isolation_and_exact_statistics(self):
        result, rows = self.run_analysis()
        row = rows['GO:0000001']
        self.assertEqual(int(row['foreground_hits']), 2)
        self.assertEqual(int(row['background_size']), 3)
        self.assertAlmostEqual(float(row['pvalue']), 1/3)
        self.assertAlmostEqual(float(row['BH_qvalue']), 2/3)
        self.assertEqual(int(rows['GO:0000002']['foreground_hits']), 0)
        evidence = Path(result['evidence']).read_text()
        self.assertNotIn('b1', evidence)
        self.assertEqual(evidence.count('o1\tGO:0000001'), 2)

    def test_include_unannotated_changes_denominator(self):
        _, rows = self.run_analysis(unannotated_policy='include')
        self.assertEqual(int(rows['GO:0000001']['background_size']), 4)
        self.assertAlmostEqual(float(rows['GO:0000001']['pvalue']), 1/6)

    @unittest.skipUnless(rscript_for('enrichment').is_file(), 'optional clusterProfiler environment missing')
    def test_clusterprofiler_real_backend_preserves_all_og_denominators(self):
        result, rows = self.run_analysis(backend='clusterProfiler',unannotated_policy='include')
        self.assertAlmostEqual(float(rows['GO:0000001']['pvalue']),1/6)
        self.assertEqual(int(rows['GO:0000001']['foreground_size']),2)
        self.assertEqual(int(rows['GO:0000001']['background_size']),4)
        self.assertNotIn('GO:0000002',rows)  # native enricher tests target-hit terms
        self.assertEqual(json.loads(Path(result['summary']).read_text())['backend'],'clusterProfiler')

    def test_foreground_outside_background_rejected(self):
        (self.root/'fg').write_text('o5\n')
        with self.assertRaises(ValueError): self.run_analysis()

    def test_empty_foreground_valid_and_repeatable(self):
        (self.root/'fg').write_text('og_id\n')
        result, _ = self.run_analysis()
        self.assertEqual(json.loads(Path(result['summary']).read_text())['analysis_status'], 'empty_foreground')
        second = Enrich4NMS(**self.params, output_dir=self.root/'repeat')
        for key in result: self.assertEqual(Path(result[key]).read_bytes(), Path(second[key]).read_bytes())

    def test_alias_migration_and_obsolete_exclusion(self):
        with (self.root/'obo').open('a') as stream:
            stream.write('\n[Term]\nid: GO:0000003\nname: old\nis_obsolete: true\nreplaced_by: GO:0000001\n\n[Term]\nid: GO:0000004\nname: obsolete\nis_obsolete: true\n')
        with (self.root/'go').open('a') as stream:
            stream.write('a1\tGO:0000003\na3\tGO:0000004\n')
        result, _ = self.run_analysis()
        summary = json.loads(Path(result['summary']).read_text())
        self.assertEqual(summary['migrated_GO_ids'], [['GO:0000003','GO:0000001']])
        self.assertEqual(summary['invalid_GO_ids'], ['GO:0000004'])

    def test_kegg_og_counts_and_independent_background(self):
        (self.root/'links').write_text('path:ko00010\tko:K00001\npath:ko00010\tko:K00002\npath:ko00020\tko:K00003\n')
        (self.root/'names').write_text('ko00010\tFirst pathway\nko00020\tSecond pathway\n')
        (self.root/'annotations').write_text('## emapper\n#query\tKEGG_ko\na1\tko:K00001,ko:K00002\na2\tko:K00001\na3\tko:K00001\na5\tko:K00003\nb1\tko:K00003\n')
        params = self.params | dict(analyses=['GO','KEGG'], annotations=self.root/'annotations',
            kegg_links=self.root/'links', kegg_names=self.root/'names', output_dir=self.root/'multi')
        results = Enrich4NMS(**params)
        with Path(results['KEGG']['enrichment']).open() as stream:
            rows = {r['pathway_id']:r for r in csv.DictReader(stream, delimiter='\t')}
        self.assertEqual(int(rows['ko00010']['foreground_hits']), 2)
        self.assertAlmostEqual(float(rows['ko00010']['pvalue']), 1/3)
        sets = Path(results['KEGG']['sets']).read_text()
        self.assertIn('o4\t0\t1\t1\t1', sets)  # a5 has KO but no GO
        self.assertIn('o3\t0\t1\t0\t0', sets)  # a4 has GO but no KO
        single = Enrich4NMS(**(params | dict(analyses=['KEGG'], go_obo=None, output_dir=self.root/'only_kegg')))
        self.assertEqual(Path(single['KEGG']['enrichment']).read_bytes(), Path(results['KEGG']['enrichment']).read_bytes())


if __name__ == '__main__': unittest.main()
