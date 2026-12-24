import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from ogs2go.core import Context, sha256
from ogs2go import tools

spec=importlib.util.spec_from_file_location('basal_validation',Path(__file__).resolve().parents[1]/'scripts/run_basal_validation.py')
basal=importlib.util.module_from_spec(spec)
spec.loader.exec_module(basal)

class BasalValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.root=Path(self.temp.name)
    def tearDown(self):
        self.temp.cleanup()
    def fixture(self):
        source=self.root/'source'; source.mkdir()
        species=['Dare','Neve','Clhe','Auco','TrH1','TrH2','HoH13','ClH23','Spla']
        manifest=[]
        for name in species:
            path=source/(name+'.protein.fasta')
            path.write_text('>shared_id\nMA.K\n>other\nMVVV\n')
            manifest.append(dict(name=path.name,bytes=path.stat().st_size,sha256=sha256(path),proteins=2))
        m=self.root/'manifest.json'; m.write_text(json.dumps(manifest))
        return dict(source=str(source),manifest=str(m),species_order=species,smoke_proteins_per_species=1,cafe=dict(limitation='synthetic test only'))
    def test_working_copy_preserves_length_and_disambiguates_species(self):
        config=self.fixture()
        work=self.root/'work'; work.mkdir()
        audit=basal.prepare(config,work,'full')
        with (work/'inputs/proteins.faa').open() as stream:
            records=list(basal.SeqIO.parse(stream,'fasta'))
        self.assertEqual(len({r.id for r in records}),18)
        self.assertEqual(str(next(r.seq for r in records if r.id=='Auco__shared_id')),'MAXK')
        self.assertIn('MA.K',(Path(config['source'])/'Auco.protein.fasta').read_text())
        self.assertEqual(audit[0]['normalization'],[dict(original_id='shared_id',dot_to_X=1)])
        _,tree=tools.tree_input(Context(work),work/'inputs/CAFE_SYNTHETIC_TEST_ONLY.nwk',True)
        self.assertEqual(len(tree.get_terminals()),9)
        basal.verify_frozen(work,config)
        with (work/'inputs/proteins.faa').open('a') as stream: stream.write('>extra\nMA\n')
        with self.assertRaisesRegex(ValueError,'Prepared input changed'):
            basal.verify_frozen(work,config)
    def test_changed_source_is_rejected_before_analysis(self):
        config=self.fixture()
        (Path(config['source'])/'Auco.protein.fasta').write_text('>different\nMA\n')
        work=self.root/'work'; work.mkdir()
        with self.assertRaisesRegex(ValueError,'checksum mismatch'):
            basal.prepare(config,work,'smoke')
    def test_artificial_units_cannot_enter_research_cafe(self):
        tree=self.root/'tree.nwk'; tree.write_text('(a:1,b:1);')
        provenance=self.root/'provenance.json'
        provenance.write_text(json.dumps(dict(scope='research',time_unit='artificial_units',time_tree_sha256=sha256(tree),calibrations=[dict(kind='empirical',source='citation')])) )
        with self.assertRaisesRegex(ValueError,'real-time units'):
            tools.evolution(Context(self.root),'not-needed',tree,provenance,'research')
    def test_cafe_duplicate_or_wrong_family_ids_are_rejected(self):
        tree=self.root/'tree.nwk'; tree.write_text('(a:1,b:1);')
        provenance=self.root/'provenance.json'
        provenance.write_text(json.dumps(dict(scope='demo',time_unit='artificial_units',time_tree_sha256=sha256(tree),calibrations=[dict(kind='synthetic',source='test')])) )
        counts=self.root/'counts.tsv'
        counts.write_text('Orthogroup\ta\tb\tTotal\nf1\t1\t1\t2\nf2\t2\t1\t3\n')
        ctx=Context(self.root)
        def fake_command(argv):
            out=self.root/'cafe'; out.mkdir()
            (out/'Base_family_results.txt').write_text('#FamilyID\tpvalue\nf1\t0.5\nf1\t0.5\n')
        with patch.object(ctx,'command',side_effect=fake_command):
            with self.assertRaisesRegex(RuntimeError,'Invalid CAFE'):
                tools.evolution(ctx,counts,tree,provenance,'demo')
    def test_concurrent_resume_is_rejected(self):
        with basal.acquire_lock(self.root):
            with self.assertRaisesRegex(ValueError,'still active'):
                basal.acquire_lock(self.root)
        with basal.acquire_lock(self.root): pass
    def test_resume_rejects_modified_completed_artifact(self):
        folder=self.root/'replicate-1'; folder.mkdir()
        artifact=self.root/'result.tsv'; artifact.write_text('original')
        (folder/'annotation.json').write_text(json.dumps(dict(params={},status='passed',artifacts=dict(annotations=str(artifact)),input_sha256={},output_sha256={str(artifact):sha256(artifact)})))
        artifact.write_text('changed')
        with self.assertRaisesRegex(ValueError,'Completed output changed'):
            basal.stage(self.root,1,'annotation','annotation.eggnog',{},dict(timeout_seconds=1))

if __name__=='__main__': unittest.main()
