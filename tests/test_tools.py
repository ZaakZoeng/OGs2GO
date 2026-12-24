import json
from pathlib import Path
import tempfile
import unittest
from ogs2go import tools
from ogs2go.core import Context, execute, plan

class ToolsTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
    def tearDown(self):
        self.temp.cleanup()
    def file(self,name,text):
        path=self.root/name
        path.write_text(text)
        return str(path)
    def test_rejects_forward_reference_and_unknown_parameter(self):
        with self.assertRaisesRegex(ValueError,'forward'):
            plan({'steps':[{'id':'x','tool':'orthology.distribution','params':{'counts':{'$ref':'later.counts'}}}]})
        with self.assertRaisesRegex(ValueError,'unknown'):
            plan({'steps':[{'id':'x','tool':'orthology.infer','params':{'proteomes':'data','shell':'bad'}}]})
    def test_all_steps_are_validated_before_execution(self):
        job={'steps':[{'id':'a','tool':'orthology.distribution','params':{'counts':'missing'}},{'id':'b','tool':'unknown','params':{}}]}
        with self.assertRaises(ValueError):
            execute(job,self.root/'runs')
        self.assertFalse((self.root/'runs').exists())
    def test_failed_run_is_recorded_without_overwrite(self):
        job={'steps':[{'id':'a','tool':'orthology.distribution','params':{'counts':'missing-file.tsv'}}]}
        first=execute(job,self.root/'runs')
        second=execute(job,self.root/'runs')
        self.assertEqual(first['status'],'failed')
        self.assertNotEqual(first['workdir'],second['workdir'])
        self.assertTrue((Path(first['workdir'])/'a/report.json').exists())
    def test_agent_recipe_compiles_registered_dependencies(self):
        from ogs2go.agent import compile_request
        job=compile_request({'intent':'compare_species','inputs':{'proteomes':'demo'}})
        self.assertEqual(plan(job)[1]['depends_on'],['orthology'])
        with self.assertRaisesRegex(ValueError,'unknown'):
            compile_request({'intent':'compare_species','inputs':{'proteomes':'demo','command':'bad'}})
    def test_rejects_nonfinite_job_before_creating_run(self):
        with self.assertRaises(ValueError):
            execute({'steps':[{'id':'a','tool':'orthology.infer','params':{'proteomes':'demo','threads':float('nan')}}]},self.root/'runs')
        self.assertFalse((self.root/'runs').exists())
    def test_tree_provenance_hash_is_enforced(self):
        tree=self.file('tree','((a:1,b:1):1,c:2);')
        provenance=self.file('provenance',json.dumps({'scope':'research','time_unit':'Ma','time_tree_sha256':'wrong'}))
        with self.assertRaisesRegex(ValueError,'SHA256'):
            tools.evolution(Context(self.root),'unused.tsv',tree,provenance,'research')
    def test_bh_known_values(self):
        self.assertEqual(tools.bh([0.01,0.04,0.03,1]),[0.04,0.05333333333333334,0.05333333333333334,1.0])
    def test_enrichment_known_hypergeometric_and_all_term_correction(self):
        foreground=self.file('fg','a\nb\n')
        background=self.file('bg','a\nb\nc\nd\n')
        mapping=self.file('go','gene\tGO\na\tGO:0000001\nb\tGO:0000001\nc\tGO:0000002\nd\tGO:0000002\n')
        result=tools.enrichment(Context(self.root),foreground,background,mapping)
        _,rows=tools.read_table(result['enrichment'])
        self.assertAlmostEqual(float(rows[0]['pvalue']),1/6)
        self.assertAlmostEqual(float(rows[0]['BH_qvalue']),1/3)
        self.assertEqual(len(rows),2)  # zero-hit terms must stay in the testing universe
    def test_background_mismatch_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'subset'):
            tools.enrichment(Context(self.root),self.file('fg','x\n'),self.file('bg','y\n'),self.file('go','gene\tGO\n'))
    def test_global_pvalue_not_claimed_branch_significance(self):
        changes=self.file('changes','FamilyID\tA<1>\nf1\t2\nf2\t-1\n')
        results=self.file('results','#FamilyID\tpvalue\nf1\t0.001\nf2\t0.9\n')
        ctx=Context(self.root)
        result=tools.select(ctx,changes,results,'A<1>','expansion')
        _,rows=tools.read_table(result['families'])
        self.assertEqual([r['Orthogroup'] for r in rows],['f1'])
        self.assertIn('NOT branch-specific',ctx.metrics['interpretation'])
    def test_synthetic_calibration_rejected_for_research(self):
        tree=self.file('tree','((a:0.1,b:0.1):0.1,c:0.2);')
        calibration=self.file('cal',json.dumps({'time_unit':'Ma','calibrations':[{'taxa':['a','b','c'],'age_min':2,'age_max':2,'source':'fixture','kind':'synthetic'}]}))
        with self.assertRaisesRegex(ValueError,'synthetic'):
            tools.date(Context(self.root),tree,calibration,'research','substitutions_per_site')

if __name__=='__main__':
    unittest.main()
