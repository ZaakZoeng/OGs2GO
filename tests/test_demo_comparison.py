"""The repeatability gate must reject changed content despite identical counts."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]

class DemoComparisonTests(unittest.TestCase):
    def compare(self, changed):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            left, right = base / 'left', base / 'right'
            left.mkdir()
            right.mkdir()
            report = {'status': 'passed', 'versions': {'orthofinder': '3.1.5'}, 'config_sha256': 'config', 'input_sha256': 'input', 'metrics': {'orthogroups': 599}, 'semantic_signatures': {'annotations': 'content-a'}}
            other = copy.deepcopy(report)
            if changed:
                other['semantic_signatures']['annotations'] = 'content-b'
            (left / 'report.json').write_text(json.dumps(report))
            (right / 'report.json').write_text(json.dumps(other))
            output = base / 'comparison.json'
            completed = subprocess.run([sys.executable, str(ROOT / 'scripts/compare_demo_runs.py'), str(left), str(right), '--output', str(output)], capture_output=True, text=True)
            return completed.returncode, json.loads(output.read_text())

    def test_identical_deterministic_content_passes(self):
        code, result = self.compare(False)
        self.assertEqual(code, 0)
        self.assertEqual(result['status'], 'passed')

    def test_changed_annotations_fail_even_with_same_counts(self):
        code, result = self.compare(True)
        self.assertNotEqual(code, 0)
        self.assertFalse(result['checks']['semantic_signatures'])

if __name__ == '__main__':
    unittest.main()
