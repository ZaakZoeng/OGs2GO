"""Execute the fixed demo twice and compare validated outputs."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]

def main():
    reports = []
    (ROOT / 'logs').mkdir(exist_ok=True)
    for index in [1, 2]:
        command = [sys.executable, str(ROOT / 'scripts/run_official_demo.py')]
        result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
        (ROOT / 'logs' / f'repeatability-run-{index}.stdout.log').write_text(result.stdout)
        (ROOT / 'logs' / f'repeatability-run-{index}.stderr.log').write_text(result.stderr)
        if result.returncode:
            print(result.stdout)
            print(result.stderr, file=sys.stderr)
            raise SystemExit(result.returncode)
        report = json.loads(result.stdout)
        reports.append(Path(report['workdir']))
        print(f'Run {index} passed: {report["workdir"]}', flush=True)
    subprocess.run([sys.executable, str(ROOT / 'scripts/compare_demo_runs.py'), *map(str, reports), '--output', str(reports[-1] / 'repeatability.json')], cwd=ROOT, check=True)

if __name__ == '__main__':
    main()
