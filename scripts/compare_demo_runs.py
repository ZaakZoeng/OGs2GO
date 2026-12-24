"""Compare completed demo runs using deterministic content and acceptance metrics."""
import argparse
import json
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=Path)
    parser.add_argument('second', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    reports = [json.loads((directory / 'report.json').read_text()) for directory in [args.first, args.second]]
    assert args.first.resolve() != args.second.resolve(), 'Use two independent runs.'
    checks = {'both_passed': all(report.get('status') == 'passed' for report in reports)}
    for key in ['versions', 'config_sha256', 'input_sha256', 'metrics', 'semantic_signatures']:
        checks[key] = key in reports[0] and key in reports[1] and reports[0][key] == reports[1][key]
    result = {'status': 'passed' if all(checks.values()) else 'failed', 'runs': [str(args.first), str(args.second)], 'checks': checks, 'metrics': reports[1].get('metrics'), 'scope': 'same inputs, versions, explicit parameters, acceptance metrics, OG memberships, CAFE input counts and annotation content; excludes CAFE stochastic p-values and tree floating-point bytes'}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2))
    print(json.dumps(result, indent=2))
    if result['status'] != 'passed':
        raise SystemExit(1)

if __name__ == '__main__':
    main()
