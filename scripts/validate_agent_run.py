"""Audit an existing prototype run without rerunning expensive tools."""
import argparse
import json
from pathlib import Path
from datetime import datetime, timezone
from ogs2go.core import sha256, dump
ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('report',type=Path)
parser.add_argument('--full-database-report',type=Path)
args=parser.parse_args()
report=json.loads(args.report.read_text())
steps={s['id']:s for s in report['steps']}
checks={
    'all_eight_tools_passed':report['status']=='passed' and len(steps)==8 and all(s['status']=='passed' for s in steps.values()),
    'orthogroups_599':steps['orthology']['metrics']['orthogroups']==599,
    'shared_274_single_copy_250':steps['distribution']['metrics']['shared_by_all']==274 and steps['distribution']['metrics']['single_copy_all_species']==250,
    'chronos_converged_ultrametric':steps['dating']['metrics']['convergence'] and steps['dating']['metrics']['ultrametric'],
    'demo_scope':steps['dating']['params']['scope']=='demo' and steps['evolution']['params']['scope']=='demo',
    'cafe_388_families':steps['evolution']['metrics']['kept_families']==388,
    'source_hashes_match':all(sha256(ROOT/'src/ogs2go'/name)==digest for name,digest in report['source_sha256'].items()),
    'artifact_hashes_match':all(sha256(s['artifacts'][key])==digest for s in steps.values() for key,digest in s['artifact_sha256'].items()),
}
evidence=dict(status='passed' if all(checks.values()) else 'failed',validated_at=datetime.now(timezone.utc).isoformat(),report=str(args.report.resolve()),report_sha256=sha256(args.report),checks=checks,metrics={key:s['metrics'] for key,s in steps.items()},source_sha256=report['source_sha256'],limitations=['Artificial branch lengths and calibration ages: integration only','Small eggNOG fixture has no mapped foreground GO; no biological enrichment conclusion','Structured deterministic planner; no language model service configured'])
if args.full_database_report:
    full=json.loads(args.full_database_report.read_text())
    if full['status']!='passed':
        raise ValueError('Full database adapter run has not passed')
    evidence['full_database_adapter']=dict(report=str(args.full_database_report.resolve()),report_sha256=sha256(args.full_database_report),metrics={s['id']:s['metrics'] for s in full['steps']},status='passed',interpretation='Real annotation database on demo proteins; foreground still comes from artificial dating test')
dump(ROOT/'docs/validation/agent-prototype.json',evidence)
print(json.dumps({'status':evidence['status'],'checks':checks},indent=2))
raise SystemExit(0 if evidence['status']=='passed' else 1)
