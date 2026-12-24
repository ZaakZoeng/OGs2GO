"""Command-line API used by humans and agent clients."""
import argparse
import json
from pathlib import Path
import shutil
import sys
from . import __version__, tools
from .agent import compile_request
from .core import REGISTRY, execute, plan, versions, rscript_for
from . import enrich4nms  # Register the single-species OG enrichment adapter.


def main():
    parser = argparse.ArgumentParser(description='OGs2GO registered tools and reproducible workflows')
    parser.add_argument('--version',action='version',version=__version__)
    commands = parser.add_subparsers(dest='action',required=True)
    web = commands.add_parser('web',help='Launch local comparative genomics workbench')
    web.add_argument('--port',type=int,default=8765)
    commands.add_parser('tools',help='List tool contracts as JSON')
    commands.add_parser('doctor',help='Probe executable paths and installed package versions')
    for name in ['plan','workflow']:
        sub = commands.add_parser(name)
        sub.add_argument('job',type=Path)
        if name=='workflow':
            sub.add_argument('--runs',type=Path,default=Path('runs'))
    agent = commands.add_parser('agent',help='Compile a structured task request; execute only with --execute')
    agent.add_argument('request',type=Path)
    agent.add_argument('--execute',action='store_true')
    agent.add_argument('--runs',type=Path,default=Path('runs'))
    sub = commands.add_parser('run')
    sub.add_argument('tool',choices=sorted(REGISTRY))
    sub.add_argument('--params',type=Path,required=True)
    sub.add_argument('--runs',type=Path,default=Path('runs'))
    args = parser.parse_args()
    try:
        if args.action=='web':
            from .web import serve
            serve(args.port)
            return 0
        if args.action=='tools':
            result = {name:{key:value for key,value in spec.items() if key!='function'} for name,spec in REGISTRY.items()}
        elif args.action=='doctor':
            executables = {name:shutil.which(name) for name in ['orthofinder','cafe5','emapper.py','diamond']}
            dating = rscript_for('dating')
            result = dict(executables=executables,chronos_rscript=str(dating) if dating.exists() else None,versions=versions(),note='Path/version probe only; run acceptance workflow for functional verification')
        elif args.action=='agent':
            job = compile_request(json.loads(args.request.read_text()))
            result = execute(job,args.runs) if args.execute else dict(job=job,plan=plan(job))
        else:
            job = dict(steps=[dict(id='task',tool=args.tool,params=json.loads(args.params.read_text()))]) if args.action=='run' else json.loads(args.job.read_text())
            result = plan(job) if args.action=='plan' else execute(job,args.runs)
        print(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
        return 1 if isinstance(result,dict) and result.get('status')=='failed' else 0
    except (ValueError,OSError,KeyError,TypeError) as error:
        print(json.dumps(dict(status='failed',error=str(error)),ensure_ascii=False),file=sys.stderr)
        return 2

if __name__=='__main__':
    raise SystemExit(main())
