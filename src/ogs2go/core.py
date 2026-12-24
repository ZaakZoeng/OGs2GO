"""Small, explicit tool registry and sequential workflow executor."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

REGISTRY = {}


def rscript_for(component):
    """Find the optional R environment next to the active Conda prefix."""
    override = os.environ.get(f'OGS2GO_{component.upper()}_RSCRIPT')
    if override:
        return Path(override)
    return Path(sys.prefix).parent / f'ogs2go-{component}' / 'bin/Rscript'


def tool(name, required, optional, outputs, description):
    def register(function):
        REGISTRY[name] = dict(required=required, optional=optional, outputs=outputs,
                              description=description, function=function)
        return function
    return register

def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False)+'\n')

def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()

def positive(value, name, integer=False):
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not math.isfinite(value) or value <= 0 or (integer and not isinstance(value, int)):
        raise ValueError(f'{name} must be a positive '+('integer' if integer else 'number'))
    return value

class Context:
    def __init__(self, path, timeout=3600):
        self.path = Path(path)
        self.timeout = positive(timeout, 'timeout_seconds', True)
        self.commands = []
        self.inputs = {}
        self.metrics = {}

    def input(self, value):
        path = Path(value).resolve(strict=True)
        if not path.is_file():
            raise ValueError(f'Expected file: {path}')
        self.inputs[str(path)] = sha256(path)
        return path

    def command(self, argv):
        argv = [str(x) for x in argv]
        log = self.path / f'command-{len(self.commands)+1}.log'
        record = dict(argv=argv, log=str(log), status='running')
        self.commands.append(record)
        dump(self.path/'commands.json', self.commands)
        with log.open('w') as stream:
            process = subprocess.Popen(argv, cwd=self.path, stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
            try:
                code = process.wait(timeout=self.timeout)
            except BaseException:
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                record['status'] = 'interrupted_or_timeout'
                dump(self.path/'commands.json', self.commands)
                raise
        record.update(status='passed' if code == 0 else 'failed', returncode=code)
        dump(self.path/'commands.json', self.commands)
        if code:
            raise RuntimeError(f'Command exited {code}; see {log}')

def versions():
    result = {}
    for path in (Path(sys.prefix)/'conda-meta').glob('*.json'):
        item = json.loads(path.read_text())
        result[item['name']] = item['version']
    return result

def validate_params(name, params):
    if name not in REGISTRY:
        raise ValueError(f'Unknown tool: {name}')
    if not isinstance(params, dict):
        raise ValueError('params must be an object')
    spec = REGISTRY[name]
    missing = set(spec['required']) - params.keys()
    extra = params.keys() - set(spec['required']) - set(spec['optional'])
    if missing or extra:
        raise ValueError(f'{name}: missing={sorted(missing)}, unknown={sorted(extra)}')

def references(value):
    if isinstance(value, dict):
        if '$ref' in value:
            if set(value) != {'$ref'} or not isinstance(value['$ref'], str):
                raise ValueError('Reference must contain only a string $ref')
            yield value['$ref']
        else:
            for child in value.values():
                yield from references(child)
    elif isinstance(value, list):
        for child in value:
            yield from references(child)

def plan(job):
    json.dumps(job, allow_nan=False)
    if set(job) - {'steps', 'timeout_seconds', 'description'} or not isinstance(job.get('steps'), list) or not job['steps']:
        raise ValueError('Workflow requires a nonempty steps list')
    positive(job.get('timeout_seconds', 3600), 'timeout_seconds', True)
    seen = {}
    result = []
    for step in job['steps']:
        if not isinstance(step, dict) or set(step) != {'id', 'tool', 'params'}:
            raise ValueError('Each step requires exactly id, tool, params')
        name = step['id']
        if not isinstance(name, str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*', name) or name in seen:
            raise ValueError(f'Invalid or duplicate step id: {name}')
        validate_params(step['tool'], step['params'])
        dependencies = set()
        for ref in references(step['params']):
            parts = ref.split('.')
            if len(parts) != 2 or parts[0] not in seen or parts[1] not in seen[parts[0]]:
                raise ValueError(f'Unknown or forward artifact reference: {ref}')
            dependencies.add(parts[0])
        seen[name] = REGISTRY[step['tool']]['outputs']
        result.append(dict(id=name, tool=step['tool'], depends_on=sorted(dependencies), outputs=seen[name]))
    return result

def resolve(value, results):
    if isinstance(value, dict):
        if '$ref' in value:
            step, artifact = value['$ref'].split('.')
            return results[step][artifact]
        return {k: resolve(v, results) for k, v in value.items()}
    if isinstance(value, list):
        return [resolve(v, results) for v in value]
    return value

def execute(job, runs):
    stages = plan(job)  # Validate every interface and dependency before launching anything.
    runs = Path(runs).resolve()
    runs.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='workflow-'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'-', dir=runs))
    report = dict(status='running', workdir=str(work), started_at=datetime.now(timezone.utc).isoformat(),
                  versions=versions(), source_sha256={p.name:sha256(p) for p in Path(__file__).parent.iterdir() if p.suffix in {'.py','.R'}}, steps=[], plan=stages)
    dump(work/'job.json', job)
    results = {}
    try:
        for step in job['steps']:
            folder = work/step['id']
            folder.mkdir()
            params = resolve(step['params'], results)
            context = Context(folder, job.get('timeout_seconds', 3600))
            record = dict(id=step['id'], tool=step['tool'], status='running', params=params)
            report['steps'].append(record)
            dump(work/'report.json', report)
            try:
                artifacts = REGISTRY[step['tool']]['function'](context, **params)
                if set(artifacts) != set(REGISTRY[step['tool']]['outputs']):
                    raise RuntimeError('Tool returned an invalid artifact contract')
                for output in artifacts.values():
                    if not Path(output).exists():
                        raise RuntimeError(f'Missing artifact: {output}')
                record.update(status='passed', artifacts=artifacts, artifact_sha256={key:sha256(path) for key,path in artifacts.items() if Path(path).is_file()})
                results[step['id']] = artifacts
            except BaseException as error:
                record.update(status='failed', error=str(error) or type(error).__name__)
                raise
            finally:
                record.update(input_sha256=context.inputs, metrics=context.metrics, commands=context.commands)
                dump(folder/'report.json', record)
        report['status'] = 'passed'
    except BaseException as error:
        report.update(status='failed', error=str(error) or type(error).__name__)
    finally:
        report['finished_at'] = datetime.now(timezone.utc).isoformat()
        dump(work/'report.json', report)
    return report
