import json, os, pathlib, sys
root=pathlib.Path(__file__).resolve().parents[1]
versions={}
for file in (pathlib.Path(sys.prefix)/'conda-meta').glob('*.json'):
    item=json.loads(file.read_text())
    versions[item['name']]=item['version']
expected={'python':'3.11.9','orthofinder':'3.1.5','cafe':'5.1.0','eggnog-mapper':'2.1.15','diamond':'2.0.15'}
for name,version in expected.items():
    assert versions.get(name)==version,(name,versions.get(name))
assert os.environ.get('CONDA_DEFAULT_ENV')=='ogs2go',os.environ.get('CONDA_DEFAULT_ENV')
result={'active_environment':os.environ['CONDA_DEFAULT_ENV'],'prefix':sys.prefix,'versions':expected,'packages':len(versions)}
(root/'logs').mkdir(exist_ok=True)
(root/'logs/active-environment.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
