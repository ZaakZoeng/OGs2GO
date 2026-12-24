"""Verify configured current references on the fixed 100-OG Auco example."""
import json
import sys
import tempfile
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from ogs2go import Enrich4NMS
from ogs2go.core import sha256, dump

old = ROOT/'runs/enrich4nms-auco-btsjvnp5'
params = json.loads((old/'params.json').read_text())
params.pop('go_obo')
receipt = json.loads((ROOT/'runs/basal-full-20261110T084623Z-ose7r644/replicate-1/annotation.json').read_text())
annotations = receipt['artifacts']['annotations']
if sha256(annotations) != receipt['artifact_sha256']['annotations']: raise ValueError('Changed annotations')
out = Path(tempfile.mkdtemp(prefix='enrich4nms-go-kegg-',dir=ROOT/'runs'))
params.update(analyses=['GO','KEGG'],annotations=annotations)
dump(out/'params.json',params)
a = Enrich4NMS(**params, output_dir=out/'analysis')
b = Enrich4NMS(**params, output_dir=out/'repeat')
checks = {mode:{k:sha256(p)==sha256(b[mode][k]) for k,p in a[mode].items()} for mode in ['GO','KEGG']}
if not all(all(v.values()) for v in checks.values()): raise AssertionError(checks)
dump(out/'repeatability.json',checks)
dump(out/'validation.json',dict(status='passed',output=str(out),repeatability=checks,
    summaries={mode:json.loads(Path(a[mode]['summary']).read_text()) for mode in ['GO','KEGG']}))
print(json.dumps(dict(output=str(out),summary={mode:{k:json.loads(Path(a[mode]['summary']).read_text())[k] for k in [
    'input_foreground','input_background','effective_foreground','effective_background','tested_terms','significant_terms']} for mode in ['GO','KEGG']}),indent=2))
