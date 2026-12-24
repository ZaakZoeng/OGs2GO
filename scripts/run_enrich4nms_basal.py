"""Reproduce task-one Auco demonstration; never select targets by GO outcome."""
import csv
import json
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from ogs2go import Enrich4NMS
from ogs2go.core import sha256


def main():
    source = ROOT/'runs/basal-full-20261110T084623Z-ose7r644/replicate-1'
    def artifact(stage, key):
        receipt = json.loads((source/(stage+'.json')).read_text())
        path = Path(receipt['artifacts'][key])
        if sha256(path) != receipt['artifact_sha256'][key]:
            raise ValueError('Source checksum mismatch: '+str(path))
        return path
    orthogroups = artifact('orthology', 'orthogroups')
    gene_go = artifact('annotation', 'gene_go')
    with orthogroups.open() as stream:
        background = sorted(row['Orthogroup'] for row in csv.DictReader(stream, delimiter='\t') if row['Auco'].strip())
    foreground = sorted(random.Random(20261119).sample(background, 100))
    output = Path(tempfile.mkdtemp(prefix='enrich4nms-auco-', dir=ROOT/'runs'))
    for name, values in [('foreground', foreground), ('background', background)]:
        (output/(name+'.tsv')).write_text('og_id\n'+'\n'.join(values)+'\n')
    params = dict(species='Auco', orthogroups=str(orthogroups), gene_go=str(gene_go),
                  foreground_ogs=str(output/'foreground.tsv'), background_ogs=str(output/'background.tsv'),
                  go_obo=str(ROOT.parent/'Enrich4NMS/go.obo'), min_term_size=10, max_term_size=500, alpha=.05)
    (output/'params.json').write_text(json.dumps(params, indent=2)+'\n')
    (output/'example_design.json').write_text(json.dumps(dict(seed=20261119,
        selection='100 random OGs from all OGs present in Auco; selected without inspecting GO',
        interpretation='Engineering demonstration only; random targets have no biological selection hypothesis',
        background='All OGs containing at least one Auco protein; not an expression-study background'), indent=2)+'\n')
    result = Enrich4NMS(**params, output_dir=output/'analysis')
    repeated = Enrich4NMS(**params, output_dir=output/'repeat')
    identical = {key: sha256(path) == sha256(repeated[key]) for key, path in result.items()}
    if not all(identical.values()):
        raise AssertionError(identical)
    (output/'repeatability.json').write_text(json.dumps(identical, indent=2)+'\n')
    summary = json.loads(Path(result['summary']).read_text())
    print(json.dumps(dict(output=str(output), summary={k: summary[k] for k in [
        'input_foreground','input_background','effective_foreground','effective_background',
        'tested_terms','significant_terms','analysis_status']},
                          repeatability=identical), indent=2))


if __name__ == '__main__':
    main()
