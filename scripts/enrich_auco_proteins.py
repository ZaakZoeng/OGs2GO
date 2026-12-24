"""Map a user protein list and run Auco OG GO/KEGG ORA with ALL OGs in denominators."""
import argparse
import json
import shutil
import sys
import tempfile
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from ogs2go import Enrich4NMS
from ogs2go.enrich4nms import map_proteins_to_ogs
from ogs2go.core import sha256, dump
from ogs2go.tools import write_table


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--proteins', type=Path, required=True)
    args = parser.parse_args()
    values = args.proteins.read_text(encoding='utf-8-sig').split()
    if not values: raise ValueError('Empty protein list')
    source = ROOT/'runs/basal-full-20261110T084623Z-ose7r644/replicate-1'
    def artifact(stage, key):
        receipt = json.loads((source/(stage+'.json')).read_text())
        path = Path(receipt['artifacts'][key])
        if sha256(path) != receipt['artifact_sha256'][key]: raise ValueError('Source checksum mismatch')
        return path
    orthogroups = artifact('orthology','orthogroups')
    gene_go = artifact('annotation','gene_go')
    annotations = artifact('annotation','annotations')
    ids = source.parent/'inputs/protein_ids.tsv'
    audit, background = map_proteins_to_ogs(proteins=values, species='Auco', orthogroups=orthogroups, protein_ids=ids)
    targets = sorted({r['og_id'] for r in audit if r['og_id']})
    if not targets: raise ValueError('No supplied proteins map to Auco OGs')
    out = Path(tempfile.mkdtemp(prefix='auco-user-proteins-',dir=ROOT/'runs'))
    shutil.copyfile(args.proteins,out/'input_proteins.txt')
    write_table(out/'protein_to_og_audit.tsv',list(audit[0]),[list(r.values()) for r in audit])
    for name, values_set in [('foreground',targets),('background',sorted(background))]:
        write_table(out/(name+'.tsv'),['og_id'],[[x] for x in values_set])
    summary = dict(input_entries=len(values),unique_input_proteins=len(set(values)),duplicates=len(values)-len(set(values)),
        mapping_status=dict(Counter(r['status'] for r in audit)),target_ogs=len(targets),background_ogs=len(background),
        id_mapping_sha256=sha256(ids),input_sha256=sha256(args.proteins),
        background_policy='All Auco OGs, including OGs without GO/KEGG annotations, retained in statistical denominators',
        annotation_policy='Union of ALL Auco members in each target OG, not just supplied proteins')
    dump(out/'mapping_summary.json',summary)
    params = dict(species='Auco',orthogroups=str(orthogroups),gene_go=str(gene_go),annotations=str(annotations),
        foreground_ogs=str(out/'foreground.tsv'),background_ogs=str(out/'background.tsv'),
        analyses=['GO','KEGG'],unannotated_policy='include')
    dump(out/'params.json',params)
    results = Enrich4NMS(**params,output_dir=out/'analysis')
    dump(out/'artifacts.json',results)
    print(json.dumps(dict(output=str(out),mapping=summary,analyses={mode:{k:json.loads(Path(results[mode]['summary']).read_text())[k]
        for k in ['effective_foreground','effective_background','annotated_foreground','annotated_background','tested_terms','significant_terms']}
        for mode in ['GO','KEGG']}),indent=2))

if __name__ == '__main__': main()
