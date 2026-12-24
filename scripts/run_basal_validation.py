"""Reproducible nine-species validation; artificial CAFE tree, never research inference."""
import argparse
import csv
import hashlib
import shutil
import json
import os
from pathlib import Path
import sys
import tempfile
from datetime import datetime, timezone
from Bio import Phylo, SeqIO
from Bio.Seq import Seq
from ogs2go import tools
from ogs2go.core import dump, execute, sha256, versions

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT/'config/basal-metazoans.json'

def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()

def prepare(config, work, mode):
    source = ROOT/config['source']
    manifest = json.loads((ROOT/config['manifest']).read_text())
    expected = {item['name']:item for item in manifest}
    actual = {p.name for p in source.glob('*.fasta')}
    if actual != set(expected):
        raise ValueError('Source FASTA file set differs from frozen manifest')
    inputs = work/'inputs'
    inputs.mkdir()
    proteomes = inputs/'proteomes'
    proteomes.mkdir()
    audit = []
    with (inputs/'proteins.faa').open('w') as merged, (inputs/'protein_ids.tsv').open('w') as ids:
        writer = csv.writer(ids, delimiter='\t', lineterminator='\n')
        writer.writerow(['species','query_id','original_id'])
        for species in config['species_order']:
            path = source/(species+'.protein.fasta')
            item = expected[path.name]
            if sha256(path)!=item['sha256'] or path.stat().st_size!=item['bytes']:
                raise ValueError('Source checksum mismatch: '+str(path))
            with path.open() as source_stream:
                records = list(SeqIO.parse(source_stream,'fasta'))
            if len(records)!=item['proteins'] or len({r.id for r in records})!=len(records):
                raise ValueError('Protein count or unique ID check failed: '+species)
            corrections = []
            for record in records:
                dots = str(record.seq).count('.')
                if dots:
                    corrections.append(dict(original_id=record.id, dot_to_X=dots))
                    record.seq = Seq(str(record.seq).replace('.', 'X'))
                if not len(record.seq) or set(str(record.seq).upper())-set('ABCDEFGHIKLMNPQRSTVWXYZUOJ*'):
                    raise ValueError('Invalid/empty amino acid sequence: '+record.id)
            if mode=='smoke':
                records = sorted(records,key=lambda r:hashlib.sha256(r.id.encode()).hexdigest())[:config['smoke_proteins_per_species']]
            records.sort(key=lambda r:r.id)
            file = proteomes/(species+'.faa')
            with file.open('w') as stream:
                for record in records:
                    old = record.id
                    record.id = species+'__'+old
                    record.name = record.id
                    record.description = ''
                    SeqIO.write(record,stream,'fasta')
                    SeqIO.write(record,merged,'fasta')
                    writer.writerow([species,record.id,old])
            audit.append(dict(species=species,source_sha256=item['sha256'],source_proteins=item['proteins'],selected_proteins=len(records),prepared_sha256=sha256(file),normalization=corrections))
    # Positive artificial branch lengths; unresolved user polytomies arbitrarily resolved for testing.
    # Use a simple bifurcating fixture with all 9 taxa and no unsupported unary nodes.
    topology = '(Spla,(((ClH23,HoH13),(TrH1,TrH2)),((Auco,(Neve,Clhe)),Dare)));'
    from io import StringIO
    tree = Phylo.read(StringIO(topology),'newick')
    def height(node):
        node._height = 0 if node.is_terminal() else 1+max(height(c) for c in node.clades)
        return node._height
    height(tree.root)
    for node in tree.find_clades():
        for child in node.clades:
            child.branch_length = node._height-child._height
    tree_path = inputs/'CAFE_SYNTHETIC_TEST_ONLY.nwk'
    Phylo.write(tree,tree_path,'newick')
    provenance = dict(scope='demo',time_unit='artificial_units',time_tree_sha256=sha256(tree_path),calibrations=[dict(kind='synthetic',source='Topological height fixture; arbitrary resolution, no empirical ages')],limitations=[config['cafe']['limitation']])
    dump(inputs/'tree-provenance.json',provenance)
    dump(inputs/'audit.json',audit)
    dump(inputs/'checksums.json',{str(p.relative_to(inputs)):sha256(p) for p in inputs.rglob('*') if p.is_file()})
    return audit

def verify_frozen(work, config):
    for item in json.loads((ROOT/config['manifest']).read_text()):
        if sha256(ROOT/config['source']/item['name'])!=item['sha256']:
            raise ValueError('Source changed since preparation: '+item['name'])
    for relative,digest in json.loads((work/'inputs/checksums.json').read_text()).items():
        if sha256(work/'inputs'/relative)!=digest:
            raise ValueError('Prepared input changed: '+relative)

def stage(work, replica, name, tool, params, config):
    folder = work/('replicate-'+str(replica))
    folder.mkdir(exist_ok=True)
    receipt = folder/(name+'.json')
    if receipt.exists():
        old = json.loads(receipt.read_text())
        if old['params']!=params:
            raise ValueError('Resume parameters differ: '+name)
        if old['status']=='passed':
            for path,digest in old['output_sha256'].items():
                if sha256(path)!=digest:
                    raise ValueError('Completed output changed: '+path)
            for path,digest in old['input_sha256'].items():
                if sha256(path)!=digest:
                    raise ValueError('Completed input changed: '+path)
            return old['artifacts']
    print('Starting replicate '+str(replica)+' '+name,flush=True)
    result = execute(dict(timeout_seconds=config['timeout_seconds'],steps=[dict(id=name,tool=tool,params=params)]),folder)
    record = result['steps'][0]
    record['workdir'] = result['workdir']
    if result['status']=='passed':
        record['output_sha256']={p:sha256(p) for p in record['artifacts'].values()}
    dump(receipt,record)
    if result['status']!='passed':
        raise RuntimeError(result.get('error','Stage failed'))
    print('Passed replicate '+str(replica)+' '+name,flush=True)
    return record['artifacts']

def signatures(orthology, cafe, annotation, audit):
    header, rows = tools.read_table(orthology['orthogroups'])
    species = sorted(header[1:])
    memberships = {row['Orthogroup']:fingerprint([(s,sorted(g.strip() for g in row[s].split(',') if g.strip())) for s in species]) for row in rows}
    count_header,count_rows = tools.read_table(orthology['counts'])
    if set(count_header)-{'Orthogroup','Total'}!=set(species) or len(species)!=len(audit):
        raise ValueError('OrthoFinder species/count output mismatch')
    counts = sorted((memberships[row['Orthogroup']], [int(row[s]) for s in species]) for row in count_rows)
    header,cafe_rows=tools.read_table(cafe['counts'])
    cafe_counts=sorted((memberships[row['Family ID']], [int(row[s]) for s in species]) for row in cafe_rows)
    _, family_results=tools.read_table(cafe['family_results'])
    if len(family_results)!=len(cafe_rows) or {r.get('#FamilyID') for r in family_results}!={r['Family ID'] for r in cafe_rows}:
        raise ValueError('CAFE family IDs differ from retained input families')
    ann_rows=[]
    valid_ids=set()
    for row in audit:
        with (Path(orthology['counts']).parents[3]/(row['species']+'.faa')).open() as stream:
            valid_ids.update(r.id for r in SeqIO.parse(stream,'fasta'))
    seen=set()
    for line in Path(annotation['annotations']).read_text().splitlines():
        if line and not line.startswith('#'):
            fields=line.split('\t')
            if fields[0] not in valid_ids or fields[0] in seen:
                raise ValueError('Unexpected or duplicate annotation query')
            seen.add(fields[0]); ann_rows.append(line)
    if not ann_rows:
        raise ValueError('No annotations from research-derived queries')
    phy = Phylo.read(orthology['species_tree'],'newick')
    clades=sorted(sorted(t.name for t in node.get_terminals()) for node in phy.get_nonterminals())
    return dict(deterministic=dict(orthogroup_membership=fingerprint(sorted(memberships.values())),orthogroup_counts=fingerprint(counts),species_tree_clades=fingerprint(clades),cafe_input=fingerprint(cafe_counts),eggnog_annotations=fingerprint(sorted(ann_rows)),gene_go=sha256(annotation['gene_go'])),metrics=dict(species=len(species),input_proteins=sum(a['selected_proteins'] for a in audit),orthogroups=len(rows),cafe_families=len(cafe_rows),annotation_rows=len(ann_rows)),cafe_comparison='Family IDs and valid p-values checked by adapter; simulation p-values not compared bytewise')

def acquire_lock(work):
    import fcntl
    handle=(work/'run.lock').open('a')
    try:
        fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        handle.close()
        raise ValueError('This run is still active; concurrent resume is not allowed')
    return handle

def main():
    if sys.platform!='linux':
        raise ValueError('Use ogs2go.cmd to run this workflow in the Linux conda environment')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode',choices=['smoke','full'],default='smoke')
    parser.add_argument('--repeats',type=int,choices=[1,2],default=2)
    parser.add_argument('--resume',type=Path)
    args=parser.parse_args()
    os.chdir(ROOT)
    config=json.loads(CONFIG.read_text())
    installed=versions()
    for name,expected in config['versions'].items():
        if installed.get(name)!=expected:
            raise ValueError('Version mismatch: '+name)
    if args.resume:
        work=args.resume.resolve()
        lock_handle=acquire_lock(work)
        state=json.loads((work/'report.json').read_text())
        if state['config_sha256']!=sha256(CONFIG) or state['mode']!=args.mode or state['repeats']!=args.repeats:
            raise ValueError('Resume configuration/mode/repeats differs')
        verify_frozen(work,config)
        audit=json.loads((work/'inputs/audit.json').read_text())
        resume_code=Path(tempfile.mkdtemp(prefix='code-resume-',dir=work))
        hashes={}
        for relative in ['scripts/run_basal_validation.py','src/ogs2go/core.py','src/ogs2go/tools.py']:
            source=ROOT/relative
            shutil.copy2(source,resume_code/relative.replace('/','__'))
            hashes[relative]=sha256(source)
        dump(resume_code/'provenance.json',hashes)
        state['resume_code_provenance']=str(resume_code/'provenance.json')
    else:
        work=Path(tempfile.mkdtemp(prefix='basal-'+args.mode+'-'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')+'-',dir=ROOT/'runs'))
        lock_handle=acquire_lock(work)
        dump(work/'config.json',config)
        state=dict(status='preparing',workdir=str(work),mode=args.mode,repeats=args.repeats,config_sha256=sha256(CONFIG),versions=installed,started_utc=datetime.now(timezone.utc).isoformat(),cafe_scope='workflow_validation_only',replicates=[])
        dump(work/'report.json',state)
        (work/'code').mkdir()
        code_hashes={}
        for relative in ['scripts/run_basal_validation.py','src/ogs2go/core.py','src/ogs2go/tools.py']:
            source=ROOT/relative
            shutil.copy2(source,work/'code'/relative.replace('/','__'))
            code_hashes[relative]=sha256(source)
        dump(work/'code-provenance.json',code_hashes)
        try:
            audit=prepare(config,work,args.mode)
        except BaseException as error:
            state.update(status='failed',error=str(error) or type(error).__name__)
            dump(work/'report.json',state)
            raise
    print('WORKDIR='+str(work),flush=True)
    state['status']='running'
    state.pop('error',None)
    dump(work/'report.json',state)
    try:
        results=[]
        for replica in range(1,args.repeats+1):
            common=dict(config=config,work=work,replica=replica)
            orthology=stage(**common,name='orthology',tool='orthology.infer',params=dict(proteomes=str(work/'inputs/proteomes'),threads=config['threads']['orthofinder']))
            cafe=stage(**common,name='evolution',tool='families.evolution',params=dict(counts=orthology['counts'],tree=str(work/'inputs/CAFE_SYNTHETIC_TEST_ONLY.nwk'),provenance=str(work/'inputs/tree-provenance.json'),scope='demo',threads=config['threads']['cafe'],max_family_size=config['cafe']['max_family_size'],lambda_value=config['cafe']['lambda_value']))
            annotation=stage(**common,name='annotation',tool='annotation.eggnog',params=dict(proteins=str(work/'inputs/proteins.faa'),database=str(ROOT/config['database']),threads=config['threads']['eggnog']))
            result=signatures(orthology,cafe,annotation,audit)
            result['artifacts']=dict(orthology=orthology,cafe=cafe,annotation=annotation)
            results.append(result)
            state['replicates']=results
            dump(work/'report.json',state)
        if len(results)==2 and results[0]['deterministic']!=results[1]['deterministic']:
            raise ValueError('Repeatability signatures differ; inspect replicate results')
        state.update(status='passed',repeatability='passed_two_independent_runs' if len(results)==2 else 'not_tested_single_run')
    except BaseException as error:
        state.update(status='failed',error=str(error) or type(error).__name__)
        raise
    finally:
        state['updated_utc']=datetime.now(timezone.utc).isoformat()
        dump(work/'report.json',state)
        print(json.dumps(state,indent=2),flush=True)

if __name__=='__main__':
    main()
