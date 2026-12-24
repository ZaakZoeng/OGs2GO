"""Validate the complete database and annotate positive/demo protein controls."""
import argparse
import csv
from datetime import datetime,timezone
import json
from pathlib import Path
import platform
import sqlite3
import subprocess
import tempfile
from Bio import SeqIO
from eggnogmapper.common import set_data_path,get_db_version

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'databases/eggnog-5.0.2'

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full-sqlite-check',action='store_true')
    args=parser.parse_args()
    if platform.system()!='Linux':raise RuntimeError('Run inside the ogs2go Linux conda environment.')
    manifest=json.loads((DATA/'manifest.json').read_text())
    assert manifest['database_version']=='5.0.2'
    required={'eggnog.db','eggnog.taxa.db','eggnog.taxa.db.traverse.pkl','eggnog_proteins.dmnd'}
    if {item['name'] for item in manifest['files']}!=required:
        raise RuntimeError('Database extraction is not complete; wait for all four core files.')
    for item in manifest['files']:
        if (DATA/item['name']).stat().st_size!=item['size']:raise RuntimeError('Database file size changed: '+item['name'])
    work=Path(tempfile.mkdtemp(prefix='eggnog-full-validation-',dir=ROOT/'runs'))
    report={'status':'running','database_dir':str(DATA),'workdir':str(work),'validated_utc':datetime.now(timezone.utc).isoformat()}
    def save():
        (work/'report.json').write_text(json.dumps(report,indent=2))
    def run(command,name):
        with (work/(name+'.log')).open('w') as log:
            log.write('COMMAND: '+repr(command)+'\n')
            log.flush()
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=2400,cwd=ROOT)
    try:
        report['sqlite_schema']={}
        report['sqlite_full_scan']='requested' if args.full_sqlite_check else 'not_completed_extra_scan_stopped_due_to_cost'
        save()
        for name in ['eggnog.db','eggnog.taxa.db']:
            report.update(stage='sqlite_schema',current_file=name)
            save()
            with sqlite3.connect((DATA/name).resolve().as_uri()+'?mode=ro',uri=True) as database:
                tables=[row[0] for row in database.execute("SELECT name FROM sqlite_master WHERE type='table'")]
                if not tables:raise RuntimeError(f'{name} has no tables')
                schema_version=database.execute('PRAGMA schema_version').fetchone()[0]
                report['sqlite_schema'][name]={'status':'passed','tables':tables,'schema_version':schema_version}
                if args.full_sqlite_check:
                    report.update(stage='sqlite_full_check',current_file=name)
                    save()
                    result=[row[0] for row in database.execute('PRAGMA quick_check')]
                    if result!=['ok']:raise RuntimeError(f'{name} quick_check: {result}')
            save()
        if args.full_sqlite_check:report['sqlite_full_scan']='passed'
        set_data_path(str(DATA))
        version=get_db_version()
        if str(version)!='5.0.2':raise RuntimeError(f'Database version mismatch: {version}')
        report['database_version']=str(version)
        save()
        report.update(stage='diamond_dbinfo')
        save()
        run(['diamond','dbinfo','--db',str(DATA/'eggnog_proteins.dmnd')],'diamond_dbinfo')
        report['diamond_dbinfo']='passed'
        controls=list(SeqIO.parse(ROOT/'demo/eggnog-test-data/test_queries.fa','fasta'))
        demo=list(SeqIO.parse(ROOT/'demo/ExampleData/Mycoplasma_genitalium.faa','fasta'))[:5]
        query=work/'validation_queries.faa'
        SeqIO.write(controls+demo,query,'fasta')
        report['query_count']=len(controls)+len(demo)
        save()
        report.update(stage='functional_annotation')
        save()
        run(['emapper.py','-i',str(query),'--data_dir',str(DATA),'--cpu','4','--sensmode','sensitive','-o','full_database','--output_dir',str(work)],'emapper')
        annotations=work/'full_database.emapper.annotations'
        rows=[line.split('\t') for line in annotations.read_text().splitlines() if line.strip() and not line.startswith('#')]
        positive_ids={record.id for record in controls}
        annotated_ids={row[0] for row in rows}
        positive_go=[row[0] for row in rows if row[0] in positive_ids and row[9] not in ['', '-']]
        if not positive_ids.issubset(annotated_ids):raise RuntimeError(f'Positive controls missing: {positive_ids-annotated_ids}')
        if not positive_go:raise RuntimeError('No positive-control GO annotation obtained.')
        report.update(status='passed',stage='completed',annotation_rows=len(rows),positive_controls_annotated=len(positive_ids),positive_controls_with_go=len(positive_go),demo_proteins_annotated=len(annotated_ids-positive_ids),annotation_file=str(annotations))
    except Exception as error:
        report.update(status='failed',error=str(error))
        raise
    finally:
        save()
        print(json.dumps(report,indent=2),flush=True)
    if report['status']=='passed':
        evidence=dict(report)
        evidence['database_dir']='databases/eggnog-5.0.2'
        evidence['workdir']=str(work.relative_to(ROOT))
        evidence['annotation_file']=str(annotations.relative_to(ROOT))
        (DATA/'validation.json').write_text(json.dumps(evidence,indent=2))

if __name__=='__main__':main()
