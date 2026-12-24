"""Run official OrthoFinder data, CAFE on its counts, and real eggNOG annotation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import math
from datetime import datetime, timezone, timedelta
import shutil
import subprocess
import sys
import tempfile
from Bio import Phylo

ROOT = Path(__file__).resolve().parents[1]
CONFIG = {}

def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()

def verify_inputs():
    checked = {}
    for relative, folder in [('demo/source-manifest.json', 'demo/ExampleData'), ('demo/eggnog-test-data/source-manifest.json', 'demo/eggnog-test-data')]:
        for item in json.loads((ROOT / relative).read_text()):
            name = item.get('name') or Path(item['path']).name
            file = ROOT / folder / name
            digest = hashlib.sha256(file.read_bytes()).hexdigest()
            if digest != item['sha256']:
                raise RuntimeError(f'Input checksum mismatch: {file}')
            checked[str(file.relative_to(ROOT))] = digest
    versions = {}
    for file in (Path(sys.prefix) / 'conda-meta').glob('*.json'):
        package = json.loads(file.read_text())
        versions[package['name']] = package['version']
    for name, expected in CONFIG['versions'].items():
        if versions.get(name) != expected:
            raise RuntimeError(f'Version mismatch: {name}: {versions.get(name)} != {expected}')
    return checked

def semantic_signatures(result_root, counts_file, work):
    with (result_root / 'Orthogroups/Orthogroups.tsv').open() as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        species = sorted(key for key in reader.fieldnames if key != 'Orthogroup')
        groups = sorted([[(name, sorted(g.strip() for g in row[name].split(',') if g.strip())) for name in species] for row in reader])
    with counts_file.open() as stream:
        rows = list(csv.reader(stream, delimiter='\t'))
        counts = sorted(row[2:] for row in rows[1:])
    return {
        'orthogroup_membership': fingerprint(groups),
        'cafe_input_counts': fingerprint(counts),
        'eggnog_positive_annotations': fingerprint(sorted(data_rows(work / 'eggnog_positive.emapper.annotations'))),
        'eggnog_demo_annotations': fingerprint(sorted(data_rows(work / 'eggnog_orthofinder_demo.emapper.annotations'))),
    }


def run(command, work, name):
    command_file = work / 'commands.json'
    commands = json.loads(command_file.read_text()) if command_file.exists() else []
    commands.append({'stage': name, 'argv': command})
    command_file.write_text(json.dumps(commands, indent=2))
    with (work / (name + '.log')).open('w') as log:
        log.write('COMMAND: ' + repr(command) + '\n')
        log.flush()
        subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=CONFIG['timeout_seconds'])

def data_rows(path):
    return [line for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')]

def main():
    global CONFIG
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ROOT / 'config/demo.json')
    args = parser.parse_args()
    CONFIG = json.loads(args.config.read_text())
    if platform.system() != 'Linux':
        raise RuntimeError('This demo requires the Linux ogs2go conda environment.')
    checksums = verify_inputs()
    (ROOT / 'runs').mkdir(exist_ok=True)
    stamp = datetime.now(timezone(timedelta(hours=8))).strftime('%Y%m%d-%H%M%S')
    work = Path(tempfile.mkdtemp(prefix=f'official-demo-{stamp}-', dir=ROOT / 'runs'))
    (work / 'config.json').write_text(json.dumps(CONFIG, indent=2))
    (work / 'input-checksums.json').write_text(json.dumps(checksums, indent=2))
    report = {'workdir': str(work), 'orthofinder': 'not_run', 'cafe5': 'not_run', 'eggnog_mapper': 'not_run', 'cafe_tree_units': CONFIG['cafe']['tree_units'], 'status': 'running', 'config_sha256': fingerprint(CONFIG), 'input_sha256': fingerprint(checksums), 'versions': CONFIG['versions']}
    try:
        proteins = work / 'proteomes'
        shutil.copytree(ROOT / 'demo/ExampleData', proteins)
        run(['orthofinder', '-f', str(proteins)] + CONFIG['orthofinder']['args'], work, 'orthofinder')
        matrices = list(proteins.rglob('Orthogroups.GeneCount.tsv'))
        if len(matrices) != 1:
            raise RuntimeError(f'Expected one OG count matrix, got {len(matrices)}')
        matrix = matrices[0]
        result_root = matrix.parent.parent
        source_tree = result_root / 'Species_Tree/SpeciesTree_rooted.txt'
        tree = Phylo.read(source_tree, 'newick')
        heights = {}
        def height(node):
            heights[id(node)] = 0 if node.is_terminal() else 1 + max(height(child) for child in node.clades)
            return heights[id(node)]
        height(tree.root)
        for node in tree.find_clades(order='preorder'):
            for child in node.clades:
                child.branch_length = heights[id(node)] - heights[id(child)]
            if not node.is_terminal():
                node.name = None
                node.confidence = None
        tree.root.branch_length = None
        test_tree = work / 'cafe_ultrametric_DEMO_ONLY.nwk'
        Phylo.write(tree, test_tree, 'newick')
        root_sets = [{tip.name for tip in child.get_terminals()} for child in tree.root.clades]
        counts_file = work / 'cafe_counts.tsv'
        with matrix.open() as src, counts_file.open('w') as dst:
            reader = csv.DictReader(src, delimiter='\t')
            species = [key for key in reader.fieldnames if key not in ['Orthogroup', 'Total']]
            writer = csv.writer(dst, delimiter='\t', lineterminator='\n')
            writer.writerow(['Desc', 'Family ID'] + species)
            count = 0
            for row in reader:
                values = {name: int(row[name]) for name in species}
                if max(values.values()) > CONFIG['cafe']['max_family_size'] or not all(any(values[s] > 0 for s in group) for group in root_sets):
                    continue
                writer.writerow(['null', row['Orthogroup']] + [values[s] for s in species])
                count += 1
        if not count:
            raise RuntimeError('No root-present families for CAFE.')
        report['orthofinder'] = 'passed'
        report['orthofinder_count_matrix'] = str(matrix)
        report['cafe_input_families'] = count
        run(['cafe5', '-i', str(counts_file), '-t', str(test_tree), '-l', CONFIG['cafe']['lambda'], '-c', CONFIG['cafe']['cores'], '-P', CONFIG['cafe']['pvalue'], '-o', str(work / 'cafe')], work, 'cafe5')
        outputs = list((work / 'cafe').glob('*family_results*'))
        if not outputs or not outputs[0].stat().st_size:
            raise RuntimeError('CAFE result missing or empty.')
        with outputs[0].open() as stream:
            cafe_rows = list(csv.DictReader(stream, delimiter='\t'))
        if len(cafe_rows) != count or not all(math.isfinite(float(row['pvalue'])) and 0 <= float(row['pvalue']) <= 1 for row in cafe_rows):
            raise RuntimeError('CAFE family row count or p-values invalid.')
        report['cafe5'] = 'passed'
        fixture = ROOT / 'demo/eggnog-test-data'
        run(['emapper.py', '-i', str(fixture / 'test_queries.fa'), '--data_dir', str(fixture), *CONFIG['emapper']['args'], '-o', 'eggnog_positive', '--output_dir', str(work)], work, 'eggnog_positive')
        rows = data_rows(work / 'eggnog_positive.emapper.annotations')
        if not rows:
            raise RuntimeError('Official eggNOG positive controls produced no annotations.')
        report['eggnog_positive_annotation_rows'] = len(rows)
        report['eggnog_positive_go_rows'] = sum(row.split('\t')[9] not in ['', '-'] for row in rows)
        run(['emapper.py', '-i', str(ROOT / 'demo/ExampleData/Mycoplasma_genitalium.faa'), '--data_dir', str(fixture), *CONFIG['emapper']['args'], '-o', 'eggnog_orthofinder_demo', '--output_dir', str(work)], work, 'eggnog_orthofinder_demo')
        report['eggnog_demo_annotation_rows'] = len(data_rows(work / 'eggnog_orthofinder_demo.emapper.annotations'))
        report['eggnog_mapper'] = 'passed_full_annotation_with_official_test_database'
        report['database_scope'] = 'official small test fixture, NOT the full production eggNOG database'
        metrics = {key: report[key] for key in CONFIG['expected'] if key in report}
        stats_file = result_root / 'Comparative_Genomics_Statistics/Statistics_Overall.tsv'
        stats = {}
        for line in stats_file.read_text().splitlines():
            fields = line.split('\t')
            if len(fields) == 2:
                stats[fields[0]] = fields[1]
        metrics.update(species=int(stats['Number of species']), genes=int(stats['Number of genes']), orthogroups=int(stats['Number of orthogroups']))
        for key, expected in CONFIG['expected'].items():
            if metrics.get(key) != expected:
                raise RuntimeError(f'Demo acceptance failed: {key}: {metrics.get(key)} != {expected}')
        report['metrics'] = metrics
        report['semantic_signatures'] = semantic_signatures(result_root, counts_file, work)
        report['status'] = 'passed'
    except Exception as error:
        report['status'] = 'failed'
        report['error'] = str(error)
        raise
    finally:
        (work / 'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2))
        print(json.dumps(report, ensure_ascii=False, indent=2))

if __name__ == '__main__':
    main()
