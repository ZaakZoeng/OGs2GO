"""Scientific adapters. No arbitrary command strings are accepted."""
import csv
import json
import math
from pathlib import Path
import shutil
from Bio import Phylo
from scipy.stats import hypergeom
from .core import tool, dump, positive, rscript_for


def read_table(path):
    with Path(path).open() as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        rows = list(reader)
        return reader.fieldnames, rows


def write_table(path, header, rows):
    with Path(path).open('w') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def bh(values):
    n = len(values)
    order = sorted(range(n), key=values.__getitem__)
    adjusted = [1.0]*n
    previous = 1.0
    for rank in range(n, 0, -1):
        index = order[rank-1]
        previous = min(previous, values[index]*n/rank)
        adjusted[index] = previous
    return adjusted


def tree_input(ctx, filename, ultrametric=False):
    path = ctx.input(filename)
    tree = Phylo.read(path, 'newick')
    tips = [tip.name for tip in tree.get_terminals()]
    if len(tips)<2 or any(not tip for tip in tips) or len(set(tips)) != len(tips):
        raise ValueError('Tree requires at least two uniquely named tips')
    if any(len(node.clades) != 2 for node in tree.get_nonterminals()):
        raise ValueError('A rooted, fully bifurcating tree is required; root must be supplied by the analyst')
    for node in tree.find_clades():
        if node is not tree.root and (node.branch_length is None or not math.isfinite(node.branch_length) or node.branch_length <= 0):
            raise ValueError('Every nonroot branch must have finite positive length')
    if ultrametric:
        distances = [tree.distance(tip) for tip in tree.get_terminals()]
        if max(distances)-min(distances) > max(distances)*1e-6:
            raise ValueError('CAFE requires an ultrametric tree')
    return path, tree


@tool('orthology.infer', ['proteomes'], ['threads'], ['counts', 'orthogroups', 'species_tree'], 'OrthoFinder: 蛋白质同源组、计数矩阵与有根物种树')
def infer(ctx, proteomes, threads=4):
    positive(threads, 'threads', True)
    source = Path(proteomes).resolve(strict=True)
    fasta = sorted(p for p in source.iterdir() if p.is_file() and p.suffix.lower() in {'.fa','.faa','.fasta','.fas','.pep'})
    if len(fasta)<2 or len({p.stem for p in fasta}) != len(fasta):
        raise ValueError('At least two proteome FASTA files with unique species stems required')
    target = ctx.path/'proteomes'
    target.mkdir()
    for path in fasta:
        ctx.input(path)
        shutil.copy2(path, target/path.name)
    ctx.command(['orthofinder','-f',target,'-t',threads,'-a',min(threads,2),'-S','diamond','-M','msa','-A','famsa','-T','fasttree','-I','1.2'])
    matrices = list(target.rglob('Orthogroups.GeneCount.tsv'))
    if len(matrices) != 1:
        raise RuntimeError('Expected exactly one OrthoFinder count matrix')
    root = matrices[0].parent.parent
    header, rows = read_table(matrices[0])
    ctx.metrics.update(species=len(header)-2, orthogroups=len(rows))
    return dict(counts=str(matrices[0]), orthogroups=str(root/'Orthogroups/Orthogroups.tsv'), species_tree=str(root/'Species_Tree/SpeciesTree_rooted.txt'))


@tool('orthology.distribution', ['counts'], [], ['distribution', 'summary'], '同源组在现生物种中的存在、拷贝数和分布；不推断祖先起源')
def distribution(ctx, counts):
    header, rows = read_table(ctx.input(counts))
    if not header or header[0] != 'Orthogroup':
        raise ValueError('Expected OrthoFinder Orthogroups.GeneCount.tsv')
    species = [key for key in header if key not in {'Orthogroup','Total'}]
    data = []
    shared = single = restricted = 0
    for row in rows:
        values = [int(row[key]) for key in species]
        if min(values)<0:
            raise ValueError('Negative gene count')
        present = [key for key, value in zip(species, values) if value>0]
        shared += len(present)==len(species)
        single += all(value==1 for value in values)
        restricted += len(present)==1
        data.append([row['Orthogroup'],len(present),sum(values),','.join(present),*values])
    output = ctx.path/'distribution.tsv'
    write_table(output, ['Orthogroup','present_species','genes','species',*species],data)
    summary = ctx.path/'summary.json'
    ctx.metrics.update(orthogroups=len(rows), species=len(species), shared_by_all=shared, single_copy_all_species=single, extant_single_species_only=restricted)
    dump(summary,ctx.metrics)
    return dict(distribution=str(output), summary=str(summary))


@tool('phylogeny.date', ['tree','calibrations','scope','branch_length_units'], ['smoothing','model','rscript','seed'], ['time_tree','provenance','node_ages'], 'ape::chronos 惩罚似然定年；要求显式校准来源与替换率树枝长')
def date(ctx, tree, calibrations, scope, branch_length_units, smoothing=1.0, model='correlated', seed=1, rscript=None):
    source, _ = tree_input(ctx,tree)
    if branch_length_units != 'substitutions_per_site':
        raise ValueError('chronos requires branch lengths in substitutions_per_site; coalescent units are not supported')
    if scope not in {'demo','research'} or model not in {'correlated','relaxed','discrete'}:
        raise ValueError('Invalid scope or chronos model')
    positive(smoothing,'smoothing')
    positive(seed,'seed',True)
    calibration_file = ctx.input(calibrations)
    data = json.loads(calibration_file.read_text())
    if set(data) != {'time_unit','calibrations'} or data['time_unit'] not in {'years','Ma'} or not data['calibrations']:
        raise ValueError('Require years or Ma and at least one calibration')
    for item in data['calibrations']:
        if set(item) != {'taxa','age_min','age_max','source','kind'} or item['kind'] not in {'empirical','synthetic'}:
            raise ValueError('Each calibration requires taxa, age_min, age_max, source, kind')
        if not isinstance(item['taxa'],list) or len(item['taxa'])<2 or not all(isinstance(t,str) for t in item['taxa']) or len(set(item['taxa']))!=len(item['taxa']):
            raise ValueError('Calibration must specify at least two unique taxa for a crown MRCA')
        positive(item['age_min'],'age_min')
        positive(item['age_max'],'age_max')
        if item['age_max']<item['age_min'] or not isinstance(item['source'],str) or not item['source'].strip():
            raise ValueError('Invalid age bounds or missing calibration source')
        if scope == 'research' and item['kind'] != 'empirical':
            raise ValueError('Research dating cannot use synthetic calibrations')
    settings = ctx.path/'settings.json'
    dump(settings,dict(tree=str(source), calibrations=data, smoothing=smoothing, model=model, seed=seed))
    script = Path(__file__).with_name('chronos.R')
    ctx.input(script)
    ctx.command([rscript or rscript_for('dating'),script,settings,ctx.path])
    output = ctx.path/'time_tree.nwk'
    tree_input(ctx, output, ultrametric=True)
    details = json.loads((ctx.path/'chronos.json').read_text())
    provenance = ctx.path/'provenance.json'
    dump(provenance,dict(scope=scope,time_unit=data['time_unit'],method='ape::chronos',calibrations=data['calibrations'],branch_length_units=branch_length_units, settings=dict(smoothing=smoothing,model=model,seed=seed), diagnostics=details, time_tree_sha256=ctx.inputs[str(output.resolve())], limitations=['Point estimate only; no posterior credible intervals','Calibration sources supplied by analyst; not independently verified','Root placement supplied by analyst']))
    ctx.metrics.update(details)
    return dict(time_tree=str(output),provenance=str(provenance),node_ages=str(ctx.path/'node_ages.tsv'))


@tool('families.evolution', ['counts','tree','provenance','scope'], ['threads','max_family_size','lambda_value'], ['changes','family_results','counts','filter_report'], 'CAFE5 扩张收缩；核对树与计数物种、时间单位和校准元数据')
def evolution(ctx, counts, tree, provenance, scope, threads=2, max_family_size=100, lambda_value=None):
    positive(threads,'threads',True)
    positive(max_family_size,'max_family_size',True)
    tree_file, phy = tree_input(ctx,tree,True)
    metadata = json.loads(ctx.input(provenance).read_text())
    if scope not in {'demo','research'} or metadata.get('scope') != scope or metadata.get('time_unit') not in ({'years','Ma','artificial_units'} if scope=='demo' else {'years','Ma'}) or metadata.get('time_tree_sha256') != ctx.inputs[str(tree_file)]:
        raise ValueError('Tree provenance must match its SHA256, scope and real-time units')
    if not metadata.get('calibrations') or (scope=='research' and any(c.get('kind')!='empirical' or not c.get('source') for c in metadata['calibrations'])):
        raise ValueError('Research CAFE requires documented empirical calibrations')
    header, rows = read_table(ctx.input(counts))
    if not header or header[0]!='Orthogroup':
        raise ValueError('Expected OrthoFinder count matrix')
    species = [key for key in header if key not in {'Orthogroup','Total'}]
    if set(species) != {tip.name for tip in phy.get_terminals()}:
        raise ValueError('Tree tips and count matrix species differ')
    root_sets = [{tip.name for tip in node.get_terminals()} for node in phy.root.clades]
    kept = []
    excluded = []
    seen = set()
    for row in rows:
        family = row['Orthogroup']
        values = {s:int(row[s]) for s in species}
        if family in seen or min(values.values())<0:
            raise ValueError('Duplicate family or negative counts')
        seen.add(family)
        reason = 'max_family_size' if max(values.values())>max_family_size else ('absent_in_root_daughter_clade' if not all(any(values[s]>0 for s in group) for group in root_sets) else None)
        if reason:
            excluded.append([family,reason])
        else:
            kept.append(['null',family,*[values[s] for s in species]])
    if not kept:
        raise ValueError('No root-present families remain after filtering')
    table = ctx.path/'cafe_counts.tsv'
    write_table(table,['Desc','Family ID',*species],kept)
    filters = ctx.path/'excluded_families.tsv'
    write_table(filters,['Orthogroup','reason'],excluded)
    output = ctx.path/'cafe'
    command = ['cafe5','-i',table,'-t',tree_file,'-c',threads,'-P','0.05','-o',output]
    if lambda_value is not None:
        positive(lambda_value,'lambda_value')
        command += ['-l',lambda_value]
    ctx.command(command)
    _, results = read_table(output/'Base_family_results.txt')
    if (len(results)!=len(kept) or {row.get('#FamilyID') for row in results}!={row[1] for row in kept}
            or any(not math.isfinite(float(row['pvalue'])) or not 0<=float(row['pvalue'])<=1 for row in results)):
        raise RuntimeError('Invalid CAFE family results')
    ctx.metrics.update(kept_families=len(kept), excluded_families=len(excluded),lambda_estimated=lambda_value is None, scope=scope, time_unit=metadata['time_unit'])
    return dict(changes=str(output/'Base_change.tab'),family_results=str(output/'Base_family_results.txt'), counts=str(table),filter_report=str(filters))


@tool('families.select', ['changes','family_results','node','direction'], ['fdr'], ['families','summary'], '按 CAFE 精确节点列筛选变化；显著性采用家族整体 p 值的 BH 校正')
def select(ctx, changes, family_results, node, direction, fdr=0.05):
    header, rows = read_table(ctx.input(changes))
    _, results = read_table(ctx.input(family_results))
    if node not in header[1:] or direction not in {'expansion','contraction'} or isinstance(fdr,bool) or not isinstance(fdr,(int,float)) or not 0<fdr<=1:
        raise ValueError('Specify an exact CAFE node column, expansion/contraction, and 0<fdr<=1')
    identifiers = [row['#FamilyID'] for row in results]
    values = [float(row['pvalue']) for row in results]
    if len(set(identifiers)) != len(identifiers) or any(not math.isfinite(p) or not 0<=p<=1 for p in values):
        raise ValueError('Invalid family p-values')
    by_family = dict(zip(identifiers, zip(values,bh(values))))
    if set(row['FamilyID'] for row in rows) != set(identifiers) or len(rows)!=len(identifiers):
        raise ValueError('CAFE changes and p-values must contain the same unique families')
    selected = []
    for row in rows:
        delta = int(row[node])
        p,q = by_family[row['FamilyID']]
        if q<=fdr and (delta>0 if direction=='expansion' else delta<0):
            selected.append([row['FamilyID'],node,delta,p,q])
    output = ctx.path/'families.tsv'
    write_table(output,['Orthogroup','node','copy_change','family_pvalue','family_BH_qvalue'],selected)
    summary = ctx.path/'summary.json'
    ctx.metrics.update(selected=len(selected), tested_families=len(values), node=node,direction=direction, interpretation='Branch copy change among globally significant families; NOT branch-specific significance')
    dump(summary,ctx.metrics)
    return dict(families=str(output),summary=str(summary))


@tool('annotation.eggnog', ['proteins','database'], ['threads'], ['annotations','gene_go'], 'eggNOG-mapper DIAMOND 全注释；输出输入蛋白 ID 对应的 GO 映射')
def annotate(ctx, proteins, database, threads=2):
    positive(threads,'threads',True)
    proteins = ctx.input(proteins)
    database = Path(database).resolve(strict=True)
    for name in ['eggnog.db','eggnog.taxa.db','eggnog.taxa.db.traverse.pkl','eggnog_proteins.dmnd']:
        if not (database/name).is_file():
            raise ValueError(f'Missing database component: {name}')
    for name in ['manifest.json','source-manifest.json','prepared.json']:
        if (database/name).exists():
            ctx.input(database/name)
    ctx.metrics['database_components'] = {name:(database/name).stat().st_size for name in ['eggnog.db','eggnog.taxa.db','eggnog.taxa.db.traverse.pkl','eggnog_proteins.dmnd']}
    ctx.command(['emapper.py','-i',proteins,'--data_dir',database,'--cpu',threads,'--sensmode','sensitive','--dmnd_iterate','yes','--evalue','0.001','-o','annotation','--output_dir',ctx.path])
    annotations = ctx.path/'annotation.emapper.annotations'
    header = None
    pairs = set()
    count = 0
    for line in annotations.read_text().splitlines():
        if line.startswith('#query\t'):
            header = line.lstrip('#').split('\t')
        elif line and not line.startswith('#'):
            if header is None:
                raise ValueError('Missing eggNOG column header')
            row = dict(zip(header,line.split('\t')))
            count += 1
            pairs.update((row['query'],go) for go in row['GOs'].split(',') if go.startswith('GO:'))
    output = ctx.path/'gene_go.tsv'
    write_table(output,['gene','GO'],sorted(pairs))
    ctx.metrics.update(annotation_rows=count, gene_go_pairs=len(pairs), gene_id_namespace='input FASTA IDs; keep each species separate')
    return dict(annotations=str(annotations),gene_go=str(output))


@tool('families.genes', ['orthogroups','families','species'], [], ['genes','background'], '将候选家族映射到一个现生物种的基因，背景为其全部已分组基因')
def genes(ctx, orthogroups, families, species):
    header, rows = read_table(ctx.input(orthogroups))
    _, chosen = read_table(ctx.input(families))
    if species not in header or species=='Orthogroup':
        raise ValueError('Select one exact species column from Orthogroups.tsv')
    selected = {row['Orthogroup'] for row in chosen}
    if not selected <= {row['Orthogroup'] for row in rows}:
        raise ValueError('Selected families missing from orthogroups')
    foreground, background = set(),set()
    for row in rows:
        ids = {s.strip() for s in row[species].split(',') if s.strip()}
        background.update(ids)
        if row['Orthogroup'] in selected:
            foreground.update(ids)
    for name,ids in [('genes',foreground),('background',background)]:
        (ctx.path/(name+'.txt')).write_text(''.join(g+'\n' for g in sorted(ids)))
    ctx.metrics.update(species=species,foreground=len(foreground), background=len(background), background_definition='All genes assigned to orthogroups in this species; unassigned genes excluded')
    return dict(genes=str(ctx.path/'genes.txt'),background=str(ctx.path/'background.txt'))


@tool('enrichment.go', ['genes','background','gene_go'], ['min_term_size'], ['enrichment','summary'], '单物种基因层面单侧超几何检验与 BH；仅测试显式映射 GO，不传播祖先')
def enrichment(ctx, genes, background, gene_go, min_term_size=1):
    positive(min_term_size,'min_term_size',True)
    foreground = {s.strip() for s in ctx.input(genes).read_text().splitlines() if s.strip()}
    universe = {s.strip() for s in ctx.input(background).read_text().splitlines() if s.strip()}
    if not foreground or not universe or not foreground<=universe:
        raise ValueError('Nonempty foreground must be a subset of an explicit nonempty background')
    header, pairs = read_table(ctx.input(gene_go))
    if header != ['gene','GO']:
        raise ValueError('gene_go must have gene and GO columns')
    terms = {}
    annotated = set()
    for row in pairs:
        if not row['GO'].startswith('GO:'):
            raise ValueError('Invalid GO identifier')
        if row['gene'] in universe:
            terms.setdefault(row['GO'],set()).add(row['gene'])
            annotated.add(row['gene'])
    output_rows = []
    for term, members in sorted(terms.items()):
        if len(members)>=min_term_size:
            hits = foreground & members
            p = float(hypergeom.sf(len(hits)-1,len(universe),len(members),len(foreground)))
            output_rows.append([term,len(hits),len(foreground),len(members),len(universe),p,','.join(sorted(hits))])
    if not output_rows:
        raise ValueError('No mapped terms meet min_term_size; check gene ID namespace')
    qvalues = bh([row[5] for row in output_rows])
    output = ctx.path/'enrichment.tsv'
    write_table(output,['GO','foreground_hits','foreground_size','background_hits','background_size','pvalue','genes','BH_qvalue'],[row+[q] for row,q in zip(output_rows,qvalues)])
    summary = ctx.path/'summary.json'
    ctx.metrics.update(foreground=len(foreground),background=len(universe), tested_terms=len(output_rows),unmapped_foreground=len(foreground-annotated),unmapped_background=len(universe-annotated), ontology_propagation=False, statistical_unit='gene',background_policy='All supplied background genes, including unmapped genes', limitations='Explicit eggNOG GO mappings only; no ontology propagation, GO term names or GO hierarchy correction')
    dump(summary,ctx.metrics)
    return dict(enrichment=str(output),summary=str(summary))
