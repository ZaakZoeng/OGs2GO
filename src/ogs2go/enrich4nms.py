"""Deterministic, single-species OG GO over-representation analysis.

Only the selected species' proteins contribute annotations. Explicit GO mappings
are used without ancestor propagation; see docs/enrich4nms.md for the contract.
"""
import csv
import html
import math
from pathlib import Path
import platform
import re
import sys
from collections import defaultdict
import json
import subprocess
import tempfile

import scipy
from scipy.stats import hypergeom

from .core import dump, sha256, tool, rscript_for
from .tools import bh, write_table


def _table(path, stream=False):
    if stream:
        with Path(path).open(encoding='utf-8-sig') as source:
            header = next(csv.reader(source, delimiter='\t'), [])
        def records():
            with Path(path).open(encoding='utf-8-sig', newline='') as source:
                yield from csv.DictReader(source, delimiter='\t')
        return header, records()
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f'Missing or duplicate table header: {path}')
        return reader.fieldnames, list(reader)


def _ids(path):
    lines = Path(path).read_text(encoding='utf-8-sig').splitlines()
    if not lines:
        return set()
    if lines[0].split('\t')[0] in {'og_id', 'Orthogroup'}:
        lines = lines[1:]
    values = [line.split('\t')[0].strip() for line in lines if line.strip()]
    return set(values)


def map_proteins_to_ogs(*, proteins, species, orthogroups, protein_ids):
    """Resolve original or prepared IDs through the explicit run ID table.

    Returns one audit row per unique input ID and the full species OG universe.
    No gene-symbol, accession-suffix, or fuzzy matching is performed.
    """
    header, members = _table(orthogroups)
    if 'Orthogroup' not in header or species not in header:
        raise ValueError('Expected OrthoFinder table and selected species column')
    assigned, background = {}, set()
    for row in members:
        for protein in filter(None, (v.strip() for v in row[species].split(','))):
            if protein in assigned and assigned[protein] != row['Orthogroup']:
                raise ValueError('Protein belongs to multiple OGs: '+protein)
            assigned[protein] = row['Orthogroup']
            background.add(row['Orthogroup'])
    header, ids = _table(protein_ids)
    if not {'species','query_id','original_id'} <= set(header):
        raise ValueError('Expected species/query_id/original_id ID mapping')
    lookup = defaultdict(set)
    for row in ids:
        if row['species'] == species:
            lookup[row['original_id']].add(row['query_id'])
            lookup[row['query_id']].add(row['query_id'])
    audit = []
    for value in sorted(set(proteins)):
        candidates = lookup.get(value, set())
        if len(candidates) > 1:
            raise ValueError('Ambiguous protein ID: '+value)
        query = next(iter(candidates), '')
        og = assigned.get(query, '')
        audit.append(dict(input_protein=value, query_id=query, og_id=og,
            status='mapped' if og else 'present_unassigned' if query else 'not_in_species_proteome'))
    return audit, background


def _ontology(path):
    terms, aliases, current = {}, {}, None
    version = None
    for line in Path(path).read_text(encoding='utf-8').splitlines():
        if line.startswith('data-version: '):
            version = line.split(': ', 1)[1]
        if line.startswith('['):
            current = {} if line == '[Term]' else None
        elif current is not None and ': ' in line:
            key, value = line.split(': ', 1)
            if key == 'id':
                terms[value] = current
            current.setdefault(key, []).append(value)
    if not terms:
        raise ValueError('No GO terms in ontology')
    for term, data in terms.items():
        for alias in data.get('alt_id', []):
            aliases[alias] = term

    def canonical(term):
        seen = set()
        while True:
            term = aliases.get(term, term)
            if term in seen or term not in terms:
                return None
            seen.add(term)
            data = terms[term]
            if data.get('is_obsolete') != ['true']:
                return term if data.get('name') and data.get('namespace') else None
            replacements = data.get('replaced_by', [])
            if len(replacements) != 1:
                return None
            term = replacements[0].split()[0]
    return terms, canonical, version


def _plot(path, rows, summary, top_n, significant_only=True):
    selected = ([r for r in rows if r.get('significant', r['BH_qvalue'] <= summary['alpha'])] if significant_only else rows)[:top_n]
    height = max(220, 135 + 29 * len(selected))
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1250" height="{height}" viewBox="0 0 1250 {height}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="Arial,sans-serif" fill="#172b4d">',
           f'<text x="24" y="30" font-size="20">{html.escape(summary["species"])}: OG {summary.get("analysis_type", "GO")} over-representation</text>',
           f'<text x="24" y="55" font-size="13">Effective target {summary["effective_foreground"]}; background {summary["effective_background"]}; BH FDR {summary["alpha"]}; '+('significant terms only' if significant_only else 'exploratory top tested terms; significance is not implied')+'</text>']
    if not selected:
        svg.append(f'<text x="24" y="110">{html.escape(summary["analysis_status"])}</text>')
    else:
        max_ratio = max((r['GeneRatio'] for r in selected), default=0) or 1.0
        svg.append('<text x="720" y="85">Target OG fraction (x); hits (size); -log10(BH q) (color)</text>')
        for i, row in enumerate(selected):
            y = 112 + i * 29
            name = row['Description']
            label = row['GO'] + ' ' + (name[:78] + '…' if len(name) > 79 else name)
            x = 740 + 330 * row['GeneRatio'] / max_ratio
            score = min(12, -math.log10(max(row['BH_qvalue'], 1e-300)))
            color = f'rgb({int(50+180*score/12)},70,{int(210-150*score/12)})'
            svg.extend([f'<text x="24" y="{y+4}" font-size="12">{html.escape(label)}</text>',
                        f'<line x1="740" x2="1070" y1="{y}" y2="{y}" stroke="#e8edf3"/>',
                        f'<circle cx="{x:.3f}" cy="{y}" r="{3+math.sqrt(row["foreground_hits"]):.3f}" fill="{color}"><title>{html.escape(str(row))}</title></circle>',
                        f'<text x="1100" y="{y+4}" font-size="12">q={row["BH_qvalue"]:.3g}; n={row["foreground_hits"]}</text>'])
        svg.append(f'<text x="740" y="{height-10}" font-size="12">0</text><text x="1050" y="{height-10}" font-size="12">{max_ratio:.3f}</text>')
    svg.append('</g></svg>')
    path.write_text('\n'.join(svg)+'\n', encoding='utf-8')


def _run_ora(*, species, orthogroups, gene_go, foreground_ogs,
               background_ogs, go_obo, output_dir, min_term_size=10,
               max_term_size=500, alpha=0.05,
               unannotated_policy='exclude_and_report', top_n=30,
               analysis_type='GO', kegg_links=None, kegg_names=None,
               backend='clusterProfiler', qvalue_cutoff=0.05,
               rscript=None):
    """Run OG ORA and return artifact paths. output_dir must not already exist.

    Inputs: OrthoFinder Orthogroups.tsv (or species_id/protein_id/og_id long
    table), gene/GO TSV (or species_id/protein_id/go_id), OG lists, GO OBO.
    Empty targets are valid. Unknown OGs and targets outside background fail.
    Species-absent OGs are excluded from both lists with an audit trail.
    """
    for value, name in [(min_term_size, 'min_term_size'), (max_term_size, 'max_term_size'), (top_n, 'top_n')]:
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f'{name} must be a positive integer')
    if max_term_size < min_term_size or isinstance(alpha, bool) or not isinstance(alpha, (int, float)) or not 0 < alpha <= 1:
        raise ValueError('Invalid term size range or alpha')
    if unannotated_policy not in {'exclude_and_report', 'include'}:
        raise ValueError('Invalid unannotated_policy')
    if backend not in {'clusterProfiler','python_reference'} or not 0 < qvalue_cutoff <= 1:
        raise ValueError('Invalid backend or qvalue_cutoff')
    sources = {name: Path(value).resolve(strict=True) for name, value in dict(
        orthogroups=orthogroups, gene_go=gene_go, foreground_ogs=foreground_ogs,
        background_ogs=background_ogs, **({'go_obo': go_obo} if analysis_type == 'GO' else {})).items()}
    header, members = _table(sources['orthogroups'])
    protein_og, known, present = {}, set(), set()

    def add(protein, og):
        if not protein or not og:
            raise ValueError('Empty protein or OG identifier')
        if protein in protein_og and protein_og[protein] != og:
            raise ValueError(f'Protein assigned to multiple OGs: {protein}')
        protein_og[protein] = og
        present.add(og)

    if {'species_id', 'protein_id', 'og_id'} <= set(header):
        if species not in {r['species_id'] for r in members}:
            raise ValueError(f'Unknown species: {species}')
        for row in members:
            known.add(row['og_id'])
            if row['species_id'] == species:
                add(row['protein_id'], row['og_id'])
    else:
        if 'Orthogroup' not in header or species not in header or species == 'Orthogroup':
            raise ValueError('Expected OrthoFinder table or species_id/protein_id/og_id table')
        for row in members:
            og = row['Orthogroup']
            if not og or og in known:
                raise ValueError('Duplicate or empty OG identifier')
            known.add(og)
            for protein in row[species].split(','):
                if protein.strip():
                    add(protein.strip(), og)
    target, background = _ids(sources['foreground_ogs']), _ids(sources['background_ogs'])
    if not background or not target <= background or not background <= known:
        raise ValueError('Require nonempty known background and foreground subset of background')
    if analysis_type == 'GO':
        terms, canonical, ontology_version = _ontology(sources['go_obo'])
        header, annotations = _table(sources['gene_go'], stream=True)
    else:
        sources.update(kegg_links=Path(kegg_links).resolve(strict=True), kegg_names=Path(kegg_names).resolve(strict=True))
        terms, ko_paths = {}, defaultdict(set)
        for line in sources['kegg_names'].read_text().splitlines():
            term, name = line.split('\t', 1)
            term = term.removeprefix('path:')
            if not re.fullmatch(r'ko\d{5}', term): raise ValueError('Invalid KEGG pathway identifier')
            terms[term] = dict(name=[name], namespace=['KEGG_pathway'])
        for line in sources['kegg_links'].read_text().splitlines():
            pathway, ko = line.split('\t')
            pathway = pathway.removeprefix('path:')
            if pathway in terms: ko_paths[ko.removeprefix('ko:')].add(pathway)
        if not terms or not ko_paths: raise ValueError('Empty KEGG reference mapping')
        ontology_version = 'KEGG snapshot; see input hashes'
        with sources['gene_go'].open(encoding='utf-8-sig') as source:
            header_line = next((line.lstrip('#') for line in source if line.startswith('#query\t') or line.startswith('query\t')), None)
        if header_line is None: raise ValueError('Expected eggNOG annotations with query and KEGG_ko')
        header = header_line.rstrip('\r\n').split('\t')
        if 'KEGG_ko' not in header: raise ValueError('Missing KEGG_ko')
        def emapper_rows():
            with sources['gene_go'].open(encoding='utf-8-sig') as source:
                for line in source:
                    if line.startswith('#') or line.startswith('query\t') or not line.strip(): continue
                    yield dict(zip(header, line.rstrip('\r\n').split('\t')))
        annotations = emapper_rows()
        canonical = lambda term: term
    if analysis_type == 'KEGG':
        protein_col, go_col = 'query', 'KEGG_ko'
    elif {'protein_id', 'go_id'} <= set(header):
        protein_col, go_col = 'protein_id', 'go_id'
    elif {'gene', 'GO'} <= set(header):
        protein_col, go_col = 'gene', 'GO'
    else:
        raise ValueError('Expected gene/GO or protein_id/go_id annotation columns')
    evidence = defaultdict(set)
    invalid, migrations = set(), set()
    matched_proteins = set()
    for row in annotations:
        if 'species_id' in header and row['species_id'] != species:
            continue
        protein, raw = row[protein_col], row[go_col]
        if protein not in protein_og:
            continue
        matched_proteins.add(protein)
        if analysis_type == 'KEGG':
            for ko in raw.split(','):
                ko = ko.removeprefix('ko:')
                if ko in {'', '-'}: continue
                if not re.fullmatch(r'K\d{5}', ko):
                    invalid.add(ko)
                    continue
                if ko not in ko_paths: invalid.add(ko)
                for pathway in ko_paths.get(ko, []):
                    evidence[(protein_og[protein], pathway)].add(protein)
            continue
        if not re.fullmatch(r'GO:\d{7}', raw):
            invalid.add(raw)
            continue
        term = canonical(raw)
        if term is None:
            invalid.add(raw)
            continue
        if term != raw:
            migrations.add((raw, term))
        evidence[(protein_og[protein], term)].add(protein)
    annotated = {og for og, term in evidence}
    eligible_background, eligible_target = background & present, target & present
    effective_bg, effective_fg = eligible_background, eligible_target
    if unannotated_policy == 'exclude_and_report':
        effective_bg = effective_bg & annotated
        effective_fg = effective_fg & annotated
    term_members = defaultdict(set)
    for og, term in evidence:
        if og in effective_bg:
            term_members[term].add(og)
    results = []
    for term, ogs in (sorted(term_members.items()) if backend == 'python_reference' else []):
        if min_term_size <= len(ogs) <= max_term_size:
            hits = effective_fg & ogs
            n, N, K, k = len(effective_fg), len(effective_bg), len(ogs), len(hits)
            p = float(hypergeom.sf(k-1, N, K, n)) if n else 1.0
            results.append(dict(GO=term, Description=terms[term]['name'][0],
                namespace=terms[term]['namespace'][0], foreground_hits=k,
                foreground_size=n, background_hits=K, background_size=N,
                GeneRatio=k/n if n else 0.0, BgRatio=K/N,
                FoldEnrichment=(k/n)/(K/N) if n else 0.0,
                pvalue=p, og_ids=','.join(sorted(hits))))
    for row, q in zip(results, bh([r['pvalue'] for r in results])):
        row['BH_qvalue'] = q
    backend_metadata, session_info = {}, ''
    if backend == 'clusterProfiler':
        with tempfile.TemporaryDirectory(prefix='enrich4nms-') as temporary:
            tmp = Path(temporary)
            write_table(tmp/'mapping.tsv',['term','gene'],[(term,og) for term,ogs in sorted(term_members.items()) for og in sorted(ogs)])
            write_table(tmp/'names.tsv',['term','name'],[(term,terms[term]['name'][0]) for term in sorted(term_members)])
            for name, values in [('target',effective_fg),('background',effective_bg)]:
                (tmp/name).write_text(''.join(x+'\n' for x in sorted(values)))
            cfg = dict(mapping=str(tmp/'mapping.tsv'),names=str(tmp/'names.tsv'),target=str(tmp/'target'),
                background=str(tmp/'background'),output=str(tmp/'result.tsv'),session=str(tmp/'session.txt'),metadata=str(tmp/'metadata.json'),
                include_unannotated=unannotated_policy=='include',min_size=min_term_size,max_size=max_term_size,
                alpha=alpha,qvalue_cutoff=qvalue_cutoff)
            dump(tmp/'config.json',cfg)
            process = subprocess.run([str(rscript or rscript_for('enrichment')),str(Path(__file__).with_suffix('.R')),str(tmp/'config.json')],capture_output=True,text=True)
            if process.returncode:
                raise RuntimeError('clusterProfiler backend failed: '+process.stderr[-4000:])
            backend_metadata = json.loads((tmp/'metadata.json').read_text())
            session_info = (tmp/'session.txt').read_text()
            _, native = _table(tmp/'result.tsv') if (tmp/'result.tsv').stat().st_size > 3 else ([],[])
            results = []
            for row in native:
                k = int(row['Count']); K = int(row['BgRatio'].split('/')[0])
                n, N = len(effective_fg),len(effective_bg)
                if int(row['GeneRatio'].split('/')[1]) != n or int(row['BgRatio'].split('/')[1]) != N:
                    raise RuntimeError('clusterProfiler changed the explicitly configured OG denominators')
                results.append(dict(GO=row['ID'],Description=row['Description'],namespace=terms[row['ID']]['namespace'][0],
                    foreground_hits=k,foreground_size=n,background_hits=K,background_size=N,
                    GeneRatio=k/n,BgRatio=K/N,FoldEnrichment=(k/n)/(K/N),pvalue=float(row['pvalue']),
                    BH_qvalue=float(row['p.adjust']),qvalue=None if row['qvalue']=='NA' else float(row['qvalue']),
                    significant=row['significant']=='TRUE',og_ids=','.join(sorted(row['geneID'].split('/')))))
    results.sort(key=lambda r: (r['BH_qvalue'], r['pvalue'], r['GO']))
    significant = [r for r in results if r.get('significant',r['BH_qvalue'] <= alpha)]
    status = ('empty_foreground' if not target else 'no_effective_background' if not effective_bg
              else 'no_effective_foreground' if not effective_fg else 'no_testable_terms' if not results
              else 'significant_terms' if significant else 'no_significant_terms')
    summary = dict(analysis_status=status, analysis_type=analysis_type, species=species, statistical_unit='OG',
        annotation_rule='union of selected species proteins; each OG-term counted once',
        ontology_propagation=False, ontology_version=ontology_version,
        unannotated_policy=unannotated_policy, min_term_size=min_term_size,
        max_term_size=max_term_size, alpha=alpha, p_adjust_method='BH',
        correction_family=f'All size-eligible {analysis_type} terms in effective background, including zero target hits; namespaces pooled',
        input_foreground=len(target), input_background=len(background),
        species_present_foreground=len(eligible_target), species_present_background=len(eligible_background),
        annotated_foreground=len(eligible_target & annotated), annotated_background=len(eligible_background & annotated),
        effective_foreground=len(effective_fg), effective_background=len(effective_bg),
        species_proteins=len(protein_og), annotation_matched_proteins=len(matched_proteins),
        tested_terms=len(results), significant_terms=len(significant), invalid_GO_ids=sorted(invalid),
        migrated_GO_ids=[list(x) for x in sorted(migrations)],
        input_sha256={k: sha256(v) for k, v in sources.items()},
        input_paths={k: str(v) for k, v in sources.items()},
        source_sha256={p.name: sha256(p) for p in [Path(__file__), Path(__file__).with_name('tools.py')]},
        versions=dict(python=platform.python_version(), scipy=scipy.__version__),
        limitations=['Predicted GO annotations; absence of annotation is not absence of function',
                     'Union annotation can favor larger OGs; evaluate sensitivity before biological interpretation',
                     'No ancestor propagation or GO redundancy reduction; ID mapping is exact'])
    summary.update(backend=backend,qvalue_cutoff=qvalue_cutoff,backend_metadata=backend_metadata)
    if backend == 'clusterProfiler':
        summary['correction_family'] = backend_metadata['correction_family']
        summary['source_sha256']['enrich4nms.R'] = sha256(Path(__file__).with_suffix('.R'))
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=False)
    if session_info: (output/'R-sessionInfo.txt').write_text(session_info)
    paths = {name: output / file for name, file in dict(
        enrichment='go_enrichment_all.tsv', significant='go_enrichment_significant.tsv',
        og_go='og_go.tsv', evidence='og_go_evidence.tsv', sets='og_sets.tsv',
        summary='summary.json', plot='go_dotplot.svg', overview='go_tested_terms.svg', report='report.html').items()}
    if analysis_type == 'KEGG':
        paths = {k: p.with_name(p.name.replace('go_', 'kegg_').replace('og_go', 'og_kegg')) for k,p in paths.items()}
    columns = ['GO','Description','namespace','foreground_hits','foreground_size','background_hits',
               'background_size','GeneRatio','BgRatio','FoldEnrichment','pvalue','BH_qvalue','og_ids']
    if backend == 'clusterProfiler': columns += ['qvalue','significant']
    for key, rows in [('enrichment', results), ('significant', significant)]:
        write_table(paths[key], columns, [[r[c] for c in columns] for r in rows])
    write_table(paths['og_go'], ['og_id','go_id'], sorted(evidence))
    write_table(paths['evidence'], ['og_id','go_id','protein_id'],
                [(og, term, protein) for (og, term), proteins in sorted(evidence.items()) for protein in sorted(proteins)])
    write_table(paths['sets'], ['og_id','is_target','present_in_species','has_GO','in_effective_background','in_effective_foreground','reason'],
                [(og, int(og in target), int(og in present), int(og in annotated), int(og in effective_bg), int(og in effective_fg),
                  'absent_in_species' if og not in present else 'no_valid_GO' if og not in annotated else 'included') for og in sorted(background)])
    dump(paths['summary'], summary)
    _plot(paths['plot'], results, summary, top_n)
    _plot(paths['overview'], results, summary, top_n, significant_only=False)
    links = ''.join(f'<li><a href="{p.name}">{html.escape(p.name)}</a></li>' for k,p in paths.items() if k != 'report')
    paths['report'].write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Enrich4NMS</title>'
        '<style>body{font:16px Arial;max-width:1300px;margin:32px auto}pre{white-space:pre-wrap}img{width:100%}</style>'
        f'<h1>Enrich4NMS: {html.escape(species)}</h1><p>{status}</p>'
        '<p>Single-species protein evidence; OG units; one-sided hypergeometric test; BH correction. '
        'Only significant terms are plotted. No significant result is a valid outcome.</p>'
        '<img src="go_dotplot.svg" alt="GO enrichment dotplot">'
        '<h2>Exploratory top tested terms</h2><p>This overview includes nonsignificant terms and does not imply enrichment.</p>'
        '<img src="go_tested_terms.svg" alt="Exploratory tested terms">'
        f'<ul>{links}</ul><pre>{html.escape(__import__("json").dumps(summary, indent=2, ensure_ascii=False))}</pre></html>\n', encoding='utf-8')
    if analysis_type == 'KEGG':
        for key in ['enrichment', 'significant']:
            content = paths[key].read_text()
            paths[key].write_text(content.replace('GO\t', 'pathway_id\t', 1))
        for key in ['og_go','evidence']:
            paths[key].write_text(paths[key].read_text().replace('go_id', 'pathway_id', 1))
        paths['report'].write_text(paths['report'].read_text().replace('GO', 'KEGG').replace('go_', 'kegg_'))
        paths['sets'].write_text(paths['sets'].read_text().replace('has_GO', 'has_pathway').replace('no_valid_GO', 'no_valid_pathway'))
        summary['invalid_KO_ids'] = summary.pop('invalid_GO_ids')
        summary.pop('migrated_GO_ids')
        summary['limitations'] = ['KO and pathway membership predicted from selected species proteins',
            'Union annotations may favor larger OGs', 'No pathway activity or completeness inference']
        dump(paths['summary'], summary)
        report_text = paths['report'].read_text()
        start, end = report_text.index('<pre>'), report_text.index('</pre>')
        report_text = report_text[:start] + '<pre>' + html.escape(__import__('json').dumps(summary, indent=2)) + report_text[end:]
        paths['report'].write_text(report_text)
    return {k: str(v) for k,v in paths.items()}


def Enrich4NMS(*, analyses=('GO',), annotations=None, kegg_links=None, kegg_names=None,
               go_obo=None, **kwargs):
    """GO (backward compatible), KEGG, or both; defaults from config/databases.json.

    KEGG uses raw eggNOG annotations and projects protein -> KO -> pathway -> OG.
    GO and KEGG use separate annotation backgrounds and separate BH families.
    """
    import json
    analyses = (analyses,) if isinstance(analyses, str) else tuple(analyses)
    if not analyses or len(set(analyses)) != len(analyses) or set(analyses)-{'GO','KEGG'}:
        raise ValueError('analyses must contain GO and/or KEGG without duplicates')
    root = Path(__file__).resolve().parents[2]
    config_file = root/'config/databases.json'
    config = json.loads(config_file.read_text()).get('enrichment', {}) if config_file.exists() else {}
    def reference(value, key):
        if value is not None: return value
        if key not in config: raise ValueError('Missing reference '+key+'; run update_enrichment_databases.py')
        path = root/config[key].replace('\\', '/')
        manifest = json.loads((root/config['manifest'].replace('\\', '/')).read_text())
        if sha256(path) != manifest['files'][path.name]['sha256']: raise ValueError('Reference checksum mismatch: '+str(path))
        return path
    if 'KEGG' in analyses and annotations is None: raise ValueError('KEGG requires annotations (raw eggNOG TSV)')
    if 'GO' in analyses and 'gene_go' not in kwargs: raise ValueError('GO requires gene_go TSV')
    if 'GO' not in analyses: kwargs.setdefault('gene_go', annotations)
    refs = dict(go_obo=reference(go_obo,'go_obo') if 'GO' in analyses else None)
    if 'KEGG' in analyses:
        refs.update(kegg_links=reference(kegg_links,'kegg_links'), kegg_names=reference(kegg_names,'kegg_names'))
    if analyses == ('GO',): return _run_ora(**kwargs, **refs)
    output = Path(kwargs.pop('output_dir')).resolve()
    output.mkdir(parents=True, exist_ok=False)
    results = {}
    for mode in analyses:
        args = dict(kwargs)
        if mode == 'KEGG': args['gene_go'] = annotations
        results[mode] = _run_ora(**args, **refs, analysis_type=mode, output_dir=output/mode.lower())
    report = output/'report.html'
    report.write_text('<!doctype html><meta charset="utf-8"><h1>Enrich4NMS GO / KEGG</h1>'+
        '<p>OG units; separate annotation backgrounds and BH correction per analysis.</p>'+''.join(
        f'<p><a href="{mode.lower()}/report.html">{mode} report</a></p>' for mode in analyses))
    results['report'] = str(report)
    return results


enrich4nms = Enrich4NMS


@tool('enrichment.nms', ['species','orthogroups','gene_go','foreground_ogs','background_ogs','go_obo'],
      ['min_term_size','max_term_size','alpha','unannotated_policy','top_n','qvalue_cutoff','rscript','backend'],
      ['enrichment','significant','og_go','evidence','sets','summary','plot','overview','report'],
      'Enrich4NMS: 指定物种蛋白注释汇总到项目 OG，单侧超几何 GO ORA 与 BH 校正')
def enrichment_nms(ctx, **params):
    for key in ['orthogroups','gene_go','foreground_ogs','background_ogs','go_obo']:
        params[key] = str(ctx.input(params[key]))
    artifacts = Enrich4NMS(**params, output_dir=ctx.path/'result')
    import json
    ctx.metrics.update(json.loads(Path(artifacts['summary']).read_text(encoding='utf-8')))
    return artifacts


@tool('enrichment.nms.multi', ['species','orthogroups','foreground_ogs','background_ogs','annotations'],
      ['gene_go','go_obo','kegg_links','kegg_names','analyses','min_term_size','max_term_size','alpha','unannotated_policy','top_n','qvalue_cutoff','rscript','backend'],
      ['report','results'], 'Enrich4NMS GO/KEGG OG ORA; default references from database configuration')
def enrichment_nms_multi(ctx, **params):
    import json
    for key in ['orthogroups','foreground_ogs','background_ogs','annotations','gene_go','go_obo','kegg_links','kegg_names']:
        if params.get(key) is not None: params[key] = str(ctx.input(params[key]))
    params.setdefault('analyses', ['GO','KEGG'])
    artifacts = Enrich4NMS(**params, output_dir=ctx.path/'result')
    result_file = ctx.path/'results.json'
    dump(result_file, artifacts)
    for mode in params['analyses'] if not isinstance(params['analyses'], str) else [params['analyses']]:
        entry = artifacts if params['analyses'] in [('GO',), ['GO'], 'GO'] else artifacts[mode]
        ctx.metrics[mode] = json.loads(Path(entry['summary']).read_text())
    return dict(report=artifacts['report'], results=str(result_file))
