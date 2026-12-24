"""Fetch current official GO/KEGG snapshots; activate only after validation."""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import re
import urllib.request
import time

ROOT = Path(__file__).resolve().parents[1]
folder = ROOT/'databases/enrichment'/datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
urls = {'go.obo':'https://purl.obolibrary.org/obo/go.obo',
        'ko_pathway_link.txt':'https://rest.kegg.jp/link/ko/pathway',
        'ko_pathway_list.txt':'https://rest.kegg.jp/list/pathway/ko',
        'kegg_info.txt':'https://rest.kegg.jp/info/kegg'}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--go-only', action='store_true', help='Download the GO ontology without KEGG tables')
args = parser.parse_args()
folder.mkdir(parents=True, exist_ok=False)
if args.go_only:
    urls = {'go.obo':urls['go.obo']}
manifest = {'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(), 'files':{}}
for name, url in urls.items():
    print('Downloading', name, url, flush=True)
    time.sleep(.5)
    with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent':'OGs2GO/1.0 enrichment-reference-update'}), timeout=180) as response:
        data = response.read()
        metadata = dict(url=url, resolved_url=response.url, bytes=len(data), sha256=hashlib.sha256(data).hexdigest(),
                        last_modified=response.headers.get('Last-Modified'))
    text = data.decode('utf-8')
    if name == 'go.obo':
        if '[Term]' not in text or 'data-version:' not in text: raise ValueError('Invalid GO ontology')
        manifest['go_version'] = re.search(r'^data-version: (.+)$',text,re.M)[1]
    elif name == 'ko_pathway_link.txt':
        if not all(re.fullmatch(r'path:(?:ko|map)\d{5}\tko:K\d{5}', x) for x in text.splitlines()): raise ValueError('Invalid KEGG links')
    elif name == 'ko_pathway_list.txt':
        if not all(re.match(r'(?:path:)?ko\d{5}\t.+',x) for x in text.splitlines()): raise ValueError('Invalid KEGG names')
    elif not text.startswith('kegg\t') or not re.search(r'\d{4}/\d{2}/\d{2}', text): raise ValueError('Invalid KEGG database status')
    (folder/name).write_bytes(data)
    manifest['files'][name] = metadata
(folder/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
if args.go_only:
    active = ROOT/'databases/enrichment/web-go.json'
    active.write_text(json.dumps(dict(go_obo=(folder/'go.obo').relative_to(ROOT).as_posix(),
                                     manifest=(folder/'manifest.json').relative_to(ROOT).as_posix()),indent=2))
    print(json.dumps(dict(folder=str(folder),go_version=manifest['go_version'])))
    raise SystemExit(0)
config_path = ROOT/'config/databases.json'
config = json.loads(config_path.read_text())
config['enrichment'] = dict(snapshot=str(folder.relative_to(ROOT)), go_obo=str((folder/'go.obo').relative_to(ROOT)),
    kegg_links=str((folder/'ko_pathway_link.txt').relative_to(ROOT)), kegg_names=str((folder/'ko_pathway_list.txt').relative_to(ROOT)),
    manifest=str((folder/'manifest.json').relative_to(ROOT)))
config['enrichment'] = {key:value.replace('\\', '/') for key,value in config['enrichment'].items()}
config_path.write_text(json.dumps(config,indent=2)+'\n')
print(json.dumps(dict(folder=str(folder),go_version=manifest['go_version'],kegg_database_status=(folder/'kegg_info.txt').read_text()),indent=2))
