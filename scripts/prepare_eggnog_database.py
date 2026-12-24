"""Download the official eggNOG 5.0.2 core databases with resumable ranges."""
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import threading
import time

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'databases/eggnog-5.0.2'
CACHE = DATA / '.downloads'
BASE = 'https://downloads.eggnogdb.org/emapper/emapperdb-5.0.2/'
NAMES = ['eggnog.taxa.tar.gz', 'eggnog.db.gz', 'eggnog_proteins.dmnd.gz']
CURL = 'curl.exe' if os.name == 'nt' else 'curl'
CHUNK = 16 * 1024 * 1024
WORKERS = 16
LOCK = threading.Lock()
PROGRESS = {}
STATE = {'phase': 'starting', 'database_version': '5.0.2', 'source': BASE, 'workers': WORKERS}
STOP = threading.Event()
START = time.monotonic()

def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2), encoding='utf-8')
    os.replace(temporary, path)

def status_loop():
    while not STOP.is_set():
        with LOCK:
            snapshot = dict(STATE, downloaded_bytes=sum(PROGRESS.values()), elapsed_seconds=round(time.monotonic()-START), updated_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
        atomic_json(DATA/'download-status.json', snapshot)
        STOP.wait(5)

def headers(text):
    blocks = [block for block in text.replace('\r\n','\n').split('\n\n') if block.startswith('HTTP/')]
    block = blocks[-1]
    result = {'status': int(block.splitlines()[0].split()[1])}
    result.update({line.split(':',1)[0].lower():line.split(':',1)[1].strip() for line in block.splitlines()[1:] if ':' in line})
    return result

def metadata(name):
    response = subprocess.run([CURL,'-fLsS','-I','--connect-timeout','15','--max-time','40',BASE+name], capture_output=True, text=True, check=True)
    info = headers(response.stdout)
    return {'name':name,'url':BASE+name,'size':int(info['content-length']),'etag':info.get('etag'),'last_modified':info.get('last-modified')}

def fetch(task):
    item, start, end = task
    folder = CACHE/(item['name']+'.parts')
    folder.mkdir(exist_ok=True)
    part = folder/f'{start:012d}-{end:012d}.part'
    temporary = part.with_suffix('.partial')
    header_file = part.with_suffix('.headers')
    error_file = part.with_suffix('.stderr')
    key = str(part)
    length = end-start+1
    if part.exists():
        if part.stat().st_size != length:
            raise RuntimeError(f'Unexpected existing part size: {part}')
        with LOCK: PROGRESS[key] = length
        return part
    for attempt in range(6):
        current = temporary.stat().st_size if temporary.exists() else 0
        if current > length:
            raise RuntimeError(f'Unexpected temporary part size: {temporary}')
        with LOCK: PROGRESS[key] = current
        if current == length:
            os.replace(temporary, part)
            return part
        offset = start+current
        command = [CURL,'-fLsS','--range',f'{offset}-{end}','--connect-timeout','15','--max-time','240','--dump-header',str(header_file),item['url']]
        process = None
        try:
            with error_file.open('wb') as errors:
                process = subprocess.Popen(command,stdout=subprocess.PIPE,stderr=errors)
                first = process.stdout.read(min(1024*1024,length-current))
                info = headers(header_file.read_text())
                if item.get('etag') and info.get('etag') != item['etag']:
                    raise RuntimeError('Remote ETag changed during download')
                if info['status'] == 206:
                    expected = f'bytes {offset}-{end}/{item["size"]}'
                    if info.get('content-range') != expected:
                        raise RuntimeError(f'Wrong Content-Range: {info}')
                elif info['status'] == 200 and offset == 0 and int(info.get('content-length','0')) == item['size']:
                    pass  # A whole-file response can safely supply the first part only.
                else:
                    raise RuntimeError(f'Server did not honor byte offset {offset}: {info}')
                with temporary.open('ab') as stream:
                    chunk = first
                    while chunk:
                        stream.write(chunk)
                        current += len(chunk)
                        with LOCK: PROGRESS[key] = current
                        if current == length:
                            break
                        chunk = process.stdout.read(min(1024*1024,length-current))
                if current != length:
                    raise RuntimeError(f'Incomplete range {current}/{length}')
                if process.poll() is None:
                    process.terminate()
                process.wait(timeout=10)
                os.replace(temporary,part)
                return part
        except Exception as error:
            if process is not None and process.poll() is None:
                process.kill()
                process.wait()
            if attempt == 5:
                raise RuntimeError(f'{item["name"]} bytes {start}-{end}: {error}') from error
            time.sleep(min(2**attempt,20))

def assemble(item):
    archive = CACHE/item['name']
    digest = hashlib.sha256()
    if archive.exists() and archive.stat().st_size == item['size']:
        with archive.open('rb') as source:
            while chunk := source.read(8*1024*1024):digest.update(chunk)
        return archive,digest.hexdigest()
    temporary = archive.with_suffix(archive.suffix+'.partial')
    with temporary.open('wb') as target:
        for start in range(0,item['size'],CHUNK):
            end=min(start+CHUNK,item['size'])-1
            part=CACHE/(item['name']+'.parts')/f'{start:012d}-{end:012d}.part'
            with part.open('rb') as source:
                while chunk:=source.read(8*1024*1024):
                    target.write(chunk)
                    digest.update(chunk)
    if temporary.stat().st_size != item['size']:raise RuntimeError('Assembled archive size mismatch')
    os.replace(temporary,archive)
    return archive,digest.hexdigest()

def unpack_gzip(archive, name):
    destination=DATA/name
    temporary=destination.with_suffix(destination.suffix+'.partial')
    digest=hashlib.sha256()
    with gzip.open(archive,'rb') as source,temporary.open('wb') as target:
        while chunk:=source.read(8*1024*1024):
            target.write(chunk)
            digest.update(chunk)
    os.replace(temporary,destination)
    return {'name':name,'size':destination.stat().st_size,'sha256':digest.hexdigest(),'gzip_crc':'passed'}

def unpack_taxa(archive):
    # Read to EOF first so gzip CRC/truncation checks include the trailer.
    with gzip.open(archive,'rb') as stream:
        while stream.read(8*1024*1024):pass
    expected={'eggnog.taxa.db','eggnog.taxa.db.traverse.pkl'}
    outputs=[]
    with tarfile.open(archive,'r:gz') as tar:
        members={Path(member.name).name:member for member in tar.getmembers() if member.isfile()}
        if not expected.issubset(members):raise RuntimeError(f'Missing taxonomy members: {members.keys()}')
        for name in sorted(expected):
            member=members[name]
            destination=DATA/name
            temporary=destination.with_suffix(destination.suffix+'.partial')
            digest=hashlib.sha256()
            with tar.extractfile(member) as source,temporary.open('wb') as target:
                while chunk:=source.read(8*1024*1024):
                    target.write(chunk)
                    digest.update(chunk)
            os.replace(temporary,destination)
            outputs.append({'name':name,'size':destination.stat().st_size,'sha256':digest.hexdigest(),'gzip_crc':'passed'})
    return outputs

def main():
    reference = json.loads((ROOT/'docs/validation/eggnog-download.json').read_text())
    expected = {x['name']:x['sha256'] for x in reference['archives']}
    if not shutil.which(CURL):
        raise RuntimeError("Install curl before preparing the database.")
    DATA.mkdir(parents=True,exist_ok=True)
    CACHE.mkdir(exist_ok=True)
    thread=threading.Thread(target=status_loop,daemon=True)
    thread.start()
    try:
        items=[metadata(name) for name in NAMES]
        source_record=DATA/'source-metadata.json'
        if source_record.exists() and json.loads(source_record.read_text())!=items:
            raise RuntimeError('Official source metadata differs from the previous attempt; do not mix file versions.')
        atomic_json(source_record,items)
        total=sum(item['size'] for item in items)
        if shutil.disk_usage(DATA).free<100*1024**3:raise RuntimeError('At least 100 GiB free space is required.')
        with LOCK:STATE.update(phase='downloading',total_bytes=total)
        tasks=[(item,start,min(start+CHUNK,item['size'])-1) for item in items for start in range(0,item['size'],CHUNK) if not (CACHE/item['name']).exists()]
        with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
            for _ in pool.map(fetch,tasks):pass
        manifest={'database_version':'5.0.2','source':BASE,'official_checksum_manifest':'not_published_at_source','archives':[],'files':[]}
        for item in items:
            with LOCK:STATE.update(phase='assembling',current_file=item['name'])
            archive,digest=assemble(item)
            if digest != expected[item['name']]:
                raise RuntimeError(f"Archive differs from the verified 5.0.2 snapshot: {archive.name}")
            manifest['archives'].append(dict(item,sha256=digest))
            with LOCK:STATE.update(phase='extracting',current_file=item['name'])
            if item['name']=='eggnog.taxa.tar.gz':manifest['files'].extend(unpack_taxa(archive))
            else:manifest['files'].append(unpack_gzip(archive,item['name'][:-3]))
            atomic_json(DATA/'manifest.json',manifest)
        with LOCK:STATE.update(phase='download_and_extraction_complete',total_bytes=total)
        print(json.dumps(manifest,indent=2),flush=True)
    except Exception as error:
        with LOCK:STATE.update(phase='failed',error=str(error))
        raise
    finally:
        STOP.set()
        thread.join()
        with LOCK:final=dict(STATE,downloaded_bytes=sum(PROGRESS.values()),elapsed_seconds=round(time.monotonic()-START))
        atomic_json(DATA/'download-status.json',final)

if __name__=='__main__':main()
