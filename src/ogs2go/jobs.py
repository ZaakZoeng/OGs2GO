"""Local, one-at-a-time comparative genomics jobs. All paths are server-owned."""

import csv
import json
import re
import secrets
import shutil
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import requests
from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

from . import tools
from .atlas import CONFIG, DEMO, ROOT, build_index, checked, load, project
from .core import Context, dump, execute, sha256

POOL = ThreadPoolExecutor(max_workers=1)
UNIPROT = "https://rest.uniprot.org/"
STAGES = ["标准化", "OrthoFinder", "物种定年", "CAFE5", "eggNOG", "构建图谱"]
LOCAL = {
    e["name"].split(".")[0]: e for e in load(ROOT / "demo/BasalMetazoans/source-manifest.json")
}


def clock():
    return datetime.now(timezone.utc).isoformat()


def status(folder, **fields):
    path = folder / "status.json"
    record = load(path) if path.exists() else {"key": folder.name, "created": clock()}
    record.update(**fields, updated=clock())
    dump(folder / "pending.json", record)
    (folder / "pending.json").replace(path)


def find_species(q):
    if not re.fullmatch(r"[\w .-]{2,80}", q):
        raise ValueError("请输入物种学名或 UniProt Proteome ID")
    r = requests.get(
        UNIPROT + "proteomes/search",
        params={"query": f"(taxonomy_id:2759) AND ({q})", "size": 10, "format": "json"},
        timeout=18,
    )
    r.raise_for_status()
    return [
        dict(
            accession=x["id"],
            name=x["taxonomy"]["scientificName"],
            count=x.get("proteinCount"),
            taxid=x["taxonomy"]["taxonId"],
        )
        for x in r.json()["results"]
        if x.get("superkingdom") == "eukaryota"
    ]


def fetch_uniprot(item, path):
    acc = item["accession"]
    if not re.fullmatch(r"UP\d{9}", acc):
        raise ValueError("UniProt Proteome ID 无效")
    r = requests.get(UNIPROT + "proteomes/" + acc + ".json", timeout=20)
    r.raise_for_status()
    info = r.json()
    if info["superkingdom"] != "eukaryota" or info["id"] != acc:
        raise ValueError("请使用真核蛋白组")
    item.update(name=info["taxonomy"]["scientificName"], taxid=info["taxonomy"]["taxonId"])
    with requests.get(
        UNIPROT + "uniprotkb/stream",
        params={"query": "proteome:" + acc, "format": "fasta"},
        stream=True,
        timeout=(12, 120),
    ) as reply:
        reply.raise_for_status()
        item.update(source_url=reply.url, release=reply.headers.get("X-UniProt-Release"))
        with path.open("wb") as dst:
            for block in reply.iter_content(256 * 1024):
                dst.write(block)


def normalize(folder, items):
    inputs = folder / "inputs"
    dest = inputs / "proteomes"
    dest.mkdir(parents=True)
    audit = []
    with (
        (inputs / "proteins.faa").open("w") as all_fasta,
        (inputs / "protein_ids.tsv").open("w") as mapping,
    ):
        writer = csv.writer(
            mapping, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None
        )
        writer.writerow(["species", "query_id", "original_id"])
        for item in items:
            code = item["code"]
            source = folder / "raw" / (code + ".faa")
            if item["type"] == "local":
                data = LOCAL[code]
                source = checked(ROOT / "demo/BasalMetazoans" / data["name"], data["sha256"])
                item["name"] = DEMO["scientific_names"][code]
            elif item["type"] == "uniprot":
                fetch_uniprot(item, source)
            ids, dots, stops, dna = set(), 0, 0, True
            generated = {}
            with (
                source.open(encoding="utf-8-sig") as stream,
                (dest / (code + ".faa")).open("w") as out,
            ):
                first = next((s for s in stream if s.strip()), "")
                if not first.startswith(">"):
                    raise ValueError(f"{code} 不是有效的 FASTA 文件")
                stream.seek(0)
                for index, (header, seq) in enumerate(SimpleFastaParser(stream), 1):
                    ident = header.strip().split()[0] if header.strip() else ""
                    if not ident:
                        ident = f"unnamed_{index}"
                        generated[index] = ident
                    if ident in ids or any(ord(c) < 32 for c in ident):
                        raise ValueError(f"{code} 存在空编号、控制字符或重复 ID {ident[:70]}")
                    ids.add(ident)
                    seq = seq.upper()
                    stops += seq.endswith("*")
                    dots += seq.count(".")
                    seq = seq.removesuffix("*").replace(".", "X")
                    if not seq or not re.fullmatch("[A-Z]+", seq):
                        raise ValueError(f"{code} 第 {index} 条蛋白含内部终止、空序列或非法字符")
                    dna = dna and set(seq) <= set("ACGTUN")
                    query = f"{code}__p{index:08d}"
                    writer.writerow([code, query, ident])
                    text = f">{query}\n{seq}\n"
                    out.write(text)
                    all_fasta.write(text)
            if not ids or dna:
                raise ValueError(f"{code} 无蛋白记录或疑似核酸序列")
            audit.append(
                dict(
                    **item,
                    source_sha256=sha256(source),
                    selected_proteins=len(ids),
                    generated_ids=generated,
                    dots_to_X=dots,
                    terminal_stops=stops,
                    prepared_sha256=sha256(dest / (code + ".faa")),
                )
            )
    dump(inputs / "audit.json", audit)
    return audit


def time_pair(a, b):
    a, b = str(a), str(b)
    if not all(re.fullmatch("[1-9][0-9]{0,9}", v) for v in (a, b)) or a == b:
        raise ValueError("TimeTree 需要两个不同的 NCBI TaxID")
    url = f"https://www.timetree.org/pairwise/v6/{a}/{b}"
    r = requests.get(url, timeout=20)
    r.raise_for_status()
    svg = r.text.partition('id="pairwise-results"')[2].partition("</svg>")[0]
    match = re.search(r"Median Time:</text>\s*<text[^>]*>([0-9.]+) MYA</text>", svg)
    if not match or not all(f"name={t}&" in svg for t in (a, b)) or not float(match[1]) > 0:
        raise ValueError(f"TimeTree 6 未返回可核对的物种对中位年龄 {a}/{b}，请提供校准树")
    return dict(
        source=url,
        pair=[a, b],
        age=float(match[1]),
        retrieved=clock(),
        method="TimeTree 6 pairwise study median (Ma)",
        kind="empirical",
    )


def reference_time_tree(tree, ids, lookup=time_pair):
    """Exploratory secondary ages only. No smoothing or replacing missing/conflicting ages."""
    ages, refs = {}, []
    if len(set(str(v) for v in ids.values())) != len(ids):
        raise ValueError("TaxID 不可重复")
    for n in tree.find_clades(order="postorder"):
        if n.is_terminal():
            ages[n] = 0
            continue
        if len(n.clades) != 2:
            raise ValueError("TimeTree 节点参考定年要求有根二叉树")
        sides = [sorted(t.name for t in c.get_terminals()) for c in n.clades]
        a, b = [s[0] for s in sides]
        pair = lookup(ids[a], ids[b])
        ages[n] = pair["age"]
        refs.append(dict(**pair, taxa=sorted(sides[0] + sides[1]), representatives=[a, b]))
        for c in n.clades:
            if ages[n] <= ages[c]:
                raise ValueError("TimeTree 中位年龄与拓扑冲突，停止定年。请核查物种与校准资料")
            c.branch_length = ages[n] - ages[c]
        n.name = n.confidence = None
    tree.root.branch_length = 0
    return refs


def stage(folder, name, tool, **params):
    report = execute(
        dict(steps=[dict(id=name, tool=tool, params=params)], timeout_seconds=172800), folder
    )
    dump(folder / (name + ".json"), report)
    if report["status"] != "passed":
        raise ValueError(report["error"])
    return {k: Path(v) for k, v in report["steps"][0]["artifacts"].items()}


def dating(folder, options, tree_path, items):
    mode = options["mode"]
    path = folder / "inputs/time_tree.nwk"
    if mode == "chronos":
        seq = folder / "inputs/substitutions.nwk"
        seq.write_text(options["newick"])
        calib = folder / "inputs/calibrations.json"
        dump(calib, options["calibrations"])
        res = stage(
            folder,
            "dating",
            "phylogeny.date",
            tree=str(seq),
            calibrations=str(calib),
            scope="research",
            branch_length_units="substitutions_per_site",
        )
        return res["time_tree"], res["provenance"]
    if mode == "timetree":
        ids = {item["code"]: item.get("taxid") for item in items}
        tree = Phylo.read(tree_path, "newick")

        def lookup(a, b):
            if (folder / "pairs.jsonl").exists():
                time.sleep(1)
            result = time_pair(a, b)
            with (folder / "pairs.jsonl").open("a") as f:
                f.write(json.dumps(result) + "\n")
            return result

        refs = reference_time_tree(tree, ids, lookup)
        Phylo.write(tree, path, "newick", format_branch_length="%1.12f")
        method = "TimeTree 6 · 每个节点选两侧各一个代表种的研究中位数，探索性参考，可能含代理类群"
    elif mode == "dated":
        if not options.get("source", "").strip():
            raise ValueError("请填写时间树的来源和校准依据")
        path.write_text(options["newick"])
        refs = [dict(kind="empirical", source=options["source"])]
        method = "导入已校准时间树（用户提供）"
    else:
        raise ValueError("未知定年方法")
    _, phy = tools.tree_input(Context(folder), path, True)
    if {tip.name for tip in phy.get_terminals()} != {x["code"] for x in items}:
        raise ValueError("树叶名称与项目物种代号不一致")
    provenance = folder / "inputs/provenance.json"
    dump(
        provenance,
        dict(
            scope="research",
            time_unit="Ma",
            calibrations=refs,
            method=method,
            exploratory=mode == "timetree",
            time_tree_sha256=sha256(path),
        ),
    )
    return path, provenance


def process(folder, spec):
    items = spec["items"]
    threads = 8
    problems = []

    def update(i):
        status(folder, state="running", step=i, issues=problems)

    try:
        update(0)
        audit = normalize(folder, items)
        update(1)
        inputs = folder / "inputs"
        of = stage(
            folder,
            "orthology",
            "orthology.infer",
            proteomes=str(inputs / "proteomes"),
            threads=threads,
        )
        files = dict(
            ids=inputs / "protein_ids.tsv",
            orthogroups=of["orthogroups"],
            species_tree=of["species_tree"],
        )
        if spec["dating"]["mode"] != "skip":
            update(2)
            try:
                tree, prov = dating(folder, spec["dating"], of["species_tree"], items)
                files.update(tree=tree, provenance=prov)
                update(3)
                evo = stage(
                    folder,
                    "evolution",
                    "families.evolution",
                    counts=str(of["counts"]),
                    tree=str(tree),
                    provenance=str(prov),
                    scope="research",
                    threads=4,
                )
                files.update(changes=evo["changes"])
            except Exception as exc:
                problems.append("定年或 CAFE 未完成，" + str(exc)[:500])
                (folder / "dating-error.txt").write_text(traceback.format_exc())
        update(4)
        ann = stage(
            folder,
            "annotation",
            "annotation.eggnog",
            proteins=str(inputs / "proteins.faa"),
            database=CONFIG["eggnog"]["data_dir"],
            threads=threads,
        )
        files["annotations"] = ann["annotations"]
        update(5)
        build_index(folder.name, files, {x["code"]: x["name"] for x in items}, spec["title"], audit)
        status(folder, state="partial" if problems else "done", step=6, issues=problems)
    except Exception as exc:
        (folder / "error.txt").write_text(traceback.format_exc())
        status(folder, state="failed", error=str(exc)[:600] or "分析失败")


def missing_requirements():
    missing = [
        name
        for name in ("orthofinder", "cafe5", "emapper.py", "diamond", "famsa", "FastTree", "mcl")
        if not shutil.which(name)
    ]
    db = Path(CONFIG["eggnog"]["data_dir"])
    if not all(
        (db / name).is_file()
        for name in (
            "eggnog.db",
            "eggnog.taxa.db",
            "eggnog.taxa.db.traverse.pkl",
            "eggnog_proteins.dmnd",
        )
    ):
        missing.append("eggNOG 5.0.2 数据库")
    return missing


def submit(spec, uploads):
    items = spec["items"]
    if not 2 <= len(items) <= 64:
        raise ValueError("请选择 2 至 64 个物种")
    if not 1 <= len(spec["title"].strip()) <= 80:
        raise ValueError("请输入项目名，最长 80 字")
    if spec["dating"]["mode"] not in ("skip", "dated", "chronos", "timetree"):
        raise ValueError("请选择定年方式")
    seen = set()
    for i, item in enumerate(items):
        code = item["code"]
        if not re.fullmatch("[A-Za-z][A-Za-z0-9]{0,23}", code) or code.lower() in seen:
            raise ValueError("物种代号须以字母开头，仅含英文字母和数字，且不可重复")
        seen.add(code.lower())
        if item["type"] == "local" and code not in LOCAL:
            raise ValueError("未找到本地蛋白组")
        if item["type"] == "upload" and f"file{i}" not in uploads:
            raise ValueError("缺少上传文件")
        if item["type"] not in ("uniprot", "upload", "local"):
            raise ValueError("输入类型无效")
        item["name"] = item.get("name", "").strip()[:100] or code
    missing = missing_requirements()
    if spec["dating"]["mode"] == "skip":
        missing = [name for name in missing if name != "cafe5"]
    if missing:
        raise ValueError("运行依赖缺失，请按 README 安装 " + "、".join(missing))
    folder = project(secrets.token_hex(8))
    (folder / "raw").mkdir(parents=True)
    for i, item in enumerate(items):
        if item["type"] == "upload":
            with (folder / "raw" / (item["code"] + ".faa")).open("wb") as f:
                shutil.copyfileobj(uploads[f"file{i}"].file, f)
    dump(folder / "request.json", spec)
    status(folder, state="queued", title=spec["title"], step=0, issues=[])
    POOL.submit(process, folder, spec)
    return folder.name
