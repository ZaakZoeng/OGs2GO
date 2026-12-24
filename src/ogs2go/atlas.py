"""Project-wide protein, orthogroup and GO indexes for the local web application."""

import csv
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from io import StringIO
from pathlib import Path

import numpy as np
from Bio import Phylo
from scipy import sparse
from scipy.stats import hypergeom

from .core import dump, sha256
from .enrich4nms import _ontology
from .tools import bh

ROOT = Path.cwd()
HOME = ROOT / "runs/web"
CONFIG = json.loads((ROOT / "config/databases.json").read_text())
DEMO = json.loads((ROOT / "config/plotting-basal.json").read_text())
LABELS = {"gain": "扩张", "loss": "收缩", "sigGain": "显著扩张", "sigLoss": "显著收缩"}


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def checked(path, digest):
    if sha256(path) != digest:
        raise ValueError(f"{path.name} 文件校验失败")
    return path


def project(key):
    if not re.fullmatch(r"basal|preview|[0-9a-f]{16}", key):
        raise ValueError("未知项目")
    return HOME / key


def demo_files():
    run = ROOT / DEMO["run"]
    if load(run / "report.json")["status"] != "passed":
        raise ValueError("历史分析尚未通过")
    files = {}
    for step in ["orthology", "evolution", "annotation"]:
        rec = load(run / "replicate-1" / f"{step}.json")
        if rec["status"] != "passed":
            raise ValueError(f"{step} 未完成")
        for key in ["orthogroups", "species_tree", "changes", "annotations"]:
            if key in rec["artifacts"]:
                path = run / rec["artifacts"][key].split(run.name + "/")[-1]
                files[key] = checked(path, rec["artifact_sha256"][key])
    for key, filename in [
        ("ids", "protein_ids.tsv"),
        ("tree", "CAFE_SYNTHETIC_TEST_ONLY.nwk"),
        ("provenance", "tree-provenance.json"),
    ]:
        files[key] = checked(
            run / "inputs" / filename, load(run / "inputs/checksums.json")[filename]
        )
    return files


def rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


@lru_cache(1)
def ontology():
    override = ROOT / "databases/enrichment/web-go.json"
    ref = load(override) if override.is_file() else CONFIG.get("enrichment", {})
    if not ref or not Path(ref["go_obo"]).exists():
        return {}, {}, "未安装本体，仅使用原始 GO ID"
    obo = checked(Path(ref["go_obo"]), load(ref["manifest"])["files"]["go.obo"]["sha256"])
    terms, resolve, version = _ontology(obo)
    labels, synonyms = {}, {}
    for code, data in terms.items():
        key = resolve(code)
        synonyms[code] = key
        for alt in data.get("alt_id", []):
            synonyms[alt] = key
        if key:
            item = terms[key]
            labels[key] = [
                item["name"][0],
                "".join(w[0].upper() for w in item["namespace"][0].split("_")),
            ]
    return labels, synonyms, version


def build_index(key, files, names, title, audit, *, preview_dir=None, preview_terms=None):
    """Sparse binary protein→GO membership. Preserve all ungrouped/unknown proteins."""
    out = preview_dir or project(key)
    out.mkdir(parents=True, exist_ok=True)
    protein, species, original, order = {}, [], [], list(names)
    for row in rows(files["ids"]):
        q = row["query_id"]
        if q in protein:
            raise ValueError("重复的工作 ID")
        protein[q] = len(protein)
        original.append(row["original_id"])
        species.append(order.index(row["species"]))
    group = np.full(len(protein), -1, dtype=np.int32)
    groups = []
    for row in rows(files["orthogroups"]):
        for j, sp in enumerate(order):
            for q in row[sp].split(","):
                if q.strip():
                    i = protein[q.strip()]
                    if species[i] != j or group[i] != -1:
                        raise ValueError("同源组物种或成员不一致")
                    group[i] = len(groups)
        groups.append(row["Orthogroup"])
    if not groups or len(groups) != len(set(groups)):
        raise ValueError("无有效同源组或出现重复组")
    if preview_terms is not None:
        meta, aliases, version = preview_terms, {}, "2026-07-26 · 模拟映射"
    else:
        meta, aliases, version = ontology()
    import array

    col, ptr = array.array("i"), [0]
    codes, ann_order = {}, []
    with files["annotations"].open() as stream:
        header = None
        for raw in stream:
            if raw.startswith("#query\t"):
                header = raw.rstrip("\r\n").split("\t").index("GOs")
            elif raw.strip() and not raw.startswith("#"):
                if header is None:
                    raise ValueError("缺少 eggNOG 表头")
                parts = raw.rstrip("\n").split("\t")
                idx = protein[parts[0]]
                ann_order.append(idx)
                terms = set()
                for go in parts[header].split(","):
                    go = aliases.get(go) if aliases else go
                    if go and go.startswith("GO:"):
                        terms.add(codes.setdefault(go, len(codes)))
                col.extend(sorted(terms))
                ptr.append(len(col))
    if len(set(ann_order)) != len(ann_order):
        raise ValueError("eggNOG 出现重复查询 ID")
    aligned = np.full(len(protein), len(ann_order), dtype=np.int32)
    aligned[ann_order] = np.arange(len(ann_order))
    mat = sparse.csr_matrix(
        (np.ones(len(col), dtype=np.int32), np.frombuffer(col, dtype=np.int32), ptr + [len(col)]),
        shape=(len(ptr), len(codes)),
    )[aligned]
    sparse.save_npz(out / "proteins.npz", mat, compressed=False)
    dump(
        out / "catalog.json",
        dict(
            original=original,
            groups=groups,
            codes=list(codes),
            labels=[meta.get(c, [c, "GO"]) for c in codes],
        ),
    )
    np.savez(
        out / "lookup.npz",
        group=group,
        species=np.array(species),
        annotated=aligned < len(ann_order),
    )

    def source_path(p):
        final = project(key) / p.relative_to(out) if preview_dir else p
        return str(final.relative_to(ROOT))

    basis = {k: dict(path=source_path(v), sha256=sha256(v)) for k, v in files.items()}
    if files.get("changes"):
        for filename in [
            "Base_report.cafe",
            "Base_branch_probabilities.tab",
            "Base_family_results.txt",
        ]:
            p = files["changes"].with_name(filename)
            basis[filename] = dict(path=source_path(p), sha256=sha256(p))
    dump(
        out / "index.json",
        dict(
            key=key,
            title=title,
            names=names,
            audit=audit,
            goVersion=version,
            sources=basis,
            provenance=load(files["provenance"]) if "provenance" in files else {},
        ),
    )


def to_tree(tree, data=None):
    def node(n):
        label = n.name or ""
        entry = dict(id=label, length=n.branch_length or 0, children=[node(c) for c in n.clades])
        if data is not None and n is not tree.root:
            entry.update(data[label])
        return entry

    return node(tree.root)


def cafe_nodes(changes, tree_path, group_ids):
    """Identify branches from CAFE's own node tree, never from column position."""
    with changes.with_name("Base_report.cafe").open() as handle:
        line = next(line for line in handle if line.startswith("# IDs of nodes:"))
    tree = Phylo.read(StringIO(line.partition(":")[2].strip() + ";"), "newick")
    time = Phylo.read(tree_path, "newick")

    def clade(n):
        return frozenset(re.sub(r"<\d+>$", "", tip.name) for tip in n.get_terminals())

    lengths = {clade(n): n.branch_length for n in time.find_clades()}
    ids = {n.name for n in tree.find_clades() if n is not tree.root}
    for n in tree.find_clades():
        n.branch_length = lengths[clade(n)]
    eligible, probs = {}, {}
    for row in rows(changes.with_name("Base_branch_probabilities.tab")):
        og = row.pop("FamilyID")
        if og in probs or not ids <= row.keys():
            raise ValueError("分支概率列或家族不一致")
        probs[og] = {name: float(row[name]) for name in ids if row[name] not in ("N/A", "", "-")}
        if any(not 0 <= x <= 1 for x in probs[og].values()):
            raise ValueError("CAFE 分支概率超出范围")
    for row in rows(changes):
        og = row.pop("FamilyID")
        if og in eligible or og not in group_ids:
            raise ValueError("CAFE 家族标识与 OrthoFinder 不一致")
        eligible[og] = row
    if not probs.keys() <= eligible.keys():
        raise ValueError("分支结果中出现未知家族")
    stats, vectors = {}, {}
    for name in ids:
        delta = np.array([int(row[name]) for row in eligible.values()])
        p = np.array([probs.get(og, {}).get(name, np.nan) for og in eligible])
        index = np.array([group_ids[og] for og in eligible], dtype=int)
        masks = dict(
            gain=delta > 0,
            loss=delta < 0,
            sigGain=(delta > 0) & (p < 0.05),
            sigLoss=(delta < 0) & (p < 0.05),
        )
        stats[name] = dict(
            eligible=len(index),
            evaluated=int(np.isfinite(p).sum()),
            **{k: int(v.sum()) for k, v in masks.items()},
        )
        vectors[name] = index, delta, p, masks
    return to_tree(tree, stats), vectors


class Atlas:
    def __init__(self, key):
        folder = project(key)
        self.info = load(folder / "index.json")
        self.sp = list(self.info["names"])
        cat = load(folder / "catalog.json")
        self.original, self.groups = cat["original"], cat["groups"]
        self.codes, self.labels = cat["codes"], cat["labels"]
        self.ids = {og: i for i, og in enumerate(self.groups)}
        with np.load(folder / "lookup.npz", allow_pickle=False) as a:
            self.group, self.species, self.annotated = a["group"], a["species"], a["annotated"]
        self.mat = sparse.load_npz(folder / "proteins.npz")
        self.lookup = [{} for _ in self.sp]
        self.members = defaultdict(list)
        for i, ident in enumerate(self.original):
            self.lookup[self.species[i]][ident] = i
            if self.group[i] >= 0:
                self.members[self.group[i]].append(i)
        self.counts = np.zeros((len(self.groups), len(self.sp)), dtype=int)
        valid = self.group >= 0
        np.add.at(self.counts, (self.group[valid], self.species[valid]), 1)
        self.paths = {k: ROOT / v["path"] for k, v in self.info["sources"].items()}
        self.branches = {}
        self.phy = to_tree(Phylo.read(self.paths["species_tree"], "newick"))
        if "changes" in self.paths:
            self.tree, self.branches = cafe_nodes(
                self.paths["changes"], self.paths["tree"], self.ids
            )
        else:
            self.tree = self.phy
        self.report = self.summarize()
        self._og_matrix = None

    def summarize(self):
        present = (self.counts > 0).astype(int)
        patterns = Counter("".join(map(str, r)) for r in present)
        shared = present.T @ present
        rows_ = []
        for j, code in enumerate(self.sp):
            mask = self.species == j
            n = int(mask.sum())
            rows_.append(
                dict(
                    code=code,
                    name=self.info["names"][code],
                    proteins=n,
                    assigned=int((self.group[mask] >= 0).sum()),
                    groups=int(shared[j, j]),
                    unique=int(((present.sum(1) == 1) & (present[:, j] == 1)).sum()),
                    annotated=int(self.annotated[mask].sum()),
                    mapped=int((np.diff(self.mat.indptr)[mask] > 0).sum()),
                )
            )
        return dict(
            **self.info,
            species=rows_,
            proteins=len(self.original),
            groups=len(self.groups),
            shared=int(present.all(1).sum()),
            single=int((self.counts == 1).all(1).sum()),
            annotated=int(self.annotated.sum()),
            overlap=shared.tolist(),
            patterns=patterns.most_common(),
            tree=self.tree,
            orthologyTree=self.phy,
            cafe=bool(self.branches),
            eligible=len(next(iter(self.branches.values()))[0]) if self.branches else 0,
        )

    def branch(self, node, kind):
        if node not in self.branches or kind not in LABELS:
            raise ValueError("选择有入边的 CAFE 节点和变化方向，根节点无入边")
        idx, _, p, masks = self.branches[node]
        background = idx[np.isfinite(p)] if kind.startswith("sig") else idx
        return idx[masks[kind]], background

    def browse(self, spec):
        q = spec.get("query", "").strip().lower()
        choice = np.ones(len(self.groups), dtype=bool)
        lookup = {}
        if q:
            choice = np.array([q in x.lower() for x in self.groups])
            for i, ident in enumerate(self.original):
                if self.group[i] >= 0 and q in ident.lower():
                    choice[self.group[i]] = True
        if spec.get("pattern"):
            pattern = spec["pattern"]
            if len(pattern) != len(self.sp) or set(pattern) - set("01*"):
                raise ValueError("无效的交集")
            for j, c in enumerate(pattern):
                if c != "*":
                    choice &= (self.counts[:, j] > 0) == (c == "1")
        if spec.get("single"):
            choice &= (self.counts == 1).all(1)
        if spec.get("node"):
            node = spec["node"]
            target, _ = self.branch(node, spec["kind"])
            choice &= np.isin(np.arange(len(choice)), target)
            idx, delta, prob, _ = self.branches[node]
            lookup = {
                i: [int(d), float(p) if np.isfinite(p) else None]
                for i, d, p in zip(idx, delta, prob)
            }
        selected = np.flatnonzero(choice)
        sort = spec.get("sort", "total")
        if sort in self.sp or sort == "total":
            values = self.counts[:, self.sp.index(sort)] if sort in self.sp else self.counts.sum(1)
            selected = selected[np.argsort(-values[selected], kind="stable")]
        offset = max(0, int(spec.get("offset", 0)))
        page = selected[offset : offset + 25]
        return dict(
            total=len(selected),
            rows=[[self.groups[i], *self.counts[i].tolist(), *lookup.get(i, [])] for i in page],
        )

    def detail(self, og):
        members = self.members[self.ids[og]]
        matrix = self.mat[members]
        support = np.asarray(matrix.sum(axis=0)).ravel()
        return dict(
            og=og,
            proteins=[
                [
                    self.sp[self.species[i]],
                    self.original[i],
                    int(self.mat.indptr[i + 1] - self.mat.indptr[i]),
                ]
                for i in members
            ],
            terms=[
                [self.codes[i], *self.labels[i], int(support[i])]
                for i in np.argsort(-support)[:25]
                if support[i]
            ],
        )

    def og_matrix(self):
        if self._og_matrix is None:
            valid = np.flatnonzero(self.group >= 0)
            aggregate = sparse.csr_matrix(
                (np.ones(len(valid), dtype=np.int32), (self.group[valid], valid)),
                shape=(len(self.groups), len(self.group)),
            )
            binary = aggregate @ self.mat
            binary.data.fill(1)
            self._og_matrix = binary
        return self._og_matrix

    def supporting_members(self, result, label, code):
        """Recover foreground members from the same binary matrix used for ORA."""
        test = next((t for t in result["tests"] if t["label"] == label), None)
        if test is None:
            raise ValueError("集合不属于本次分析")
        term = next((r for r in test["rows"] if r[0] == code), None)
        if not term:
            raise ValueError("GO 未纳入该集合检验")
        names = result["targets"][label]
        if result["mode"] == "node":
            matrix = self.og_matrix()
            positions = self.ids
        else:
            matrix = self.mat
            positions = self.lookup[self.sp.index(label)]
        column = self.codes.index(code)
        values = matrix[[positions[x] for x in names], :][:, column].toarray().ravel()
        members = [names[i] for i in np.flatnonzero(values)]
        if len(members) != term[3]:
            raise ValueError("索引与已保存的命中数不一致，请核对项目版本")
        return dict(unit=result["unit"], members=members)

    def analyze(self, spec):
        mode = spec["mode"]
        minimum = int(spec.get("minimum", 5))
        if not 1 <= minimum <= 1000000:
            raise ValueError("条目大小必须为正整数")
        mapping, tests, targets = [], [], {}
        if mode == "node":
            chosen, bg = self.branch(spec["node"], spec["kind"])
            targets["OG"] = [self.groups[i] for i in chosen]
            tests.append(ora(self, self.og_matrix(), chosen, bg, "OG", minimum))
            context = f"{spec['node']} · {LABELS[spec['kind']]} · 分支合格 OG"
        elif mode in ("single", "cross"):
            source = self.sp.index(spec["species"])
            raw = spec["proteins"]
            tokens = []
            for token in raw.split():
                tokens.extend(
                    [token] if token in self.lookup[source] else re.split("[,，;；]+", token)
                )
            tokens = list(dict.fromkeys(x for x in tokens if x))
            if not tokens:
                raise ValueError("请输入目标蛋白原始 ID")
            selected, ogs = [], set()
            for token in tokens:
                i = self.lookup[source].get(token)
                if i is None:
                    mapping.append([token, "未找到", ""])
                    continue
                selected.append(i)
                j = self.group[i]
                if j >= 0:
                    ogs.add(j)
                mapping.append(
                    [token, "已分组" if j >= 0 else "未分组", self.groups[j] if j >= 0 else ""]
                )
            if not selected:
                raise ValueError("原始蛋白 ID 在所选物种中均未找到，请检查物种与完整编号")
            projection = np.isin(self.group, list(ogs))
            for j, sp in enumerate(self.sp):
                if mode == "single" and j != source:
                    continue
                bg = np.flatnonzero(self.species == j)
                chosen = bg[projection[bg]] if mode == "cross" else np.array(selected)
                targets[sp] = [self.original[i] for i in chosen]
                tests.append(ora(self, self.mat, chosen, bg, sp, minimum))
            context = (
                f"{self.sp[source]} · {len(selected)}/{len(tokens)} 个 ID 匹配 · {len(ogs)} 个 OG"
            )
        else:
            raise ValueError("未知分析模式")
        return dict(
            mode=mode,
            node=spec.get("node"),
            kind=spec.get("kind"),
            species=spec.get("species"),
            context=context,
            mapping=mapping,
            tests=tests,
            targets=targets,
            minimum=minimum,
            unit="OG" if mode == "node" else "protein",
            goVersion=self.info["goVersion"],
        )


def ora(atlas, matrix, chosen, bg, label, minimum):
    """All eligible units stay in the denominator, including units without GO."""
    n, N = len(chosen), len(bg)
    if not np.isin(chosen, bg).all() or len(set(chosen)) != n or len(set(bg)) != N:
        raise ValueError("前景须为背景子集且不可重复")
    counts = np.diff(matrix.indptr)
    record = dict(
        label=label,
        n=n,
        N=N,
        mapped=int((counts[chosen] > 0).sum()),
        available=int((counts[bg] > 0).sum()),
        rows=[],
        significant=0,
    )
    if not n or not N or not record["mapped"] or n == N:
        record["reason"] = (
            "前景为空" if not n else "前景等于背景" if n == N else "前景无有效 GO 注释"
        )
        return record
    K = np.asarray(matrix[bg].sum(axis=0)).ravel()
    k = np.asarray(matrix[chosen].sum(axis=0)).ravel()
    col = np.flatnonzero(K >= minimum)
    if not len(col):
        record["reason"] = "没有达到最小背景大小的条目"
        return record
    p = np.ones(len(col))
    hits = k[col] > 0
    p[hits] = hypergeom.sf(k[col[hits]] - 1, N, K[col[hits]], n)
    if not np.isfinite(p).all():
        raise ValueError("超几何概率计算异常")
    adj = bh(p.tolist())
    record["rows"] = [
        [
            atlas.codes[i],
            *atlas.labels[i],
            int(k[i]),
            int(K[i]),
            float(k[i] * N / (n * K[i])),
            float(p[t]),
            adj[t],
        ]
        for t, i in enumerate(col)
    ]
    record["rows"].sort(key=lambda r: (r[-1], r[-2], -r[3], r[0]))
    record["significant"] = sum(q <= 0.05 for q in adj)
    return record
