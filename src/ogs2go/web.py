"""Loopback-only research workbench. Browser input cannot supply program paths or commands."""

import csv
import json
import re
import secrets
import threading
import traceback
from email.message import Message
from functools import lru_cache, wraps
from io import StringIO
from pathlib import Path
from urllib.parse import urlsplit

from bottle import (
    BaseRequest,
    Bottle,
    HTTPError,
    MultipartError,
    _MultipartParser,
    request,
    response,
    static_file,
)
from cheroot import wsgi

from . import __version__, evidence, jobs
from .atlas import DEMO, HOME, ROOT, Atlas, load, project
from .core import dump
from .preview import ensure_preview

ASSETS = Path(__file__).with_name("static")
app = Bottle()
BaseRequest.MEMFILE_MAX = 2**20
lock = threading.Lock()


@app.hook("before_request")
def local_only():
    if urlsplit("http://" + request.get_header("Host", "")).hostname not in (
        "localhost",
        "127.0.0.1",
    ):
        raise HTTPError(403)
    if request.method == "POST" and request.get_header("X-OGs2GO") != "1":
        raise HTTPError(403)
    response.set_header("Cache-Control", "no-store")
    response.set_header("X-Content-Type-Options", "nosniff")
    response.set_header(
        "Content-Security-Policy",
        "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; object-src 'none'; frame-ancestors 'none'",
    )


def api(route, method="GET"):
    def register(fn):
        @wraps(fn)
        def handler(**args):
            try:
                result = fn(**args)
                return result
            except (KeyError, ValueError, TypeError, IndexError, FileNotFoundError) as exc:
                response.status = 400
                return dict(error=str(exc)[:500] or "参数无效")
            except Exception as exc:
                traceback.print_exc()
                response.status = 500
                return dict(error=f"请求未完成 · {type(exc).__name__}，请查看本机日志")

        app.route("/api/" + route, method=method, callback=handler)
        return handler

    return register


@app.get("/")
def index():
    return static_file("index.html", root=ASSETS)


@app.get("/assets/<filename>")
def assets(filename):
    return static_file(filename, root=ASSETS)


@lru_cache(2)
def atlas(key):
    return Atlas(key)


def database(key):
    with lock:
        return atlas(key)


def session(key, token):
    if not re.fullmatch("[0-9a-f]{16}", token):
        raise ValueError("无效记录编号")
    return project(key) / "analyses" / token


def save(key, kind, params, result):
    token = secrets.token_hex(8)
    folder = session(key, token)
    folder.mkdir(parents=True)
    stamp = jobs.clock()
    dump(folder / "request.json", params)
    result.update(token=token, created=stamp)
    (folder / "result.json").write_text(json.dumps(result, ensure_ascii=False, allow_nan=False))
    if kind == "enrich":
        with (folder / "terms.tsv").open("w") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(
                [
                    "species_or_unit",
                    "foreground",
                    "background",
                    "GO",
                    "term",
                    "aspect",
                    "hits",
                    "background_hits",
                    "fold",
                    "p",
                    "BH_q",
                ]
            )
            for test in result["tests"]:
                writer.writerows([test["label"], test["n"], test["N"], *r] for r in test["rows"])
        for title, header, rows in [
            (
                "targets",
                ["species_or_unit", "id"],
                ([sp, x] for sp, ids in result["targets"].items() for x in ids),
            ),
            ("mapping", ["input", "status", "OG"], result["mapping"]),
        ]:
            with (folder / (title + ".tsv")).open("w") as f:
                writer = csv.writer(f, delimiter="\t")
                writer.writerow(header)
                writer.writerows(rows)
    dump(
        folder / "summary.json",
        dict(
            token=token,
            kind=kind,
            created=stamp,
            title=result.get("context") or result.get("topic"),
            mode=result.get("mode"),
        ),
    )
    return result


def compact(data):
    if "tests" in data:
        data.pop("targets", None)
        # Each comparison cell uses the complete test for that species, even
        # when a term is outside its first 300 rows.
        if len(data["tests"]) > 1:
            best = {}
            for test in data["tests"]:
                for row in test["rows"][:14]:
                    best[row[0]] = min(best.get(row[0], 1), row[-1])
            keep = set(sorted(best, key=best.get)[:14])
            for test in data["tests"]:
                test["comparison"] = [r for r in test["rows"] if r[0] in keep]
        for test in data["tests"]:
            test["tested"] = len(test["rows"])
            test["rows"] = test["rows"][:300]
    return data


@api("projects")
def projects():
    records = []
    for folder in HOME.iterdir():
        if (folder / "status.json").exists():
            records.append(load(folder / "status.json"))
        elif folder.name in ("basal", "preview") and (folder / "index.json").exists():
            records.append(
                dict(
                    key=folder.name,
                    state="done",
                    title=load(folder / "index.json")["title"],
                    issues=[],
                    step=6,
                )
            )
    records.sort(key=lambda r: r.get("created", ""), reverse=True)
    local = [
        dict(code=k, name=DEMO["scientific_names"][k], count=v["proteins"])
        for k, v in jobs.LOCAL.items()
        if (ROOT / "demo/BasalMetazoans" / v["name"]).exists()
    ]
    return dict(
        projects=records,
        missing=jobs.missing_requirements(),
        local=local,
        model=evidence.online_model(),
        version=__version__,
        stages=jobs.STAGES,
    )


@api("species", "POST")
def species():
    return dict(items=jobs.find_species(request.json["q"].strip()))


@api("submit", "POST")
def submit():
    # Bottle 0.13.4 uses the same threshold per file and across all parts.
    # Spool each FASTA independently, leaving room for all small parts combined.
    content = Message()
    content["content-type"] = request.get_header("Content-Type", "")
    boundary = content.get_boundary()
    if not boundary or not 0 < request.content_length <= 8 * 1024**3:
        raise ValueError("需要 multipart 文件，单次上传上限 8 GiB")
    parts = {}
    try:
        parser = _MultipartParser(
            request.environ["wsgi.input"],
            boundary,
            request.content_length,
            disk_limit=8 * 1024**3,
            mem_limit=32 * 1024**2,
            memfile_limit=256 * 1024,
        )
        for part in parser.parse():
            if part.name in parts or not re.fullmatch(r"spec|file[0-9]{1,2}", part.name):
                raise ValueError("表单包含重复或未知文件字段")
            parts[part.name] = part
        if parts["spec"].size > 1024 * 1024:
            raise ValueError("任务参数过大")
        return dict(key=jobs.submit(json.load(parts["spec"].file), parts))
    except MultipartError as exc:
        raise ValueError("文件上传不完整，请核对大小和格式") from exc
    finally:
        for part in parts.values():
            part.file.close()


@api("status/<key>")
def job_state(key):
    folder = project(key)
    state = load(folder / "status.json")
    if state["state"] == "running" and state.get("step") == 4:
        annotations = next(folder.glob("workflow-*/annotation/*.annotations"), None)
        if annotations:
            state["progress"] = (
                f"正在写入功能注释，已输出 {annotations.stat().st_size / 1024**2:.2f} MiB"
            )
        else:
            state["progress"] = "正在用 DIAMOND 搜索完整蛋白库"
    return state


@api("report/<key>")
def report(key):
    return database(key).report


@api("history/<key>")
def history(key):
    items = [load(f) for f in (project(key) / "analyses").glob("*/summary.json")]
    return dict(items=sorted(items, key=lambda x: x["created"], reverse=True))


@api("result/<key>/<token>")
def saved(key, token):
    data = load(session(key, token) / "result.json")
    if "tests" in data:
        data.update(
            {
                k: v
                for k, v in load(session(key, token) / "request.json").items()
                if k in ("node", "kind", "species")
            }
        )
    return compact(data)


@api("members/<key>/<token>", "POST")
def members(key, token):
    data = load(session(key, token) / "result.json")
    return database(key).supporting_members(data, request.json["label"], request.json["go"])


@api("browse/<key>", "POST")
def browse(key):
    return database(key).browse(request.json)


@api("detail/<key>/<og>")
def detail(key, og):
    return database(key).detail(og)


@api("examples/<key>/<sp>")
def example(key, sp):
    db = database(key)
    selected = db.lookup[db.sp.index(sp)]
    if key == "preview":
        return dict(ids=list(selected)[:12], rule="模拟前景取前 12 条蛋白，仅用于演示。")
    # Deterministic demo set: a name-based query, never selected by GO p-value.
    ids = [name for name in selected if re.search(r"#KCN[A-Z0-9]+-", name)]
    if len(ids) >= 4:
        return dict(ids=ids[:100], rule="原始编号中含 #KCN…- 的蛋白，最多 100 条，仅供演示")
    return dict(
        ids=[s for s, i in selected.items() if db.group[i] >= 0][:35],
        rule="按输入顺序取前 35 个已分组蛋白，仅供演示",
    )


@api("enrich/<key>", "POST")
def enrich(key):
    params = request.json
    db = database(key)
    with lock:
        result = db.analyze(params)
    return compact(save(key, "enrich", params, result))


@api("route/<key>", "POST")
def route(key):
    return evidence.route(database(key), request.json["question"][:600], request.json.get("view"))


@api("explain/<key>", "POST")
def explain(key):
    params = request.json
    analysis = None
    if params.get("token"):
        analysis = load(session(key, params["token"]) / "result.json")
        if "tests" not in analysis:
            raise ValueError("请选择富集结果")
        if analysis.get("mode") == "node":
            analysis["node"] = load(session(key, params["token"]) / "request.json")["node"]
    result = evidence.interpret(database(key), params, analysis)
    result["analysis"] = params.get("token")
    return save(key, "explain", params, result)


@app.get("/download/<key>/<token>/background.tsv")
def background(key, token):
    """Stream the actual eligible units, including those with no GO annotation."""
    folder = session(key, token)
    if not (folder / "summary.json").exists() or load(folder / "summary.json")["kind"] != "enrich":
        raise HTTPError(404)
    spec = load(folder / "request.json")
    db = database(key)
    if spec["mode"] == "node":
        _, eligible = db.branch(spec["node"], spec["kind"])
        members = (("OG", db.groups[i]) for i in eligible)
    else:
        species = [spec["species"]] if spec["mode"] == "single" else db.sp
        members = ((code, name) for code in species for name in db.lookup[db.sp.index(code)])
    response.content_type = "text/tab-separated-values; charset=UTF-8"
    response.set_header("Content-Disposition", f'attachment; filename="{token}-background.tsv"')

    def stream():
        buf = StringIO()
        writer = csv.writer(buf, delimiter="\t")
        writer.writerow(["species_or_unit", "id"])
        for row in members:
            writer.writerow(row)
            if buf.tell() >= 65536:
                yield buf.getvalue()
                buf.seek(0)
                buf.truncate()
        yield buf.getvalue()

    return stream()


@app.get("/download/<key>/<token>/<filename>")
def download(key, token, filename):
    if filename not in ("terms.tsv", "targets.tsv", "mapping.tsv", "result.json", "request.json"):
        raise HTTPError(404)
    return static_file(filename, root=session(key, token), download=token + "-" + filename)


@app.get("/source/<key>/<name>")
def source(key, name):
    path = database(key).paths.get(name)
    if path is None or not path.resolve().is_relative_to(ROOT / "runs"):
        raise HTTPError(404)
    return static_file(path.name, root=path.parent, download=True)


def serve(port=8765):
    ensure_preview()
    server = wsgi.Server(("127.0.0.1", port), app, numthreads=8, timeout=220)
    server.prepare()
    for path in HOME.glob("*/status.json") if port == 8765 else ():
        if load(path)["state"] in ("queued", "running"):
            jobs.status(
                path.parent, state="failed", error="上次服务已中断，计算文件保存在该任务目录"
            )
    print(f"OGs2GO {__version__}  http://127.0.0.1:{port}/", flush=True)
    try:
        server.serve()
    finally:
        server.stop()
