"""Read-only local acceptance checks. No raw FASTA or questions in the summary."""

import argparse
import csv
import json
from collections import Counter
from datetime import datetime, timezone
from io import StringIO
from math import isclose

import requests
from scipy.stats import hypergeom

from ogs2go.atlas import ROOT, checked, load, project, rows

URL = "http://127.0.0.1:8765"


def get(path, payload=None):
    response = requests.request(
        "GET" if payload is None else "POST",
        URL + "/api/" + path,
        timeout=60,
        headers={"X-OGs2GO": "1"},
        json=payload,
    )
    response.raise_for_status()
    return response.json()


def verify(condition, message):
    if not condition:
        raise ValueError(message)


def nodes(tree):
    for child in tree["children"]:
        yield child
        yield from nodes(child)


def check_project(key):
    folder = project(key)
    report = get("report/" + key)
    index = load(folder / "index.json")
    for name, src in index["sources"].items():
        checked(ROOT / src["path"], src["sha256"])
    summary = {
        k: report[k]
        for k in (
            "key",
            "proteins",
            "groups",
            "annotated",
            "shared",
            "single",
            "cafe",
            "eligible",
            "goVersion",
        )
    }
    summary["inputs"] = {s["code"]: s["proteins"] for s in report["species"]}
    verify(sum(summary["inputs"].values()) == summary["proteins"], "protein total")
    if report["cafe"]:
        src = ROOT / index["sources"]["changes"]["path"]
        changes = list(rows(src))
        probabilities = {
            r["FamilyID"]: r for r in rows(src.with_name("Base_branch_probabilities.tab"))
        }
        counts = (
            {
                node["id"]: (
                    sum(int(r[node["id"]]) > 0 for r in changes),
                    sum(int(r[node["id"]]) < 0 for r in changes),
                )
                for node in nodes(report["tree"])
            }
            if key == "preview"
            else {
                row["#Taxon_ID"]: (int(row["Increase"]), int(row["Decrease"]))
                for row in rows(src.with_name("Base_clade_results.txt"))
            }
        )
        all_nodes = list(nodes(report["tree"]))
        verify(len(all_nodes) == 2 * len(report["species"]) - 2, "number of branches")
        for branch in all_nodes:
            node = branch["id"]
            verify(
                counts.get(node, (0, 0)) == (branch["gain"], branch["loss"]), "clade check " + node
            )
            tested = [
                (int(r[node]), float(p))
                for r in changes
                if (p := probabilities.get(r["FamilyID"], {}).get(node))
                not in ("N/A", "-", "", None)
            ]
            verify(
                len(changes) == branch["eligible"] and len(tested) == branch["evaluated"],
                "universe " + node,
            )
            verify(
                sum(d > 0 and p < 0.05 for d, p in tested) == branch["sigGain"], "sigGain " + node
            )
            verify(
                sum(d < 0 and p < 0.05 for d, p in tested) == branch["sigLoss"], "sigLoss " + node
            )
        summary["branches_checked"] = len(all_nodes)
        summary["dating"] = report["provenance"].get("method", report["provenance"]["scope"])
    if key == "preview":
        verify(report["proteins"] == 436 and report["groups"] == 100, "synthetic tutorial")
    elif key == "basal":
        verify(
            (report["proteins"], report["groups"], report["eligible"]) == (204267, 19235, 7054),
            "basal totals",
        )
    else:
        summary["state"] = get("status/" + key)["state"]
        for name in ["orthology", "annotation"] + (["evolution"] if report["cafe"] else []):
            record = load(folder / (name + ".json"))
            verify(record["status"] == "passed", name)
            summary[name] = record["steps"][0]["metrics"]
    return summary


def check_record(key, token):
    r = get("result/" + key + "/" + token)
    if "tests" not in r:
        refs = {s["id"] for s in r["sources"]}
        verify(all(x in refs for x in r["support"]), "dangling citation")
        return dict(
            record=token,
            engine=r["engine"],
            providers=r["providers"],
            checks=r["checks"],
            references=len(refs),
            linked=r.get("analysis"),
        )
    expected = {}
    tests = []
    for t in r["tests"]:
        expected[t["label"]] = t["N"]
        tests.append({k: t[k] for k in ("label", "n", "N", "mapped", "tested", "significant")})
        if t["rows"]:
            code, _, _, k, K, _, p, _ = t["rows"][0]
            exact = hypergeom.sf(k - 1, t["N"], K, t["n"])
            verify(isclose(p, exact, rel_tol=1e-10), "first term p-value")
            members = get("members/" + key + "/" + token, dict(label=t["label"], go=code))[
                "members"
            ]
            verify(k == len(set(members)) == len(members), "first term membership")
    for name, sizes in [
        ("background", expected),
        ("targets", {t["label"]: t["n"] for t in r["tests"]}),
    ]:
        resp = requests.get(f"{URL}/download/{key}/{token}/{name}.tsv", timeout=60)
        resp.raise_for_status()
        fields = list(csv.reader(StringIO(resp.content.decode("utf-8")), delimiter="\t"))[1:]
        verify(Counter(row[0] for row in fields) == Counter(sizes), name + " denominators")
        verify(len(set(map(tuple, fields))) == len(fields), name + " duplicates")
    return dict(record=token, mode=r["mode"], tests=tests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("project", nargs="?", default="preview")
    parser.add_argument("records", nargs="*")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    URL = f"http://127.0.0.1:{args.port}"
    info = get("projects")
    print(
        json.dumps(
            dict(
                status="passed",
                verified_utc=datetime.now(timezone.utc).isoformat(),
                version=info["version"],
                model_ready=info["model"],
                project=check_project(args.project),
                records=[check_record(args.project, t) for t in args.records],
            ),
            ensure_ascii=False,
            indent=2,
        )
    )
