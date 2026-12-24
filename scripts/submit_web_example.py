"""Reproduce the two local HTTP upload fixtures from verified eukaryotic inputs."""

import argparse
import json

import requests
from Bio.SeqIO.FastaIO import SimpleFastaParser

from ogs2go.atlas import DEMO, ROOT, Atlas, checked
from ogs2go.jobs import LOCAL

TAXA = {"Dare": 7955, "Auco": 1962980, "Neve": 45351, "Clhe": 252671}


def fixture(timetree):
    db = Atlas("basal")
    cols = [db.sp.index(sp) for sp in TAXA]
    shared = sorted(db.groups[j] for j, row in enumerate(db.counts) if (row == 1).all())
    selected = set(shared[:48])
    if timetree:
        for j, row in enumerate(db.counts[:1200]):
            if (row[cols] > 0).all() and row[cols].max() <= 10:
                selected.add(db.groups[j])
    items, files = [], {}
    for i, sp in enumerate(TAXA):
        targets = {
            name
            for name, n in db.lookup[cols[i]].items()
            if db.group[n] >= 0 and db.groups[db.group[n]] in selected
        }
        entry = LOCAL[sp]
        source = checked(ROOT / "demo/BasalMetazoans" / entry["name"], entry["sha256"])
        with source.open(encoding="utf-8-sig") as f:
            fasta = "".join(
                f">{header}\n{seq}\n"
                for header, seq in SimpleFastaParser(f)
                if header.strip() and header.split()[0] in targets
            )
        files["file" + str(i)] = (sp + ".faa", fasta.encode(), "application/octet-stream")
        item = dict(type="upload", code=sp, name=DEMO["scientific_names"][sp])
        if timetree:
            item["taxid"] = TAXA[sp]
        items.append(item)
    spec = dict(
        title="四物种参考定年 · 抽样演示" if timetree else "四物种上传验证 · 单拷贝抽样",
        items=items,
        dating=dict(mode="timetree" if timetree else "skip"),
    )
    return spec, files


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--timetree",
        action="store_true",
        help="Run the larger fixture using online TimeTree 6 queries",
    )
    args = parser.parse_args()
    spec, files = fixture(args.timetree)
    url = "http://127.0.0.1:8765/"
    response = requests.post(
        url + "api/submit",
        headers={"X-OGs2GO": "1"},
        data={"spec": json.dumps(spec, ensure_ascii=False)},
        files=files,
        timeout=60,
    )
    response.raise_for_status()
    print(url + "#" + response.json()["key"])
