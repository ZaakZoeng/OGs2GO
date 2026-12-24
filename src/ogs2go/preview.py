"""Small, deterministic, synthetic tables for a first visit. No sequence data or network."""

import csv
import tempfile
from pathlib import Path

from .atlas import HOME, build_index, project
from .core import dump

NAMES = {k: f"模拟物种 {k}" for k in ("Alba", "Brio", "Cora", "Dune")}
# Selected labels from Gene Ontology, releases/2026-07-26. See THIRD_PARTY.md.
TERMS = {
    "GO:0005267": ["potassium channel activity", "MF"],
    "GO:0005524": ["ATP binding", "MF"],
    "GO:0003677": ["DNA binding", "MF"],
    "GO:0003723": ["RNA binding", "MF"],
    "GO:0005737": ["cytoplasm", "CC"],
    "GO:0005634": ["nucleus", "CC"],
    "GO:0006355": ["regulation of DNA-templated transcription", "BP"],
    "GO:0006412": ["translation", "BP"],
    "GO:0005886": ["plasma membrane", "CC"],
}


def table(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def populate(folder):
    """Generate extant counts and branch changes from the same mock ancestral states."""
    inputs = folder / "inputs"
    inputs.mkdir()
    names = list(NAMES)
    branches = ["Alba<1>", "Brio<2>", "Cora<3>", "Dune<4>", "<5>", "<6>", "<7>"]
    tree = "((Alba:1,Brio:1):1,(Cora:1,Dune:1):1);"
    paths = {
        key: inputs / filename
        for key, filename in {
            "tree": "illustrative.nwk",
            "species_tree": "topology.nwk",
            "provenance": "provenance.json",
            "ids": "protein_ids.tsv",
            "orthogroups": "Orthogroups.tsv",
            "annotations": "synthetic.annotations",
            "changes": "Base_change.tab",
        }.items()
    }
    for key in ("tree", "species_tree"):
        paths[key].write_text(tree, encoding="utf-8")
    dump(
        paths["provenance"],
        dict(
            scope="demo",
            synthetic=True,
            time_unit="artificial_units",
            method="模拟拓扑和枝长，所有拷贝数、注释关联和分支概率均为教学示例",
        ),
    )
    (inputs / "Base_report.cafe").write_text(
        "# IDs of nodes:((Alba<1>,Brio<2>)<5>,(Cora<3>,Dune<4>)<6>)<7>\n"
    )
    ids, groups, annotations, changes, probs, families = [], [], [], [], [], []
    counts = {sp: 0 for sp in names}
    for i in range(1, 101):
        og = f"OG{i:07d}"
        root = 2 if 17 <= i <= 28 else 1
        left = root + (i <= 16) - (17 <= i <= 28)
        right = root + (29 <= i <= 38)
        extant = [left + (i <= 8), left - (i % 8 == 0), right + (i % 7 == 0), right - (i % 5 == 0)]
        if i > 88:
            extant = [int(j == i % 4) for j in range(4)]
        else:
            delta = [x - base for x, base in zip(extant, [left, left, right, right])]
            delta.extend([left - root, right - root])
            changes.append([og, *delta, 0])
            flagged = i <= 38 or i % 4 == 0
            families.append([og, 0.01 if flagged else 0.7])
            if flagged:
                probs.append([og, *[0.01 if d and i % 3 else 0.6 for d in delta], "N/A"])
        members = []
        for sp, n in zip(names, extant):
            row = []
            for copy in range(n):
                counts[sp] += 1
                protein = f"{sp}{counts[sp]:04d}"
                ids.append([sp, protein, protein])
                row.append(protein)
                terms = [list(TERMS)[1 + i % 8]]
                if i <= 16:
                    terms.extend(["GO:0005267", "GO:0005886"])
                if i % 11 or copy:
                    annotations.append([protein, ",".join(dict.fromkeys(terms))])
            members.append(", ".join(row))
        groups.append([og, *members])
    for sp in names:
        ids.append([sp, sp + "Unassigned", sp + "Unassigned"])
        counts[sp] += 1
    table(paths["ids"], ["species", "query_id", "original_id"], ids)
    table(paths["orthogroups"], ["Orthogroup", *names], groups)
    table(paths["annotations"], ["#query", "GOs"], annotations)
    table(paths["changes"], ["FamilyID", *branches], changes)
    table(inputs / "Base_branch_probabilities.tab", ["FamilyID", *branches], probs)
    table(inputs / "Base_family_results.txt", ["#FamilyID", "pvalue"], families)
    return paths, [dict(code=sp, selected_proteins=n, synthetic=True) for sp, n in counts.items()]


def ensure_preview():
    """Publish only complete indexes. Reopening a demo preserves its saved analyses."""
    target = project("preview")
    if (target / "index.json").is_file():
        return
    HOME.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=HOME) as temp:
        folder = Path(temp) / "preview"
        folder.mkdir()
        paths, audit = populate(folder)
        build_index(
            "preview",
            paths,
            NAMES,
            "四物种交互演示 · 全部为模拟数据",
            audit,
            preview_dir=folder,
            preview_terms=TERMS,
        )
        folder.rename(target)
