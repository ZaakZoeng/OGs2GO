"""Rebuild the web index from a verified local BasalMetazoans run."""

from ogs2go.atlas import DEMO, ROOT, Atlas, build_index, demo_files, load

if __name__ == "__main__":
    build_index(
        "basal",
        demo_files(),
        DEMO["scientific_names"],
        "早期动物多样性",
        load(ROOT / DEMO["run"] / "inputs/audit.json"),
    )
    db = Atlas("basal")
    print(
        {
            k: db.report[k]
            for k in ["groups", "proteins", "eligible", "single", "shared", "annotated"]
        }
    )
