# OGs2GO v1.0.0

OGs2GO is a single-user local workbench for exploring orthogroups, gene family evolution and Gene Ontology enrichment across eukaryotes. The interface and most documentation are in Chinese. [中文首页](../README.md)

## Try the interactive report

Use Linux or WSL with Git, Python 3.11, pip and venv. Run all commands from the repository root after cloning.

~~~bash
git clone https://github.com/ZaakZoeng/OGs2GO.git
cd OGs2GO
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m ogs2go web
~~~

Open the [local preview](http://127.0.0.1:8765/#preview/overview). It contains four fictional species, 436 protein IDs and 100 orthogroups. No external tools, databases or language model are needed after installation.

1. Paste **请计算 N5 分支显著扩张的家族富集** into the assistant. This tests enrichment among significantly expanded families on branch N5. The simulated example has 11 target groups, 51 eligible groups and two terms with BH q ≤ 0.05.
2. Click a hit count to inspect members. Under **功能富集**, switch between single-species proteins, cross-species orthogroup members and branch families. Use **填入示例** to populate example IDs and **计算 GO 富集** to run the test.
3. Use **导出报告** to save HTML or print to PDF. Stop the server with `Ctrl+C` after jobs finish.

## Run your own analysis

Use Linux x86-64 with Linux Conda and curl. Leave the preview venv with `deactivate` if active. The installer creates a fresh `ogs2go` environment from the explicit lock. To validate the tools with small upstream fixtures first, follow the [integration checks](demo-validation.md).

~~~bash
bash scripts/install_linux.sh
conda activate ogs2go
python -m ogs2go doctor
~~~

The full eggNOG 5.0.2 core database requires at least 100 GiB of available space during preparation. The second command downloads the GO ontology for term labels and ID resolution.

~~~bash
python scripts/prepare_eggnog_database.py
python scripts/update_enrichment_databases.py --go-only
python -m ogs2go web
~~~

Select **新建分析** and supply one uncompressed protein FASTA per species (2–64 species). Assign each species a unique alphanumeric code starting with a letter. The first token in each FASTA header must be unique within that species. For CAFE, provide a rooted, binary, ultrametric tree in Ma with matching leaf labels and a source, or use one of the supported dating methods. Skipping dating leaves orthogroup and protein analysis available.

The local server stores data in plain text under `runs/web/`. Keep it private. Public evidence searches are opt-in. UniProt and TimeTree queries contact external services. See [methods](web.md), [installation](environment-setup.md) and [third-party notices](../THIRD_PARTY.md).
