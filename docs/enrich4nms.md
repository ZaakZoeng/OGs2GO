# Enrich4NMS：单物种蛋白证据的 OG GO 富集

> 本页介绍独立的 Enrich4NMS 接口。历史示例依赖未分发的九物种运行结果，网页富集的使用方法见[工作台指南](web.md)。

> 当前版本（2026-11-19）已按原始 Notebook 核心改为默认 clusterProfiler R 后端；下文 Python/SciPy 后端说明为历史版本。当前实现和修正说明见 [原始核心审查与整理](enrich4nms-original-review.md)。`backend="python_reference"` 仅保留作历史计算对照；不会自动回退。

## GO 与 KEGG 联合入口（2026-11-19）

`Enrich4NMS` 现支持 `analyses=["GO", "KEGG"]`，原有 GO 单独调用保持兼容。最新参考快照保存在 `databases/enrichment/<UTC时间戳>/`，当前默认位置记录在 `config/databases.json` 的 `enrichment` 项。读取默认参考时核对 manifest SHA256；显式指定参考文件则按指定文件运行并记录校验值。更新脚本为 `scripts/update_enrichment_databases.py`：从 GO 官方 PURL 与 KEGG REST 下载当前文件，记录重定向地址、更新时间、下载时间和校验值，只有完整校验后才切换配置，旧快照保留。

```python
results = Enrich4NMS(
    species="Auco", orthogroups="Orthogroups.tsv",
    gene_go="gene_go.tsv", annotations="annotation.emapper.annotations",
    foreground_ogs="foreground.tsv", background_ogs="background.tsv",
    analyses=["GO", "KEGG"], output_dir="new_joint_result",
)
```

联合输出中 `results["GO"]`、`results["KEGG"]` 是各自的产物字典，`results["report"]` 是总入口。KEGG 单独调用可使用 `analyses=["KEGG"]`，无需 gene_go 或 GO 本体。KEGG 原始注释支持 `#query` 或 `query` 表头，使用 `KEGG_ko` 列，映射为蛋白→KO→通路→项目 OG，每个 OG–通路只计一次。背景按 KEGG 通路注释独立确定；不会因缺少 GO 而剔除有 KO 的 OG。GO 与 KEGG 分别进行 BH 校正。当前为 KEGG PATHWAY ORA，不推断通路活性、完整性，也不是 GSEA。

CLI 联合入口为 `python -m ogs2go run enrichment.nms.multi --params params.json`，参数同上但不含 output_dir。旧的 `enrichment.nms` 保持原 GO 接口。联合入口输出 `results.json` 和 HTML 链接。真实九物种复验脚本为 `scripts/run_enrich4nms_go_kegg.py`。离线分析不访问网络；只有更新参考快照时访问网络。更新本体／通路映射不等于重新注释蛋白，现有蛋白注释仍来自原 eggNOG 5.0.2 运行。

KEGG 官方 REST 用于学术用户的学术用途，脚本顺序请求并限制频率，参考 https://www.kegg.jp/kegg/rest/ 。

历史 Python 后端验收使用的参考快照为 `databases/enrichment/20261119T091703Z`，GO 内部版本为 releases/2026-07-26，KEGG 状态文件中 pathway/KO 更新日期为 2026/11/18；均为 2026-11-19 从当前官方入口取得。GO 有效目标／背景 57/6219，检验 5869 条；KEGG 为 34/3974，检验 362 条；各自 BH≤0.05 为零。每类九项产物均两次字节一致。30 项测试通过，官方三工具 demo 重跑通过（`runs/official-demo-20261119-171610-jfd0389a`）。后续 R 后端的[验收摘要](validation/enrich4nms-go-kegg.json)使用不同的检验范围。上述数量随参考版本改变而变化，旧报告保留原始版本结果。

实现位于 `src/ogs2go/enrich4nms.py`，公开入口为 `from ogs2go import Enrich4NMS`；注册工具名为 `enrichment.nms`。沿用项目 Python/SciPy 环境，无需安装 R。与原 Notebook 同属 ORA，但 BH 校正涵盖所有背景中满足大小范围的条目（含目标零命中），不保证与 clusterProfiler 默认筛选得到完全相同的校正值。

## 输入与方法

- `species`：OrthoFinder 列名或成员长表中的物种 ID。
- `orthogroups`：原始 `Orthogroups.tsv`，或含 `species_id/protein_id/og_id` 的 TSV。
- `gene_go`：项目注释步骤的 `gene/GO` 两列 TSV，或 `protein_id/go_id` 长表（可含 `species_id`）。每行一个蛋白–GO；不直接接受逗号分隔的 emapper 注释列。大型表流式读取。
- `foreground_ogs`、`background_ogs`：每行一个 OG，可带 `og_id` 表头。目标必须是背景子集；背景应对应实际筛选总体。未知 OG 拒绝，物种中无成员的 OG 排除并记录。
- `go_obo`：本地固定版本 GO 本体；示例使用 `../Enrich4NMS/go.obo`（2025-10-10）。
- `output_dir`：必须是尚不存在的新目录。

只采用指定物种自身蛋白；成员 GO 并集汇总，每条 OG–GO 去重，同时保留支持蛋白。精确匹配 ID，不自动截断或猜测基因／转录本关系。处理 alt_id 和唯一 replaced_by，无法确定的废弃／未知条目排除并记录。不额外传播祖先；输入本身可能已包含广义 GO 注释。

默认排除无有效 GO 的 OG 并报告（`unannotated_policy="exclude_and_report"`）；可选择 `include` 将其纳入分母。条目大小按有效背景 OG 计，默认 10–500。单侧超几何检验，所有命名空间合并 BH 校正，默认 alpha=0.05。空目标、无注释、无可检验条目、无显著结果均输出明确状态，不伪造显著性。

## 调用

```python
from ogs2go import Enrich4NMS
artifacts = Enrich4NMS(
    species="Auco", orthogroups="Orthogroups.tsv", gene_go="gene_go.tsv",
    foreground_ogs="foreground.tsv", background_ogs="background.tsv",
    go_obo="go.obo", output_dir="new_analysis_directory",
)
```

CLI：将上述参数（不含 output_dir）保存为 params.json，执行：

```text
ogs2go.cmd python -m ogs2go run enrichment.nms --params params.json
```

输出包括全部／显著结果、OG–GO、蛋白证据、集合审计、统计摘要、显著条目图、探索性全部检验条目排序图和 HTML。探索图包含不显著条目，不能视为显著富集。摘要保存输入及源码 SHA256、软件版本、本体版本、参数和分析边界。

## 九物种海月水母示例

```text
ogs2go.cmd python scripts/run_enrich4nms_basal.py
```

脚本验证九物种运行的成员表和 gene_go 原始校验值，以海月水母 Auco 中存在的全部 OG 为候选背景，用固定种子 20261119 抽取 100 个 OG；不查看 GO 来选目标。此为工程示例，不代表某种细胞类型或生物学假设。原始／有效背景不同会完整记录。

每次创建独立 runs/enrich4nms-auco-*，保存参数和选择规则，并独立调用两次比较所有返回文件的字节校验值。原始三工具结果保持不变。参考数据版本不变时统计表和 SVG 可重复。

2026-11-19 的历史 Python 后端示例采用目标集合，包含 100 个 OG，有效 57；背景 9,718 个 OG，有效 6,219；检验 5,944 条 GO，BH FDR≤0.05 为 0 条。全部九个核心产物两次字节一致；29 项项目测试通过。随机集合无显著结果符合这一示例用途，不能解释为该物种不存在相关功能。

PNG 探索图可用现有可选绘图环境生成（将目录替换为自己的输出）：

```text
ogs2go.cmd .local/plotting-venv/bin/python scripts/plot_enrich4nms_example.py runs/enrich4nms-auco-btsjvnp5/analysis
```

## 从用户蛋白列表构建目标 OG

`map_proteins_to_ogs` 使用原始运行 `inputs/protein_ids.tsv` 的 species/query_id/original_id 对照精确解析，不截断 # 后内容、不按注释名称推测；区分已映射、存在但未分组、不在指定物种蛋白组。目标对 OG 去重，背景取 OrthoFinder 表中该物种有成员的全部 OG。

运行 `python scripts/enrich_auco_proteins.py --proteins <每行一个蛋白ID的文本>`，自动保存附件副本、逐蛋白映射审计、目标/背景、参数、来源校验值和 GO/KEGG 结果。此入口使用 `unannotated_policy="include"`，无注释的目标和背景均保留在分母，以严格对应“全部海月水母 OG”的要求。不同于默认 exclude_and_report，不能直接混同比较旧示例结果。

历史蛋白列表测试中，659 个独立 ID 中 658 个映射到 231 个 OG，1 个未分组。全部 9,718 个 OG 进入背景分母，目标分母 231；GO 有注释目标 197、背景 6,219，检验 5,869，BH≤0.05 为 1,244；KEGG 分别为 149、3,974、362、79。基于选中 OG 的全部海月水母成员注释进行富集，不限于用户提供的成员。31 项测试通过，包含原始ID、运行ID、物种隔离和未分组ID审计。

## 适用范围

该接口用于下游富集分析，前置为项目 OG 推断、目标物种蛋白注释和明确的目标／背景规则；不负责运行 eggNOG、表达差异分析或 CAFE。蛋白预测注释不等于实验验证；并集规则可能让大 OG 获得更多标签。需要正式研究时评估注释覆盖、背景选择和汇总规则敏感性。原 Notebook 的方法复核见[审查记录](enrich4nms-original-review.md)。
