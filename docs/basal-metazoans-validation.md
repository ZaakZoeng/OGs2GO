# BasalMetazoans 三工具流程验收

> 本页为历史实验记录。公开仓库仅包含[输入清单](../demo/BasalMetazoans/source-manifest.json)和验收摘要，原始数据和运行路径未随源码分发。首次使用请先查看[快速体验](../README.md#快速体验)。

2026-11-10 开始执行。全量数据和工程抽样使用同一组程序接口：orthology.infer、families.evolution、annotation.eggnog。

## 输入与用途

原始目录为 demo/BasalMetazoans，共 9 个物种、204,267 条蛋白。source-manifest.json 固定每个文件的字节数、蛋白数和 SHA256；文件集合或内容发生变化时拒绝运行。

| 简写 | 学名 | 蛋白数 |
|---|---|---:|
| Dare | Danio rerio | 53,509 |
| Neve | Nematostella vectensis | 21,496 |
| Clhe | Clytia hemisphaerica | 30,403 |
| Auco | Aurelia coerulea | 29,936 |
| TrH1 | Trichoplax adhaerens | 13,316 |
| TrH2 | Trichoplax sp. H2 | 12,185 |
| HoH13 | Hoilungia hongkongensis | 12,011 |
| ClH23 | Cladtertia collaboinventa | 12,021 |
| Spla | Spongilla（属级，原数据未明确种） | 19,390 |

smoke 模式按原始蛋白 ID 的 SHA256 升序，从每个物种选择 128 条，再按 ID 排序，共 1,152 条；不依赖伪随机数或文件顺序。此抽样用于工程验收，不代表物种树或基因家族的生物学抽样。

full 模式保留全部蛋白。当前未做基因级异构体归并，结果首先是蛋白拷贝计数；正式家族进化分析需要确认输入是否为每基因一个代表蛋白。

工作副本使用 Dare.faa 等文件名，确保物种列为简写。每个蛋白 ID 添加 species__ 前缀防止跨物种重名，原始 ID 保存于 inputs/protein_ids.tsv。Auco 中两条蛋白共 10 个点号在工作副本中转换为 X，表示未知氨基酸，长度不变；inputs/audit.json 逐条记录。其余序列不作修改，原始 FASTA 不被覆盖。

## 固定参数

配置入口为 config/basal-metazoans.json。

- OrthoFinder 3.1.5：-t 16 -a 2 -S diamond -M msa -A famsa -T fasttree -I 1.2。
- CAFE 5.1.0：4 核，lambda=0.01，P=0.05；剔除任一物种拷贝数大于 100，或根节点任一子类群均无现存成员的家族；保存排除原因。
- eggNOG-mapper 2.1.15：16 核，sensitive，DIAMOND iterate=yes，evalue=0.001；完整 eggNOG 5.0.2 核心数据库。
- DIAMOND 2.0.15、FAMSA 2.4.1、FastTree 2.2.0、Python 3.11.9。启动时核对版本，运行报告另外记录整个 conda 环境的版本。
- 单次外部命令上限 172,800 秒（48 小时），超时会终止整个子进程组。

用户确认暂时没有时间树，因此 CAFE 只做流程验收。人工树以 Spla 为根侧，按拓扑高度生成正枝长和超度量关系，对原拓扑的多分叉作明确的任意二叉化。树文件为 CAFE_SYNTHETIC_TEST_ONLY.nwk，单位为 artificial_units，scope=demo。没有化石校准、没有真实年龄；lambda 和 p 值不得用于发表扩张收缩结论。research 模式仍拒绝人工单位；相关保护有测试覆盖。

## 重跑与恢复

在 Windows PowerShell、项目根目录运行：

~~~powershell
.\ogs2go.cmd python scripts/run_basal_validation.py --mode smoke --repeats 2
.\ogs2go.cmd python scripts/run_basal_validation.py --mode full --repeats 1
~~~

每次调用创建独立 runs/basal-smoke-* 或 runs/basal-full-*。每个重复运行又有独立的 OrthoFinder、CAFE、eggNOG 结果目录，不共享计算产物。

恢复已停止的运行（不要同时恢复一个仍在执行的运行）：

~~~powershell
.\ogs2go.cmd python scripts/run_basal_validation.py --mode full --repeats 1 --resume runs/basal-full-20261110T084623Z-ose7r644
~~~

恢复时核对原始输入、准备后输入、配置、版本和已完成步骤的输入/输出 SHA256。已通过的步骤复用；失败步骤写入新的独立目录，不覆盖失败证据。当前恢复粒度为完整工具步骤，不能接续中断的 DIAMOND 搜索。

顶层 report.json 给出整体状态和重复运行结果。replicate-N/orthology.json、evolution.json、annotation.json 给出每个步骤的产物路径。各 workflow-*/步骤目录有 report.json、commands.json、command-1.log，保留命令、参数、输入哈希和原始工具日志。

两次验收比较同源组成员、物种计数、物种树分支集合、过滤后的 CAFE 输入、eggNOG 数据行和 gene_go.tsv。CAFE 模拟 p 值不作逐字节比较；适配器检查家族集合、结果行数和 p 值范围。

## 当前运行

- 抽样两次验收：runs/basal-smoke-20261110T084413Z-5a67onxf/report.json。
- 全量一次运行：runs/basal-full-20261110T084623Z-ose7r644/report.json。
- 状态以运行报告为准；启动运行不等于通过验收。完整数据的两次独立运行尚未验收。
- 原官方 demo 两次回归证据：docs/validation/demo-repeatability.json。
- 完整 eggNOG 文件 SHA256 复核：docs/validation/basal-database-integrity.json（四个核心文件均已通过）。

首轮抽样指标：118 个同源组，23 个 CAFE 测试家族，943 条蛋白获得 eggNOG 注释，83,940 个蛋白–GO 对。两次独立运行的六项确定性签名全部一致，重复性验收通过。最新入口的恢复复核亦已通过，已完成步骤均复用且未重算。精简证据见 docs/validation/basal-repeatability.json；19 项单元测试通过。全量一次运行已于 2026-11-10 18:43（Asia/Shanghai）完成，三个工具均通过：19,235 个同源组、7,054 个 CAFE 测试家族、169,888 条 eggNOG 注释、15,838,116 个蛋白–GO 对。全量仅运行一次，尚未进行全量两次重复性验收。
