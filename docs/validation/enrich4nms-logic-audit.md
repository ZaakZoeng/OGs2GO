# Enrich4NMS 逻辑与参数复核（2026-11-19）

检查 src/ogs2go/enrich4nms.py、tools.py、用户蛋白列表运行 params.json 与两类 summary.json。

- 项目 protein→OG 来源是 OrthoFinder 3.1.5 的 Orthogroups.tsv，并通过原始运行 protein_ids.tsv 对齐 ID；不是 eggNOG_OGs 列。
- 蛋白 GO/KO 来源是 eggNOG-mapper 2.1.15、eggNOG 5.0.2 原始结果。原运行显式指定 DIAMOND sensitive、dmnd_iterate=yes、evalue=0.001、16 线程；并非本轮重新注释。
- 仅 Auco 自身成员蛋白参与注释并集，目标 231 OG；背景 9718 OG，无注释项保留分母。默认函数策略仍为 exclude_and_report，本次脚本显式 include。
- 背景 term 大小 10–500，单侧超几何、BH≤0.05；GO BP/MF/CC 合并校正，GO 与 KEGG 分开；包含目标零命中的合格背景条目。无额外 Storey qvalue 筛选，BH_qvalue 表示 BH-adjusted P。
- 本轮未发现实际统计计算错误。Python/SciPy 实现没有调用 clusterProfiler，不应描述为 clusterProfiler 后端；原 Notebook 使用 clusterProfiler。

独立计算脚本 scripts/audit_enrich4nms.R，在已安装 dating R 环境运行，使用 base R phyper 与 p.adjust，不依赖 Python 内部函数：

| 模式 | 核验行数 | 最大 P 值绝对差 | 最大 BH 值绝对差 | BH≤0.05 |
|---|---:|---:|---:|---:|
| GO | 5869 | 1.498801e-15 | 2.109424e-15 | 1244 |
| KEGG | 362 | 1.609823e-15 | 2.664535e-15 | 79 |

所有行目标分母为 231、背景分母为 9718；term 大小均在指定范围。统计结果与独立 R 重算一致，不代表已经完成 clusterProfiler 全流程对照。

科学限制：目标 GO 覆盖率 197/231，背景 6219/9718；KEGG 通路覆盖率分别 149/231、3974/9718。目标覆盖率较高，保留无注释背景符合本次总体设定，但可能放大注释覆盖差异。建议正式解释时补充 exclude_and_report 敏感性分析。大 OG 的成员并集和“任一用户蛋白命中即选 OG”均可能偏向大 OG。GO 有层级冗余，1244 条并非独立过程。GO 本体更新不等于蛋白重新注释；KEGG 感染/疾病名不可直接解释为水母疾病表型。
