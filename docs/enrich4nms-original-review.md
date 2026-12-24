# 原始 Enrich4NMS 核心审查与整理

2026-11-19：审查 `Enrich4NMS.ipynb`。原目录保留不改；修正后的实现放入 OGs2GO。

## 结论

GO ORA 的总体思路成立：eggNOG GOs 拆行、构建 TERM2GENE/TERM2NAME、明确 universe、调用 clusterProfiler::enricher。原始代码存在明显问题，不能宣称原样无误并直接封装。

| 原始位置 | 问题 | 整理后的处理 |
|---|---|---|
| Cell 24 KEGG 集合 | 对 term/gene 两列一起 unlist，混合 KO 和蛋白 ID | 先连接 protein→KO→pathway，再结合项目 OG 成员关系生成 pathway→OG |
| Cell 24 背景 | 复用 GO 有注释背景，排除仅有 KO 注释的蛋白 | GO/KEGG 独立注释覆盖审计，支持全部 OG 或分别排除无注释 OG |
| Cell 10 GO 清洗 | 用名称包含 obsolete 判断，未规范处理 alt_id/replaced_by | 根据 OBO 字段规范化，记录迁移和排除项 |
| Cell 18/24/27 空结果 | 直接访问 @result 和 any，可能遇到 NULL/NA；导出全部行容易误当显著 | 明确空状态；全部结果与显著结果分开；显著性同时应用 P、BH和可计算的qvalue |
| Cell 16 目标 | abs(log2FC)合并上下调，不能直接称高表达 | 富集核心接收明确目标OG，不内置细胞筛选阈值 |
| Cell 26–28 GSEA | marker子表不一定是完整排序，未固定seed且硬编码示例term | 本次任务一为ORA，不将此段冒充已支持的OG GSEA |
| 全部 | 单蛋白/KO计数不是项目OG计数 | 只取指定物种成员的并集，每个OG-term计一次 |

## 当前正式后端

`src/ogs2go/enrich4nms.R` 直接调用 `clusterProfiler::enricher`，GO/KEGG 均用本地 TERM2GENE/TERM2NAME。Python 负责输入解析、注释汇总、审计和报告；默认 backend=clusterProfiler。旧 SciPy 实现仅作为显式 python_reference 测试后端保留，正式运行不会自动回退。

参数：pAdjustMethod=BH、minGSSize=10、maxGSSize=500、alpha=.05、qvalue_cutoff=.05；全部结果用 cutoff=1 取得，显著表按原 Notebook 的 P、BH、qvalue 条件筛选。qvalue 不能估计时依 clusterProfiler 原生行为不应用该筛选并报告状态。固定seed=1。校正集合为 clusterProfiler 原生的目标有命中且满足背景大小范围的条目，区别于旧Python版本包含目标零命中条目的做法，结果不可混用。

按用户要求保留全部 OG 分母时，设置 enrichment_force_universe=TRUE，同时为无注释OG添加仅用于ID计数的单成员技术条目，防止 enricher 默认丢弃未注释目标。技术条目在最终BH/qvalue计算前剔除，永不出现在生物学结果中；minGSSize=1也覆盖测试。排除无注释策略不需要此补丁。

独立环境 `ogs2go-enrichment`；不会更改已有三工具环境。R sessionInfo 输出到每次分析目录。旧报告保留为历史 Python 后端结果，不标为 clusterProfiler 结果。

安装后实测版本：clusterProfiler 4.18.4、DOSE 4.4.0、R 4.5.3，精确依赖锁为 `environment/enrichment-linux-64.explicit.txt`（原Notebook记录clusterProfiler 4.14.6，不宣称版本完全相同）。Python接口：`from ogs2go.enrich4nms import enrich4nms`，参数和 `Enrich4NMS` 相同，默认使用R后端。`qvalue_cutoff`显式默认0.05；`rscript`允许显式指定独立环境R路径。

## 实际验收

32 项测试通过，含真实 clusterProfiler GO ORA、无注释OG保留分母、技术条目剔除和原始ID解析。官方三工具 demo：`runs/official-demo-20261119-185846-nvjg4ub8`，passed。

固定100 OG例子重复验收：`runs/enrich4nms-go-kegg-__f9hn0b/repeatability.json`，GO/KEGG各9项返回产物均两次字节一致；GO/KEGG均无显著结果，状态正常。

历史蛋白列表的[方法复核](validation/enrich4nms-logic-audit.md)另附。R 后端验证采用231目标OG、9718背景OG，include策略。GO原生检验4451条、显著1350条；KEGG原生检验273条、显著90条；两类qvalue均成功计算。显著性要求原始P≤.05、BH≤.05、qvalue≤.05。检验范围改为原生目标有命中条目，不能与历史Python后端5869/362条目的校正值直接比较。GO/KEGG原始数据库快照、目标、背景未改变。
