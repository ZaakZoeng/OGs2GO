# BasalMetazoans 结果可视化

2026-11-11（Asia/Shanghai）完成第一版全量结果绘图。仅读取已通过的三工具结果，当前输出为 runs/basal-plots-20261110T164623Z-u11zny26；目录时间戳为 UTC。

## 输出文件

本页记录历史计算。原始输入、图册与完整结果保留在本地。如需交互演示请按[快速体验](../README.md#快速体验)启动工作台。

- `index.html` 提供带中文图注的 HTML 图库和单图下载
- `all_figures.pdf` 包含 17 页图册
- `contact_sheet.jpg` 汇总缩略图
- `summary.json` 为统计摘要
- [公开验收证据](validation/basal-visualization.json)

每幅图同时有 PNG（180 dpi）、可编辑文字的 SVG 和 PDF。tables/ 中有 13 份 TSV，包含完整交集模式、严格单拷贝 OG 列表、物种统计、家族分支计数和功能注释计数。

## 图件目录

| 编号 | 内容 | 计数与解释 |
|---|---|---|
| 01 | 蛋白分组统计 | 共享 OG、仅单物种出现的 OG、未分组蛋白 |
| 02 | OG 出现物种数与大小 | 完整 19,235 组，大小横轴为对数 |
| 03 | 单拷贝/多拷贝分类 | 区分全物种单拷贝、全物种有重复、部分物种单拷贝、部分物种有重复及单物种 OG |
| 04–05 | 物种间 overlap/Jaccard | 同源组集合的交集及交集/并集 |
| 06 | 九物种 UpSet | 精确交集；前 25 个模式覆盖 84.0% OG，全部 287 个模式在表中 |
| 07 | 三组 Venn 视图 | 刺胞动物三物种、扁盘动物三属、三个大类群并集；第三幅明确不含 Porifera |
| 08 | OrthoFinder 推断物种树 | 原始有根树，枝长为 substitutions/site；不是时间树 |
| 09 | CAFE 人工时间树 | 原运行的人工超度量树与 CAFE 节点编号 |
| 10 | 末端分支增加/减少柱图 | 全部 7,054 个建模家族，未按显著性筛选 |
| 11 | 饼图 + 树 + 人工时间轴 | 每个非根节点的入分支，增加/减少/不变家族占比 |
| 12 | 分支区间时间轴 | 人工区间及增加/减少家族数量，不指定事件发生于分支中的具体时刻 |
| 13–14 | eggNOG 注释覆盖率 | 分母为各物种全部输入蛋白；含 GO、COG、KO、EC、Pfam |
| 15 | COG 类别构成 | 分母为有 COG 注释的蛋白；多标签按类别去重，不要求列和为 100% |
| 16–17 | GO、KO 高频注释 | 按不同输入蛋白计数；不是富集检验 |

确认全物种共有 OG 为 3,300，严格全物种单拷贝为 142，单物种出现 OG 为 6,990。蛋白分组共 184,029 条，未分组 20,238 条。eggNOG 共 169,888 条注释、15,838,116 个蛋白–GO 对。

## 复现

配置为 config/plotting-basal.json；主模块为 src/ogs2go/plotting.py；命令入口为 scripts/plot_basal_results.py。

使用独立绘图 venv，继承已锁定的 ogs2go Linux conda 环境中的 NumPy、SciPy 和 Biopython；新增绘图依赖固定在 environment/plotting-requirements.txt，不修改三工具分析环境。

在项目根目录 PowerShell 执行：

~~~powershell
.\ogs2go.cmd python -m venv --system-site-packages .local/plotting-venv
.\ogs2go.cmd .local/plotting-venv/bin/python -m pip install -r environment/plotting-requirements.txt
.\ogs2go.cmd .local/plotting-venv/bin/python scripts/plot_basal_results.py --config config/plotting-basal.json
~~~

每次创建独立 runs/basal-plots-*，不覆盖历史图件。manifest.json 记录来源哈希、绘图版本、源代码副本和产物说明；失败会标记 failed，不伪装为成功。绘图只新增后处理，不改动三工具结果、输入或参数。

## 验证与科学边界

24 项测试通过，涵盖严格单拷贝定义、计数守恒、总数不符拒绝、CAFE 原生节点映射和多标签去重。实际运行将严格单拷贝 OG 集合与 OrthoFinder 官方列表逐项核对，将 CAFE 分支增加/减少计数与原生 clade summary 核对。两次独立绘图的 13 份统计表逐字节一致。PDF 有 17 页，完成缩略图及关键图面的人工视觉检查。

当前没有实证年龄校准。09、11、12 的时间单位均为人工单位，不是 Ma；真实时间定量和正式家族扩张收缩推断仍需可靠校准后重新运行定年与 CAFE。原 CAFE 人工树与 OrthoFinder 推断树在刺胞动物内部的拓扑不同，因此不把 CAFE 节点编号叠加到推断树。

CAFE 图仅描述建模家族的重建拷贝变化，没有分支特异显著性声明。当前蛋白输入尚未做每基因代表异构体归并。GO 图没有本体祖先传播、没有自动补充术语名称，也不声称已进行富集分析。
