# 结构化 CLI 和首版工具说明

本页记录 0.1.0 引入的结构化接口及历史验收。v1.0.0 的网页助手支持自然语言路由和可选本地模型，见[工作台指南](web.md)。CLI 使用固定 JSON 配方，完整工具清单请运行 `python -m ogs2go tools`。两种入口的节点筛选和统计背景有区别。

## 能力

| 工具 ID | 输入 | 输出 |
| --- | --- | --- |
| orthology.infer | 各物种蛋白 FASTA 目录 | OrthoFinder 同源组、计数矩阵、有根物种树 |
| orthology.distribution | 同源组计数矩阵 | 各组物种分布、拷贝数、共有与单物种分布统计 |
| phylogeny.date | 有根替换率树、校准 JSON | chronos 时间树、节点年龄、校准来源及诊断 |
| families.evolution | 同源组计数、时间树、来源记录 | CAFE5 拷贝变化、家族整体 p 值、过滤记录 |
| families.select | CAFE 结果、精确节点列、方向 | 整体显著且指定分支发生扩张/收缩的家族 |
| families.genes | 同源组成员、候选家族、目标物种 | 单物种前景基因与全部已分组背景基因 |
| annotation.eggnog | 单物种蛋白 FASTA、数据库目录 | eggNOG 全注释和 gene/GO 映射 |
| enrichment.go | 前景、显式背景、gene/GO 映射 | 单侧超几何检验、BH 校正及注释覆盖率 |

这些工具可单独运行，也可通过产物引用组合。它们封装软件调用，软件与数据库仍由本地 conda 环境和数据库目录提供，未复制第三方源代码进仓库。

## Windows 使用

先完成[环境配置](environment-setup.md)并下载[演示数据](demo-validation.md)。执行包含定年步骤的配方还需要安装 ogs2go-dating。在仓库根目录打开 PowerShell。

~~~powershell
.\ogs2go.cmd ogs2go tools
.\ogs2go.cmd ogs2go doctor
.\ogs2go.cmd ogs2go plan config/agent-demo.json
.\ogs2go.cmd ogs2go workflow config/agent-demo.json
.\ogs2go.cmd ogs2go agent config/agent-request-demo.json
.\ogs2go.cmd ogs2go agent config/agent-request-demo.json --execute
~~~

agent 默认只输出计划；加 --execute 执行。直接 workflow 命令执行已写好的计划。所有相对输入路径以调用时的项目目录为基准，Windows 包装器会切到项目根目录。配置中的路径使用 Linux 或项目相对路径，避免使用 Windows 盘符。

Python 公共接口：

~~~python
from ogs2go import tools  # 注册内置工具
from ogs2go.agent import compile_request
from ogs2go.core import execute, plan
job = compile_request({"intent": "compare_species", "inputs": {"proteomes": "demo/ExampleData"}})
print(plan(job))
report = execute(job, "runs")
~~~

结构化智能体配方包括 compare_species、date_species、node_family_enrichment。完整示例在 config/agent-request-demo.json。注册表返回必填字段、可选字段和产物名；更多格式约束由工具执行前校验。首版未提供完整 JSON Schema 或动态自然语言规划。

## 定年输入

phylogeny.date 使用 R ape::chronos。输入树必须有根、二叉，枝长为 substitutions_per_site。根的位置由分析者确认；输入不能直接采用未经核实枝长单位的 OrthoFinder/STAG/共祖树。需要时应在目标拓扑上用序列比对重新估计替换率枝长，再定年。

校准文件结构如下（值仅用于格式展示，不能直接作为研究依据）：

~~~json
{
  "time_unit": "Ma",
  "calibrations": [
    {
      "taxa": ["Species_A", "Species_B"],
      "age_min": 40,
      "age_max": 60,
      "source": "填写原始文献 DOI、页码、节点解释和校准依据",
      "kind": "empirical"
    }
  ]
}
~~~

taxa 必须完整构成一个单系群，校准其冠群 MRCA；不支持直接表达干群校准。所有时间同单位，现生样本年龄设为零。研究任务使用 scope=research；人工校准 kind=synthetic 只允许 scope=demo。系统核对区间、单系性、重复节点、明显祖先约束冲突、优化收敛、正枝长、超度量性和拟合校准范围，并记录 seed（默认 1）。出现优化警告会失败并保留日志。

chronos 只给出点估计，不产生贝叶斯可信区间。正式研究应比较模型、平滑参数和校准方案，必要时接入 MCMCtree。来源字段由分析者提供，程序不能独立证明文献与化石校准有效。

## 家族与富集解释

- CAFE 入口要求树的 SHA256 与来源文件匹配、物种名称一致及真实时间单位。来自人工定年测试的树只能做 demo。
- CAFE 默认估计 lambda；只有显式 lambda_value 才固定。demo 的 0.01 不是生产参数推荐。
- 家族过滤要求根的两个子支均有现生基因，默认最大单物种拷贝数为 100；全部被排除家族及原因均保存。适用范围受该过滤限制。
- 节点必须用 Base_change.tab 中的精确列，例如 Mycoplasma_genitalium<4>。数值与树的节点标识需由使用者核对。
- families.select 对本次全部 CAFE 家族整体 p 值进行 BH，再筛选目标节点的拷贝变化。不能把结果表述成“该分支的显著 p 值”，也不能把现生物种特有分布直接称为祖先新生。
- 内部节点家族功能首版通过一个显式选择的现生后代物种做基因映射；不是祖先基因序列重建，也不是跨物种直接合并蛋白计数。应先确认所选物种是目标节点后代。
- families.genes 默认背景是目标物种所有已分配到同源组的基因，排除未分组基因。也可以单独提供研究设计规定的背景文件。
- GO 使用蛋白输入 ID；不同物种分别注释和富集。统计单位是基因，重复 gene/GO 对去重。所有达到背景最小大小的 GO 都进入 BH，包括前景零命中的 GO。
- 背景分母包含没有 GO 的基因；映射覆盖率随结果保存。注释不完整可能造成偏差，当前未加入 GO OBO 祖先传播、GO 名称与层级校正。如果前景没有映射到 GO，结果不能支持富集结论。
- 空前景、无可测试 GO、输入或程序失败都会返回非零状态并记录原因。任务不会自动编造校准或补造注释。

## 环境与复现

主工具继续使用 ogs2go（既有三工具版本不变）。新增定年后端隔离在同一 WSL 的 ogs2go-dating：R 4.5.3、ape 5.8-1（R 显示 5.8.1）、jsonlite 2.0.0。主程序通过绝对 Rscript 路径调用，无需手动切换环境。

~~~bash
conda create -n ogs2go-dating --file environment/dating-linux-64.explicit.txt
python -m pip install -e . --no-deps --no-build-isolation
~~~

每次运行创建 runs/workflow-* 独立目录，保存 job.json、整体与各步 report.json、输入 SHA256、源码 SHA256、产物 SHA256、conda 版本、命令参数、日志和返回码。超时结束该命令的进程组。初步计划会在执行任何工具前验证所有工具名、参数字段和前向/未知产物引用。首版按声明顺序串行执行，不包含自动恢复、重试、并行调度或资源估算。

本地大库不重复逐文件计算 50GB SHA256；运行记录其清单校验值和组件大小，数据库准备验收已有内容校验记录。doctor 仅检查路径/版本，不替代实际功能验收。

## 来源

- [OrthoFinder 官方仓库](https://github.com/davidemms/OrthoFinder)
- [CAFE5：时间树、模型与功能边界](https://github.com/hahnlab/CAFE5)
- [ape 官方 chronos 实现](https://github.com/emmanuelparadis/ape/blob/master/R/chronos.R)
- [eggNOG-mapper 官方仓库](https://github.com/eggnogdb/eggnog-mapper)

验收结果见 [首版验收](validation/agent-prototype.md) 和 [机器证据](validation/agent-prototype.json)。13 项单元测试及八阶段实际执行通过；完整数据库适配器也已验证。
