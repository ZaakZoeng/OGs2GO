# OGs2GO 的两种任务入口

[本地工作台](../docs/web.md)的入口是分析概览中的研究助手。数据与工具实现位于 Python 包，方便从 CLI 和服务复用。

| 环节 | 模块 | 可执行操作及限制 |
| --- | --- | --- |
| 研究问题 | [evidence.py](../src/ogs2go/evidence.py) | 从中文、物种代码、图中 N 编号及 GO、OG 编号定位操作。Qwen3 只提议有限字段，程序优先解析明确的编号、方向和问题类型 |
| 输入及工具执行 | [jobs.py](../src/ogs2go/jobs.py) | 处理蛋白组与树，调用本地工具注册表，独立记录工作目录、日志与输入输出校验值 |
| 数据分析 | [atlas.py](../src/ogs2go/atlas.py) | 解析 CAFE 节点、筛选合格背景、计算三种 GO ORA，回溯条目和前景成员 |
| 证据整合 | [evidence.py](../src/ogs2go/evidence.py) | 并发检索、标识去重、GO 名称核对、关联本地统计，给出可复核来源和待验证假设 |
| 服务与报告 | [web.py](../src/ogs2go/web.py) 和 [前端](../src/ogs2go/static/) | 保存记录，提供分支图、筛选、下载和综合报告 |

明确指定节点和单一变化方向的富集问题可直接计算。蛋白集合、联网解读和新项目先在网页核对参数再提交。本地模型不执行 shell、不生成文件路径、不负责数值检验。若模型未启动，仍可使用表单、规则路由、统计与检索。检索证据和模型解释分别展示。

先前的结构化命令行入口保留在 [agent.py](../src/ogs2go/agent.py)，支持 compare_species、date_species 和 node_family_enrichment。可使用 [示例](../config/agent-request-demo.json) 配合 ogs2go agent 生成计划，传入 --execute 开始执行。旧 CLI 的节点配方与网页全物种 OG 并集注释口径不同，详见[原版说明](../docs/tools-and-agent.md)。
