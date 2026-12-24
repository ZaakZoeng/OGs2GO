# OGs2GO

**面向真核生物的跨物种基因家族功能解释助手** · v1.0.0 · [English quick start](docs/quickstart.en.md) · [更新记录](CHANGELOG.md) · [MIT](LICENSE)

OGs2GO 把多个物种的蛋白组整理成一份交互式报告。你可以从一组蛋白找到其他物种的同源成员，也可以从一条演化分支找到发生扩张或收缩的家族，再追溯每个富集条目的支持成员和文献线索。

| 你的目标 | 从这里开始 | 需要准备 |
| --- | --- | --- |
| 体验报告、助手和三种 GO 富集 | [快速体验](#快速体验) | Git、Python 3.11 和浏览器 |
| 验证三种外部工具能否协同运行 | [工具验收](docs/demo-validation.md) | Linux x86-64、Conda 和小型测试数据 |
| 分析自己的蛋白组 | [新建分析](#新建分析) | Linux x86-64、Conda、完整 eggNOG 核心库和至少两个物种 |

![四物种模拟项目的分析概览，包含同源组统计、交互式物种树和研究助手](docs/images/overview.png)

## 快速体验

以下命令在 Linux 或 Windows 的 WSL Ubuntu 终端中执行。请先安装 Git 和带 `venv`、`pip` 的 Python 3.11。首次安装依赖需要联网。后续命令均在仓库根目录运行。

~~~bash
git clone https://github.com/ZaakZoeng/OGs2GO.git
cd OGs2GO
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
python -m ogs2go web
~~~

保持终端开启，在同一台电脑上打开 [四物种交互演示](http://127.0.0.1:8765/#preview/overview)。首次启动自动生成模拟项目，无需蛋白文件、数据库或大模型。打开后应看到 **4 个物种、436 条蛋白、100 个同源组（OG）**。

1. **看同源组。** 在“分析概览”中点击交集柱或共享矩阵。进入“同源组图谱”查看各物种的拷贝数和成员 ID。
2. **问一条分支。** 在研究助手输入“请计算 N5 分支显著扩张的家族富集”。保持默认参数，前景应为 11 个 OG，合格背景为 51 个 OG，9 个 GO 条目中有 2 个通过 BH 校正。点击命中数核对成员。
3. **比较蛋白。** 在“功能富集”选择“单物种蛋白”，选择 Alba，点击“填入示例”和“计算 GO 富集”。应匹配 12 个 ID，背景为 116 条蛋白。改选“跨物种同源”并重新计算，逐物种查看同源成员的富集结果。
4. **保留证据。** 点击 GO 编号进入“证据解读”，按需勾选公共检索。通过“记录与数据”重开分析，或在“导出报告”中下载独立 HTML、通过浏览器打印保存 PDF。

演示使用合成的拷贝数、注释关联、枝长和概率。网页会实际计算富集统计，演示本身不会运行生信工具，其结果仅供教学。

完成后在终端按 `Ctrl+C` 停止服务。再次使用时，在仓库根目录激活 `source .venv/bin/activate` 后运行 `python -m ogs2go web`。端口冲突时可加 `--port 8766` 并相应修改浏览器地址。

## 新建分析

### 1. 安装分析环境

在装有 **Linux 版 Conda 和 curl** 的 x86-64 Linux 或 WSL 中进入仓库。若刚才激活了 `.venv`，请先运行 `deactivate`。首次安装执行以下命令。已有 `ogs2go` 环境请按[升级说明](docs/environment-setup.md)操作。

~~~bash
bash scripts/install_linux.sh
conda activate ogs2go
python -m ogs2go doctor
~~~

确认 `orthofinder`、`cafe5`、`emapper.py`、`diamond` 均有路径。推荐先用[小型上游样例](docs/demo-validation.md)验证工具安装，所需数据远小于完整库。

### 2. 准备数据库并启动

首次准备 eggNOG 5.0.2 需至少 **100 GiB 可用磁盘**，下载量约 12 GB，解压后核心文件约 51 GB。已准备好数据库的用户可跳过下载。第二条命令下载 GO 本体，供网页显示条目名称并规范编号。

~~~bash
python scripts/prepare_eggnog_database.py
python scripts/update_enrichment_databases.py --go-only
python -m ogs2go web
~~~

完整库的校验与恢复方法见[数据库指南](docs/eggnog-database.md)。如需本地 Qwen3、R 定年或在 PowerShell 中一键启动，请看[环境指南](docs/environment-setup.md)。

### 3. 提交蛋白组

1. 打开[本地工作台](http://127.0.0.1:8765/)，点击“新建分析”，填写项目名。上传 **2–64 个物种**，每个物种一个未压缩的蛋白 FASTA，或从 UniProt 选择蛋白组。建议每个基因保留一个代表蛋白。
2. 为每个物种填写唯一代号，例如 `SpA` 和 `SpB`。使用英文字母开头，限 24 个字母或数字。FASTA 标题中第一个空白字符之前的 ID 用于后续查询，同一物种内须唯一。
3. 需要 CAFE 分支结果时，优先导入有可靠来源的时间树，叶名须与物种代号一致。也可提供替换率树和校准点运行 `ape::chronos`，或选择探索性的 TimeTree 6 参考定年。选择“暂不定年”会跳过 CAFE，仍可完成同源组和蛋白富集分析。
4. 点击“提交分析”。等待流程结束后先检查各阶段状态与注释覆盖率，再查看报告。项目保存在 `runs/web/`，关闭浏览器不影响运行。计算期间请保持服务和电脑运行。

## 如何理解结果

| 网页分析 | 目标集合 | 统计背景 |
| --- | --- | --- |
| 单物种蛋白 | 输入并匹配到的本物种蛋白 ID | 该物种全部输入蛋白 |
| 跨物种同源 | 起始蛋白映射到 OG 后，各物种中这些 OG 的全部成员 | 各物种分别使用自己的全部输入蛋白 |
| 节点家族 | 指定分支的扩张、收缩、显著扩张或显著收缩 OG | 该分支参与对应判定的全部合格 OG，显著方向要求有有效分支概率 |

网页采用单侧超几何检验和 BH 校正。无注释成员仍计入分母。CAFE 分支概率阈值和 GO 富集的校正后 q 值回答不同问题。OG 内成员可能包含旁系同源拷贝，分支富集不能直接证明祖先功能。详见[统计口径与限制](docs/web.md)。

## 文档与复现

- [环境与故障排查](docs/environment-setup.md) · [数据库](docs/eggnog-database.md) · [工作台操作与方法](docs/web.md)
- [三工具重复运行](docs/demo-validation.md) · [v1.0.0 验收记录](docs/validation/release-v1.json) · [测试](tests/README.md)
- [研究助手与权限](agents/README.md) · [结构化 CLI](docs/tools-and-agent.md) · [Enrich4NMS](docs/enrich4nms.md)
- [历史九物种验证](docs/basal-metazoans-validation.md) · [配套绘图](docs/visualization.md) · [目录说明](docs/project-layout.md)

## 数据、许可与贡献

工作台仅监听本机，面向单用户。文件、问题和结果按明文保存在本地。公共证据检索默认关闭，启用后会发送检索主题和 GO 编号。使用 UniProt 或 TimeTree 时会向相应服务提交检索词、蛋白组编号或 TaxID。请勿将本服务直接开放到公网，分享报告前请检查其中的标识符与研究问题。

OGs2GO 源代码采用 [MIT 许可](LICENSE)。外部软件、数据和模型遵循各自条款。请按[第三方来源与引用](THIRD_PARTY.md)注明实际使用的工具与数据版本。欢迎阅读[贡献指南](CONTRIBUTING.md)并提交 [Issue](https://github.com/ZaakZoeng/OGs2GO/issues)。
