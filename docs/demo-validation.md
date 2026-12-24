# 用上游样例验证三种外部工具

此流程实际运行 OrthoFinder、CAFE 和 eggNOG-mapper，适合检查安装是否完整。它独立于网页上的四物种合成项目，也不需要完整的 eggNOG 数据库。

## 下载样例并复现

先[安装主环境](environment-setup.md)，在仓库根目录执行以下命令。下载器从上游取得四个蛋白组、测试库及阳性对照，核对[蛋白组清单](../demo/source-manifest.json)和[测试库清单](../demo/eggnog-fixture-sources.json)。如已有文件内容不匹配，下载器将报错并保留原文件。

~~~bash
conda activate ogs2go
python scripts/download_official_demo.py
python scripts/download_eggnog_fixture.py
python scripts/validate_demo_repeatability.py
~~~

最后一条命令会独立计算两次。完成时应看到 `"status": "passed"`，且 `checks` 的各项均为 `true`。仅想运行一次时，将最后一条换成 `python scripts/run_official_demo.py`。

每轮在 `runs/official-demo-*/` 建立独立目录，包含参数、校验值、命令、报告及工具输出。对比结果保存在第二轮目录下的 `repeatability.json`。排查失败时查看 `logs/repeatability-run-*.stderr.log` 和该轮的 `report.json`。

## v1.0.0 参考结果

2026-12-24 对新下载的数据执行了两次验收。详见[发布验收](validation/release-v1.json)、[参数](../config/demo.json)和[环境锁](../environment/conda-linux-64.explicit.txt)。

| 检查项 | 两轮共同结果 |
| --- | ---: |
| 物种数 | 4 |
| 输入蛋白数 | 2,733 |
| OrthoFinder 同源组数 | 599 |
| CAFE 输入家族数 | 388 |
| eggNOG 阳性对照注释行数 | 2，其中 1 条含 GO |
| 样例物种注释行数 | 3 |

比较器校验版本、输入和配置哈希、关键计数、OG 成员、CAFE 输入计数与注释内容。CAFE 的模拟 p 值和树文件的浮点字节可能随运行变化。此前的[历史对比](validation/demo-repeatability.json)仅作为旧版本的复核记录。

这批上游样例是支原体蛋白组，用于检查软件接口。CAFE 使用人工超度量树与固定 λ = 0.01，注释使用小型测试库。请勿据此推断真核生物演化或正式研究结论。真实数据请按[数据库指南](eggnog-database.md)和[工作台说明](web.md)准备。
