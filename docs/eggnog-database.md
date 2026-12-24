# 准备分析数据库

网页的模拟项目无需数据库。[三工具验收](demo-validation.md)只用小型测试库。分析用户提交的蛋白组时，eggNOG-mapper 2.1.15 使用完整的 **eggNOG 5.0.2 DIAMOND 核心库**。仓库只提供配置、下载器和哈希记录。

## 1. 下载与解压

在[主环境](environment-setup.md)中执行下列命令。下载器需要 curl、HTTPS 访问和数据库所在分区至少 100 GiB 可用空间，分析输出另计。已有完整库时先核对配置与文件，可直接验证。

~~~bash
conda activate ogs2go
python scripts/prepare_eggnog_database.py
~~~

数据来自 [eggNOG 下载站](https://downloads.eggnogdb.org/emapper/emapperdb-5.0.2/)，存放在 `databases/eggnog-5.0.2/`。[项目配置](../config/databases.json)中 `eggnog.data_dir` 指向该目录。三个压缩包合计约 12.06 GB，解压后约 50.94 GB。下载缓存和分片另占空间。下载器不会安装 Pfam、MMseqs2 或 novel-families 扩展库。

| 解压文件 | 参考字节数 |
| --- | ---: |
| eggnog.db | 41,370,988,544 |
| eggnog.taxa.db | 278,003,712 |
| eggnog.taxa.db.traverse.pkl | 6,628,719 |
| eggnog_proteins.dmnd | 9,285,439,161 |

在数据库目录查看 `download-status.json` 和 `manifest.json`。网络中断后可重复运行同一命令以复用分片。若来源元数据或压缩包校验值变化，请保留原数据并核查版本，避免混合不同快照。[参考 SHA256](validation/eggnog-download.json)由项目在下载时计算，非上游签名。

## 2. 检查数据库是否可用

下列两个下载脚本提供验收用的小型数据。已有匹配数据时会校验并复用。最后一个命令检查 SQLite 表结构、数据库版本、DIAMOND 索引以及实际注释。

~~~bash
python scripts/download_official_demo.py
python scripts/download_eggnog_fixture.py
python scripts/validate_eggnog_database.py
~~~

查看 `databases/eggnog-5.0.2/validation.json` 和 `runs/eggnog-full-validation-*/report.json`。项目的[历史功能验收](validation/eggnog-full-database.json)中，2 条阳性对照与 5 条样例蛋白均获得注释。常规验证不做全库 SQLite 扫描。历史全库扫描未完成，需要时可额外传入 `--full-sqlite-check`，耗时较长。

## 3. 准备 GO 术语

~~~bash
python scripts/update_enrichment_databases.py --go-only
~~~

此命令下载最新 GO 本体，记录来源、版本与哈希，设置本机 `databases/enrichment/web-go.json`。新网页项目优先使用该快照。若缺少本体，仍可按注释表中的原始 GO 编号计算，缺少术语名称和同义编号规范化。请在运行前保存版本信息，跨项目比较时使用一致的参考数据。

只有独立的 [Enrich4NMS](enrich4nms.md) GO/KEGG 联合分析才需要考虑下载 KEGG 表。核对外部数据使用条款后，可不带 `--go-only` 运行更新脚本。该模式将修改 `config/databases.json` 中的参考路径，提交代码前请检查本地配置差异。
