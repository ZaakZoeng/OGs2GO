# 第三方来源与引用

OGs2GO 代码采用 [MIT](LICENSE) 许可。分析工具通过用户安装的环境调用，模型权重、完整数据库、上游样例蛋白和测试数据库均由用户按需下载。各项资源的使用和再分发须遵循原发布方条款。论文中请同时说明实际软件版本、数据库快照、过滤规则、时间树来源和测试背景。

## Gene Ontology

[Gene Ontology Consortium](https://geneontology.org/) 的 Gene Ontology 数据依据 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。[演示生成器](src/ogs2go/preview.py) 从 2026-07-26 版中选取 9 个术语编号、英文名称及命名空间，缩写命名空间并转换数据格式。模拟物种、蛋白与术语的关联由项目生成。运行真实分析时请引用实际使用的版本，参阅 [GO 引用与许可说明](https://geneontology.org/docs/go-citation-policy/) 和 [The Gene Ontology knowledgebase in 2026](https://doi.org/10.1093/nar/gkaf1292)。

## 外部分析程序和数据

| 用途 | 来源与复现线索 |
| --- | --- |
| 同源推断 | [OrthoFinder](https://github.com/davidemms/OrthoFinder) · [官方样例清单](demo/source-manifest.json) |
| 家族扩张和收缩 | [CAFE5](https://github.com/hahnlab/CAFE5) · [本项目的参数](config/demo.json) |
| 功能注释 | [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) · [eggNOG 5.0.2 数据库](https://downloads.eggnogdb.org/emapper/emapperdb-5.0.2/) · [小型测试库清单](demo/eggnog-fixture-sources.json) |
| 树和时间 | [R ape](https://cran.r-project.org/package=ape) · [TimeTree](https://www.timetree.org/) · 研究者提供的原始校准文献 |
| 富集与扩展 | [SciPy](https://scipy.org/) · [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/) · [KEGG](https://www.kegg.jp/kegg/legal.html) |
| 本地模型 | [Qwen3-4B GGUF](https://huggingface.co/Qwen/Qwen3-4B-GGUF) · [ModelScope](https://www.modelscope.cn/models/Qwen/Qwen3-4B-GGUF) · [llama.cpp](https://github.com/ggml-org/llama.cpp) |

锁定版本与其他依赖见 [environment/](environment/)。引用外部数据时请保留访问日期和来源记录，特别是可能更新的注释、本体与时间估计。

## 检索与设计参考

- 物种和证据来源包括 [UniProt](https://www.uniprot.org/)、[QuickGO](https://www.ebi.ac.uk/QuickGO/)、[Europe PMC](https://europepmc.org/) 和 [Crossref](https://www.crossref.org/)。请核对原始文献、摘要的使用条件与研究对象。
- 交互分析参考 [OrthoVenn](https://orthovenn.com/)。助手的工具选择和证据组织参考 [BRAD](https://github.com/Jpickard1/BRAD)。工作台与本地路由由 OGs2GO 实现。
