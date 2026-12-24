# 测试

安装[快速体验](../README.md#快速体验)依赖后，在仓库根目录运行下列命令。没有 R clusterProfiler 时仅跳过相关集成用例。

~~~bash
python -m pip check
python -m unittest discover -s tests -v
~~~

若安装了 Node.js，可执行 `node --check src/ogs2go/static/app.js` 检查前端语法。用默认端口启动网页后，在同一仓库的另一终端运行 `python scripts/check_web.py preview` 核对模拟数据源和 6 条分支。

- [三工具重复运行](../docs/demo-validation.md)需要 Linux Conda 主环境和上游样例。
- [完整数据库功能验证](../docs/eggnog-database.md)还需要本地数据库。
- [发布验收摘要](../docs/validation/release-v1.json)分别记录轻量环境、完整环境、浏览器和实际工具结果。
