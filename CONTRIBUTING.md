# 参与 OGs2GO

欢迎通过 [Issues](https://github.com/ZaakZoeng/OGs2GO/issues) 提交问题和建议。请附上 OGs2GO 版本、操作系统、Python 或 Conda 版本、最小复现步骤、预期结果和脱敏后的实际输出。优先使用四物种模拟数据复现。请勿公开原始蛋白、未发表的研究问题、完整日志、凭据或本机私有路径。

## 提交改动

1. 在独立分支中修改，保持一次变更集中于一个问题。开发环境可按[快速体验](README.md#快速体验)安装。
2. 添加能重现问题的测试，执行 `python -m unittest discover -s tests -v`。修改网页脚本时再执行 `node --check src/ogs2go/static/app.js`，并在浏览器核对相关页面。
3. 修改统计定义时说明前景、背景、缺失值和多重检验处理。修改工具版本、参数或演示输入时，请更新校验清单和[重复运行验证](docs/demo-validation.md)记录。
4. 提交前检查 `git diff --cached --check` 和 `git diff --cached --stat`。避免提交数据库、权重、真实序列、运行产物或私人配置。
5. 在 Pull Request 中说明动机、变更、已运行的测试与限制。界面截图请使用合成演示项目。

完整工具链及可选后端见[环境指南](docs/environment-setup.md)。历史验收文件用于复核已有结果，新实验请创建独立目录。
