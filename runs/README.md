# 本地运行结果

本目录的计算产物由 Git 忽略。备份和共享前请核查蛋白 ID、研究问题、配置及导出的明文报告。

- `web/preview/` 是合成演示，`web/<项目编号>/` 保存新建任务及各自的项目历史。
- `workflow-*/` 保存结构化 CLI 的任务配方、各阶段输入、输出与报告。
- `official-demo-*/` 保存上游工具验收，每次独立创建。`config.json` 是参数快照，`input-checksums.json` 是输入指纹，`commands.json` 是命令记录，`report.json` 给出状态和指标。重复运行的第二个目录还含 `repeatability.json`。
- `eggnog-full-validation-*/` 保存完整数据库的功能验证。

详细步骤见[三工具验收](../docs/demo-validation.md)与[工作台指南](../docs/web.md)。
