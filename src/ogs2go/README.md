# OGs2GO 主程序包

从仓库根目录启动，应用按该路径读取 config、数据库和项目记录。

~~~bash
python -m ogs2go web
python -m ogs2go doctor
python -m ogs2go tools
python -m ogs2go plan config/agent-demo.json
python -m ogs2go workflow config/agent-demo.json
~~~

网页服务入口为 web.py，异步工作流在 jobs.py，图谱与三类富集在 atlas.py，问题路由、模型和公共检索在 evidence.py。浏览器资源随包安装。结构化接口由 agent.py、core.py、tools.py 和 enrich4nms.py 提供。

- [网页使用和科学边界](../../docs/web.md)
- [研究助手的工具与权限](../../agents/README.md)
- [九物种流程及原始运行](../../docs/basal-metazoans-validation.md)
