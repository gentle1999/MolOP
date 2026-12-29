---
template: docs-version.html
---

# 文档与 MolOP 版本

通过版本选择器切换到与本地 MolOP 对应的文档。本页的版本信息列出源码版本、Git ref 和 commit。
开发版还显示稳定版供对照。报告 API 与文档不一致时，请一并提供这些信息。

## 两种文档状态

| 状态 | 含义 |
| --- | --- |
| 开发版文档 | 从 `main` 或本地开发环境构建，可能包含本地 PyPI 安装包尚未提供的 API。 |
| 发布版文档 | 按发布标签构建的独立版本快照，包括预发布快照。 |

部署工作流为 `main` 设置别名 `dev`，把符合规则的发布标签分别部署到 `/<版本>/`。根地址默认进入
`latest`。新的稳定版可以更新这个别名。预发布版本和早于当前稳定版的标签各自保留独立快照。
更新 `latest` 时，工作流还会从主线重新构建 `main` 和 `dev`，让版本信息显示新的稳定版。

需要回填文档时，在部署工作流的 `workflow_dispatch` 中将 `source_ref` 设为目标标签。
回填历史快照时保持 `update_latest` 为 `false`。`scripts/resolve_docs_version.py` 会在更新别名前
核对目标标签和线上版本。

本地构建默认根据 Git 状态判断文档版本，部署时可以显式指定。如果工作区干净，且检出的提交
恰好对应当前历史中最新的稳定版标签，本地构建会标记为发布版。其他本地构建默认为开发版。

## 核对本地版本

```bash
python -c "import molop; print(molop.__version__)"
```

将输出与本页的源码版本对照。

- 通过 PyPI 安装时，选择对应发布版的文档快照。
- 需要验证开发版新增 API 时，安装对应文档页面上显示的 commit。

```bash
uv add "molop @ git+https://github.com/gentle1999/MolOP.git@COMMIT"
```

将 `COMMIT` 替换为本页显示的 commit。生产环境和可复现实验应固定发布版本或完整 commit。

## 插件兼容性

第三方 reader/writer 插件应在 `pyproject.toml` 中声明经过测试的 MolOP 版本范围。若插件依赖开发版文档中的新接口，应先固定主线 commit 进行开发测试。发布插件前，等待该接口进入正式 MolOP 版本并更新依赖下限。

插件接入方式见 [格式开发与插件注册](../extensions/plugins.md)。
