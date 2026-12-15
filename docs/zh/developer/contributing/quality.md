# 开发环境与质量门禁

本页面向源码贡献者，不是终端用户安装流程。

## 建立环境

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync
```

## 常用检查

```bash
uv run ruff format . --check
uv run ruff check .
uv run mypy src
uv run pyright
uv run pytest --no-cov -q
```

仓库聚合门禁：

```bash
make check
```

## 复测解析性能

在仓库根目录运行基准。省略 `--case` 会运行全部场景，`--help` 可查看可选场景。

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_parsing.py --case orca --case orca-input --repeat 3
PYTHONPATH=src uv run --no-sync python scripts/benchmark_parsing.py --case gaussian --repeat 1
```

脚本预热后计时，每个场景输出一行 JSON。磁盘场景测量 `AutoParser` 读文件和构建模型的耗时。
`gaussian-bytes-lf` 和 `gaussian-bytes-crlf` 从已读入的字节开始，测量 `AutoBytesParser` 自动识别格式和提取末帧的耗时。
汇总、分子图重建和格式转换不计入解析时间。

比较版本时，在同一环境中将 `PYTHONPATH` 分别指向两个版本的源码目录，交替运行同一脚本。
先检查 `source` 指向预期版本，再核对 `counts_sha256`。散列值相同表示文件名和逐文件帧数一致，计算结果还需要用数值测试核对。
用 `seconds` 查看每轮耗时，用 `median_seconds` 比较中位数。Linux 下单独运行一个单进程场景并指定 `--repeat 1`，
还会输出包含导入和预热的进程峰值内存 `peak_rss_kib`，单位为 KiB。

## 文档检查

```bash
uv run rumdl check README.md README.zh.md $(rg --files docs -g '*.md')
uv run pytest -q tests/test_documentation_examples.py --no-cov
uv run pytest -q tests/format_feature_coverage --no-cov
NO_MKDOCS_2_WARNING=1 uv run --frozen --group docs mkdocs build --strict
```

格式能力页面由 hooks/测试维护。修改 reader/writer 后需要运行格式覆盖测试，而不只是构建站点。

## 发布流程

发布需要在 GitHub 上手动创建。将发布改动合并到 `main` 后，打开[新建 release 页面](https://github.com/gentle1999/MolOP/releases/new)，
创建一个从 `main` 指向的 `v*` tag（例如 `v0.2.13`），填写 release 内容并发布。

生成的 `v*` tag 事件会触发 `.github/workflows/ci.yaml` 和 `.github/workflows/docs-deploy.yml`。质量、构建、文档和测试门禁全部通过后，
CI 会把构建产物上传到已存在的 GitHub Release，并通过 Trusted Publishing 发布到 PyPI。文档 workflow 会发布版本化文档并更新 `latest` 别名。
发布前确认两个 workflow 都已成功。

## 提交前

```bash
git diff --check
git status --short
```

确认没有把本地日志、构建目录或无关用户改动加入提交。
