# 文档贡献

用户文档以任务为入口，中英文核心页面必须成对维护。

## 页面顺序

1. 说明任务和输入。
2. 给出 5-20 行最短可运行示例。
3. 紧跟真实输出、返回形状或生成文件树。
4. 说明常用变体和实际限制。
5. 链接到格式矩阵或精确契约。

终端用户示例使用 `molop`，只有开发环境命令使用 `uv run molop`。快速上手不得依赖
`tests/test_files/`、源码根目录或测试环境变量。

## 核对实现

- 对照 Python 源码和类型提示，核实 API 名称、默认值和可传参数。
- 根据 `molop --help` 和各子命令的帮助核实 CLI 示例。动态参数需[查询当前环境注册的写出器](../contracts/cli.md)。
- [格式概览](../../reference/format_support.md)和各格式详情页应与
  `tests/format_feature_coverage/support_matrix.py` 保持一致。测试会核对页面、注册表和引用的测试函数。
  格式能力或限制有变动时，需要同步修改中英文正文。
- 将示例输入放在 `docs/assets/examples/`。用户示例由 `tests/test_documentation_examples.py` 验证，
  四模块插件示例由 `tests/test_developer_format_example.py` 验证。
- 格式示例需要使用[下载包](../../../assets/examples/format-examples.zip)里的文件时，更新
  `scripts/generate_doc_examples.py` 的 `reference_files()` 清单，用
  `uv run python scripts/generate_doc_examples.py` 重新打包。将来源和许可记录在
  `docs/assets/examples/SOURCE.txt`。测试会逐一对照源文件，并用解压后的数据运行示例。
- [上手示例包](../../../assets/examples/quickstart.zip)由同一脚本中的 `quickstart_files()` 生成。
  `jobs/` 中的 8 份文件用于入门页、常见工作流和 Notebook 02。将配套文件放入 `extras/`，以免改变 `jobs/*` 的匹配结果。
  `page_script()` 按页面顺序提取代码块，生成 `quickstart.py`、`python_api.py`、`concepts.py`、
  `cli.sh` 和 `substitution.py`。修改示例时同步中英文页面，重新打包并核对输出。
  修改汇总表时，重新运行两个语言版本的 Notebook 02，批量汇总页会直接嵌入其中的完整表格。

## 更新格式转换矩阵

[格式转换矩阵](../../reference/conversion_matrix.md)每行对应一个内置的 `WriterMode`。
构建过程只加载内置编解码器，同一目标格式的文件级和帧级声明必须一致。

1. 一起更新[写出器声明](../extensions/plugins.md#writer)、对应的校验和测试。
   如果新增的字段需要单独一列，在 `tests/format_feature_coverage/writer_requirements.py` 的 `LABELS` 中补齐中英文标签。
2. 在 `tests/format_feature_coverage/writer_examples.csv` 中，为每个 `(target, mode)` 保留且只保留一行。
   该文件决定展示顺序和中英文名称。`profile` 取自 `conversion_matrix.py` 的 `PROFILES`。
   `example_options` 使用关键字参数，值写成 Python 字面量，包含所有必传参数。
3. 两种语言的 `reference/conversion_matrix.md` 都需要为每个目标保留一个 `#to-formatID` 锚点，
   紧接标有 `<!-- writer:formatID -->` 的单元格。来源说明使用 `#from-formatID`。
   用注册的格式标识替换 `formatID`。构建时会在单元格中填入各写出方式所需的字段和必传参数。
4. 在仓库根目录更新声明快照和实测结果。

```bash
uv run python tests/format_feature_coverage/writer_requirements.py
uv run python tests/format_feature_coverage/conversion_matrix.py
uv run pytest --no-cov -q tests/format_feature_coverage
```

检查 `docs/assets/writer-requirements.csv` 中的字段和参数变化。`required` 或 `optional` 后的 `+`
表示该信息可以在写出时传参补充。再核对 `docs/assets/frame-conversion-matrix.csv` 和
`docs/assets/conversion-matrix.csv` 中的转换状态和丢失字段。两个文件分别记录不同帧信息组合和样例文件的实测结果。

## 版本元数据

构建脚本 `scripts/mkdocs_hooks.py` 在[文档版本页](../release/versioning.md)展示源码版本、Git ref、
commit 和文档状态，开发版还会显示稳定版。工作流检出源码时使用 `fetch-depth: 0` 以便读取完整标签历史。
Markdown 和模板无需手写发布版本号。部署工作流通过 `mike` 管理版本目录、别名和 `versions.json`。

对于没有 Git 元数据的源码归档，可以设置 `MOLOP_DOCS_SOURCE_VERSION`、`MOLOP_DOCS_RELEASE_VERSION`、
`MOLOP_DOCS_COMMIT`、`MOLOP_DOCS_REF` 和 `MOLOP_DOCS_CHANNEL`。
最后一项接受 `development` 或 `release`。

## 输出渲染

将 Markdown 示例的输出放在单独的 Material 折叠块里。

````markdown
??? example "输出"
    ```text
    ...
    ```
````

命令、输入代码和解释文字放在折叠块外。打印值、返回文本、生成的文件树以及用于核对的其他
产物都遵守这条规则。README 使用原生 HTML `<details>`，因为 GitHub 不渲染 Material admonition。

修改 Notebook 时编辑代码和 Markdown 单元格即可。CI 会在构建文档前用 `nbconvert --execute` 执行
Notebook。`mkdocs-jupyter` 以 `execute: false` 渲染保存的结果。输出、执行计数和 HTML 由工具生成。

要在 Markdown 页面嵌入某个单元格的 HTML 输出，请将下列注释单独放在一行。

`<!-- notebook-output: examples/02-batch-summary-filter-select.ipynb#batch-summary -->`

构建脚本按当前语言目录定位 Notebook。必须恰有一个单元格使用该 `id`，且已保存 `text/html` 输出。
直接将 DataFrame 的 HTML 复制到 Markdown 会导致页面内容无法随 Notebook 更新。

## 主题模板

共享的 MkDocs 模板放在 `docs/overrides/`。`mkdocs.yml` 用 `theme.custom_dir` 加载模板，
并用 `exclude_docs` 排除该目录，避免把模板源码复制到站点。

## 新页面

在同一次变更中添加 `docs/zh/` 和 `docs/en/` 下的对应页面，更新 `mkdocs.yml` 导航，并为可执行示例补充测试。

更新已有页面时，也应同步中英文的能力声明、限制、API 字段、默认值、单位和示例参数。
双语检查会核对链接目标、API 渲染范围、表格及示例计算逻辑。正文含义仍需人工复核。

## 预览与校验

在仓库根目录安装文档依赖。`make docs-serve` 使用 `mkdocs.dev.yml` 在 `127.0.0.1:8000` 启动实时预览，
同时监听 `src/molop/` 和写出矩阵相关文件。修改 `scripts/mkdocs_hooks.py` 后，
重启预览服务以加载新的 Python 钩子。

```bash
uv sync --frozen --group docs
make docs-serve
```

如果 Notebook 代码有改动或缺少已保存的 HTML，请先执行 Notebook。
下面的 CI 命令会原地更新输出，还可能生成示例文件，提交前请核对变动。

```bash
uv run --frozen --group docs jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=120 --ExecutePreprocessor.kernel_name=python3 \
  docs/zh/examples/*.ipynb docs/en/examples/*.ipynb
```

运行 `make check-docs` 检查 Markdown、严格构建站点，执行示例、双语一致性和格式覆盖测试。
CI 会在此之前单独执行 Notebook。

```bash
make check-docs
```
