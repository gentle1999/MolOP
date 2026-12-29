# 开发环境与质量门禁

修改源码或文档时，在仓库根目录执行以下检查。

## 建立环境

```bash
git clone https://github.com/gentle1999/MolOP.git
cd MolOP
uv sync --frozen
```

## 选择检查范围

| 命令 | 检查范围 |
| --- | --- |
| `make check` 或 `make check-fast` | 用 Ruff 检查格式和代码质量，运行 mypy 和 Pyright，核对两组自动生成的类型存根。测试和文档检查需另行运行。 |
| `make test-science` | 运行常规测试，跳过 `stress` 和 `orca_output_corpus`，不统计覆盖率。 |
| `make test-orca` | 运行标记为 `orca_output_corpus` 的测试，需要可选的 ORCA 输出样本集。 |
| `make test-native` | 运行 `tests/test_log_stress.py` 中的独立进程压力测试。 |
| `make check-docs` | 检查 Markdown、严格构建站点，运行文档示例、双语一致性、插件示例和格式覆盖测试。 |
| `make check-release` | 运行静态检查、样本集测试、压力测试、文档格式检查与构建，核对锁文件，运行常规测试并要求覆盖率达到 85%，最后构建和检查发布包。 |

修改格式时，先运行对应格式的测试。下面的命令还会检查通用层与格式层的分工、解析器规范、四模块示例和写出器声明。

```bash
uv run pytest --no-cov -q tests/test_io_codec_architecture.py tests/test_parser_style_invariants.py \
  tests/test_developer_format_example.py tests/format_feature_coverage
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

## 复测完整解析和格式转换

`benchmark_conversion.py` 每轮重新读取所有文件和全部帧，将结果写入独立的临时目录。
`mixed` 使用上手示例包中的 8 个文件，`gaussian` 使用 `tests/test_files/g16log/` 中的日志。
两份旧版日志含有跨行拆分的 UTF-8 字符，脚本使用 `source_decode_errors="surrogateescape"` 保留原始字节。
也可以用 `--inputs` 指定文件。用 `--jobs` 设置并行度，`--write-jobs` 单独设置转换阶段的并行度。

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case mixed --format sdf
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case gaussian --jobs 4 --write-jobs 1
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case mixed --format smi --strategy checked
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --inputs tests/test_files/add_7_density1.cub --format cube --strategy staged
```

| `--strategy` | 解析后的计时阶段 |
| --- | --- |
| `direct`（默认） | `convert` 包括 `format_transform` 内部预检、所需计算、渲染和写盘 |
| `checked` | `check` 生成可复用计划，`execute` 使用计划并写盘 |
| `staged` | `check` 后先在内存中 `render`，再用同一计划 `publish`。后者包含依赖、路径检查和写盘 |

默认预热 1 轮，计时 3 轮。用 `--warmup` 和 `--repeat` 调整。
`median_seconds.total` 是每轮从 `AutoParser` 到写盘返回的总耗时中位数。
模块导入、解压、计时后的校验和清理不计入耗时。
默认每个输入合并写出所有帧，单帧格式可加 `--split`。
脚本核对逐文件帧数、帧索引和输出字节。缺少输入、转换失败或结果不完整时会报错。
比较吞吐量时，先核对 `counts_sha256`、`output_files`、`modes` 和 `warnings`。

### 检查连续批次的内存占用

在同一进程中重复解析和写出，观察每轮释放结果后还占用多少内存。先固定并行度，再用
`--inputs` 换成自己的文件。保留首轮有助于看清加载解析器和启动工作进程的开销。

```bash
PYTHONPATH=src uv run --no-sync python scripts/benchmark_conversion.py --case gaussian --jobs 8 --warmup 0 --repeat 12 --memory
```

JSON 中的 `memory_bytes` 按运行顺序记录每轮的 `parsed`（解析后）、`written`（写盘后）和
`released`（脚本放开批次、计划和报告的引用后）。如有预热轮，也会记录在开头。
采样耗时单独扣除。脚本在此模式下保留 Python 的自动垃圾回收行为，阶段之间的瞬时峰值可能高于采样值。

比较各轮的 `released.pss` 和 `released.parent_pss`，可以区分整个进程树和主进程的变化。
按比例分摊共享页的 `pss` 和只计算私有页的 `uss` 取决于平台支持。
直接相加的常驻内存 `rss` 会重复计算共享页。遇到权限限制时，`unavailable` 记录采样失败次数，
脚本省略无法完整统计的总量。若占用持续上升，先核对采样成功的进程数 `processes`，
再检查调用方是否保留了上一批的帧或转换计划。复用的工作进程和内存分配器也会保留部分内存。

## 文档检查

文档环境、Notebook 执行、实时预览和 `make check-docs` 见[文档贡献](documentation.md)。
只构建站点会漏掉示例运行以及写出要求与实际转换结果的一致性检查。

## 发布流程

将发布改动合并到 `main` 后，在 GitHub 的[新建发布页面](https://github.com/gentle1999/MolOP/releases/new)
填写发布说明，从 `main` 创建标签并发布。稳定版标签采用 `vX.Y.Z` 格式。

推送标签会触发 `.github/workflows/ci.yaml` 和 `.github/workflows/docs-deploy.yml`。各项检查通过后，
CI 会把构建产物上传到 GitHub Release，并通过 Trusted Publishing 发布到 PyPI。文档工作流发布版本快照，
并检查该标签是否符合更新 [`latest`](../release/versioning.md) 的条件。对外宣布版本前确认两个工作流都已成功。

## 提交前

```bash
git diff --check
git status --short
```

确认没有把本地日志、构建目录或无关用户改动加入提交。
