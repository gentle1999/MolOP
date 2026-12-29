# 安装

MolOP 需要 Python 3.10 或更高版本。请先激活准备使用的 Python 环境，再用 pip 安装发布版。

```bash
pip install molop
```

## 验证

```bash
python -c "import molop; print(molop.__version__)"
molop --version
molop --help
```

请确认 `molop --help` 列出了 `parse` 命令。两条版本查询命令应输出相同的版本号。
如果不一致，请检查 `python` 和 `molop` 是否来自同一环境。

??? example "验证输出"

    ```text
    <version>
    molop, version <version>
    Usage: molop [OPTIONS] COMMAND [ARGS]...
    ...
      parse       Parse files into a FileBatchModelDisk state, then run...
    ```

帮助文本和可用参数随版本变化，阅读时请[选择与安装版本对应的文档](../developer/release/versioning.md)。

## 常见问题

???+ note "从源码检出建立开发环境"
    需要可编辑源码环境时，请使用[开发环境与质量门禁](../developer/contributing/quality.md)。面向终端用户的
    示例假设 `molop` 命令已经位于 `PATH`。

### 导入 RDKit 和 Open Babel 时发生原生崩溃

如果先导入 Open Babel，再导入 RDKit，可能触发原生 segmentation fault。使用 MolOP 时先导入
MolOP；如果直接导入这两个原生库，请先加载 RDKit：

```python
import molop
from rdkit import Chem
from openbabel import pybel
```

MolOP 会在初始化 Open Babel 前先加载 RDKit，以避免原生库冲突。

## 开发环境

源码检出、`uv sync` 和测试命令属于贡献者流程，见[开发环境与质量门禁](../developer/contributing/quality.md)。

## 下一步

用[5 分钟上手](quickstart.md)中的示例包批量处理不同格式的计算输出。
