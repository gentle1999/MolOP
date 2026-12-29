# 编解码器注册表

公开的解析和转换接口使用 `molop.io.codec_registry.default_registry`。如果只想查看内置格式，
可以另外创建一个关闭自动加载的注册表。[转换矩阵](../../reference/conversion_matrix.md)也采用这种方式。

```python
from molop.io.codec_registry import Registry
from molop.io.codecs.catalog import load_builtin_codecs

registry = Registry(autoload_defaults=False)
load_builtin_codecs(registry)
modes = registry.get_writer_requirements("xyz", domain="frame")
print([mode.name for mode in modes])
```

??? example "运行结果"

    ```text
    ['geometry']
    ```

`get_writer_requirements` 默认查询文件级写出器，设置 `domain="frame"` 可查询单帧写出器。
该方法返回所选写出器的声明。要检查某个具体输入能否转换，使用
[`check_export`](../contracts/model.md)。未提供声明的旧插件可能返回空元组。
读写两个入口的注册方式见[插件注册](plugins.md#registration)。

## 注册表方法

::: molop.io.codec_registry.Registry
