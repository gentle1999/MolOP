# molop.io

本页面提供了 `molop.io` 模块的 API 参考。

单文件解析可使用轻量入口 `AutoFileParser`：它自动检测格式并直接返回一个 file 级对象，
不会构造 batch parser，也不会调度 worker 进程。对于调用方已经持有的文本、bytes 或文本/二进制流，
可使用 `AutoMemoryParser`、`AutoTextParser` 和 `AutoBytesParser`；传给 `AutoMemoryParser` 的字符串始终按源文本处理，
不会当作路径。批量解析仍使用 `AutoParser`，它接受单个路径、
glob 或路径可迭代对象并返回 `FileBatchModelDisk`。需要显式控制批量解析或路径模式拆分时，再使用
`FileBatchParserDisk` 和 `split_path_pattern` 等底层辅助 API。

[转换矩阵](../conversion_matrix.md)列出已注册的写出器。可以在文件或帧上调用
`check_export` 和 `format_transform`。各层级的返回类型见[转换行为](../behavior/transforms.md)。

::: molop.io
    options:
      members:
        - AutoFileParser
        - AutoMemoryParser
        - AutoTextParser
        - AutoBytesParser
        - split_path_pattern

::: molop.io.FileBatchParserDisk.FileBatchParserDisk
    options:
      members: [parse, parse_with_report, iter_outcomes]
      show_if_no_docstring: true
      docstring_style: null
