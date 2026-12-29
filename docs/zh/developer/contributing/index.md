# 贡献 MolOP

根据改动范围选择开发者文档。

- [开发者概览](../index.md)
- [格式开发与插件注册](../extensions/plugins.md)
- [解析器契约](../contracts/parser.md)
- [模型与写出契约](../contracts/model.md)
- [文档贡献](documentation.md)
- [开发环境与质量门禁](quality.md)

提交 issue 时提供最小复现文件、完整命令、版本和预期结果。提交代码时保持改动范围清晰，并为
新增或变化的公共行为补充测试与中英文文档。

## 提交 pull request 前

1. 运行变更行为对应的针对性测试。
2. 修改格式或文档后运行 `make check-docs`。
3. 修改源码后运行 `make check`，检查代码和自动生成的类型存根。
4. 查看 `git diff --check` 和 `git status --short`，确认提交包含本次更新的存根或矩阵快照，排除本地日志、构建目录和无关改动。
