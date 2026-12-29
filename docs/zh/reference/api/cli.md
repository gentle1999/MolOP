# molop.cli

`molop` 命令的入口是 `molop.cli.app:app`。命令选项和示例见 [CLI 命令参考](../cli.md)。

以下函数实现[命令规划与执行](../../developer/contracts/cli.md)。`build_plan` 检查操作链，
`execute_plan` 执行计划，`render_result` 格式化终端输出。在 Python 中可以直接调用[解析接口](io.md)。

::: molop.cli.state_machine
    options:
      members: [parse_dynamic_options, build_plan, validate_plan, execute_plan, render_result]
      show_if_no_docstring: true
