# molop.cli

The `molop` executable starts at `molop.cli.app:app`. See the
[CLI command reference](../cli.md) for options and examples.

The functions below implement [command planning and execution](../../developer/contracts/cli.md).
`build_plan` checks the operation chain, `execute_plan` runs it and `render_result`
formats the terminal result. Python applications can call [the parsing API](io.md)
directly.

::: molop.cli.state_machine
    options:
      members: [parse_dynamic_options, build_plan, validate_plan, execute_plan, render_result]
      show_if_no_docstring: true
