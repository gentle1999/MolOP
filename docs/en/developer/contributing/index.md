# Contributing to MolOP

Choose a guide for your change.

- [Developer overview](../index.md)
- [Format development and plugin registration](../extensions/plugins.md)
- [Parser contract](../contracts/parser.md)
- [Model and export contract](../contracts/model.md)
- [Documentation contributions](documentation.md)
- [Development environment and quality gates](quality.md)

For issues, provide a minimal reproducer, exact command, version, and expected result. For code
changes, keep scope clear and add tests plus paired user documentation for new or changed public
behavior.

## Before opening a pull request

1. Run the focused test for the changed behavior.
2. Run `make check-docs` after format or documentation changes.
3. Run `make check` for static and generated stub checks after source changes.
4. Review `git diff --check` and `git status --short`. Include intentional updates to generated
   stubs or matrix snapshots and exclude local logs, build directories and unrelated changes.
