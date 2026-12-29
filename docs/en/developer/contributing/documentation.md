# Documentation contributions

User documentation starts from tasks, and core Chinese/English pages are maintained in pairs.

## Page order

1. State the task and input.
2. Provide a 5-20 line shortest runnable example.
3. Follow it with real output, return shape, or generated file tree.
4. Explain common variants and actual limitations.
5. Link to the format matrix or exact contract.

End-user examples use `molop`; only development environment commands use `uv run molop`. The quick
start must not depend on `tests/test_files/`, a source root, or test environment variables.

## Check the implementation

- Verify API names, defaults and accepted arguments in the Python source and type hints.
- Compare CLI examples with `molop --help` and subcommand help. For dynamic options,
  [query the writer](../contracts/cli.md) registered in the test environment.
- Keep the [format overview](../../reference/format_support.md) and individual format pages
  in sync with `tests/format_feature_coverage/support_matrix.py`. Tests compare these pages
  with the catalog and check that the referenced test functions still exist. Edit the prose
  in both languages when capabilities or limitations change.
- Store runnable inputs in `docs/assets/examples/`. Cover user examples in
  `tests/test_documentation_examples.py` and the four-module plugin in `tests/test_developer_format_example.py`.
- If a format example uses a file from the [download archive](../../../assets/examples/format-examples.zip),
  update `reference_files()` in `scripts/generate_doc_examples.py` and rebuild it with
  `uv run python scripts/generate_doc_examples.py`. Record the source and licenses in
  `docs/assets/examples/SOURCE.txt`. Tests compare the archive with those files and run the
  examples against the extracted download.
- The [quickstart archive](../../../assets/examples/quickstart.zip) uses `quickstart_files()` in the same script.
  The getting started pages, workflows and Notebook 02 share the eight files in `jobs/`. Put supporting files in `extras/` to keep the `jobs/*` matches stable.
  `page_script()` extracts code blocks in page order to create `quickstart.py`, `python_api.py`, `concepts.py`,
  `cli.sh` and `substitution.py`. Update both languages, rebuild the archive and check the output.
  When the summary changes, rerun both versions of Notebook 02. The batch guide embeds its full table.

## Update the conversion matrix

Each [conversion matrix](../../reference/conversion_matrix.md) row describes one built-in
`WriterMode`. The build reads a registry containing only built-in codecs. The file and frame
declarations for each target must agree.

1. Update the [writer declaration](../extensions/plugins.md#writer), its validation and its tests together.
   If a new field needs a column, add both labels to `LABELS` in `tests/format_feature_coverage/writer_requirements.py`.
2. In `tests/format_feature_coverage/writer_examples.csv`, keep exactly one row per `(target, mode)`.
   The CSV determines display order and translated names. Choose a `profile` from `PROFILES` in
   `conversion_matrix.py`. Use keyword arguments with Python literal values in `example_options`
   and include every mandatory argument.
3. In both versions of `reference/conversion_matrix.md`, keep one `#to-formatID` anchor followed
   by a `<!-- writer:formatID -->` cell per target. Use `#from-formatID` for source notes. Replace
   `formatID` with the registered identifier. The build fills the cell with each mode's required
   fields and mandatory arguments.
4. Refresh the declaration snapshot and the actual trial results from the repository root.

```bash
uv run python tests/format_feature_coverage/writer_requirements.py
uv run python tests/format_feature_coverage/conversion_matrix.py
uv run pytest --no-cov -q tests/format_feature_coverage
```

Review `docs/assets/writer-requirements.csv` for field and argument changes. A `+` after
`required` or `optional` marks information that can be supplied at export. Check status and
omitted fields in `docs/assets/frame-conversion-matrix.csv` and `docs/assets/conversion-matrix.csv`.
These files record runs on frame profiles and sample files, respectively.

## Version metadata

The build hook in `scripts/mkdocs_hooks.py` supplies the source version, Git ref, commit and
channel for the [versions page](../release/versioning.md). Development builds also display the stable release.
Use `fetch-depth: 0` for workflow checkouts so the hook can inspect tags. Keep release numbers
out of Markdown and templates. The deployment workflow manages version directories, aliases
and `versions.json` through `mike`.

For a source archive without Git metadata, set `MOLOP_DOCS_SOURCE_VERSION`,
`MOLOP_DOCS_RELEASE_VERSION`, `MOLOP_DOCS_COMMIT`, `MOLOP_DOCS_REF` and `MOLOP_DOCS_CHANNEL`.
The channel accepts `development` or `release`.

## Output rendering

Put the output of a Markdown example in a separate, collapsible Material block.

````markdown
??? example "Output"
    ```text
    ...
    ```
````

Keep commands, input code, and explanations outside the block. This applies to
printed values, returned text, command output, generated file trees, and other
artifacts that are useful for verification. README pages use native HTML
`<details>` because GitHub does not render Material admonitions.

Edit the code and Markdown cells of notebooks. CI runs `nbconvert --execute` before the MkDocs
build. `mkdocs-jupyter` renders the saved outputs with `execute: false`. Keep the generated
outputs, execution counts and HTML under the control of these tools.

To embed HTML from one cell, put the following comment on a line of its own in the Markdown page.

`<!-- notebook-output: examples/02-batch-summary-filter-select.ipynb#batch-summary -->`

The build hook reads the notebook relative to the current language directory. It requires exactly
one cell with that `id` and saved `text/html` output. A copy of the DataFrame HTML in Markdown
would go stale when the notebook changes.

## Theme templates

Keep shared MkDocs templates in `docs/overrides/`. In `mkdocs.yml`, `theme.custom_dir` loads the
templates and `exclude_docs` keeps their source files out of the published site.

## New pages

Add paired pages under `docs/zh/` and `docs/en/`, update the `mkdocs.yml` navigation and
test the executable examples in the same change.

Updates to existing pages must also align capabilities, limits, API fields, defaults, units and
example parameters. Bilingual checks compare link targets, generated API scope, tables and example
calculations. Review translated prose separately.

## Preview and validate

Use the repository root and install the documentation group. `make docs-serve` loads
`mkdocs.dev.yml` on `127.0.0.1:8000` and watches `src/molop/` and the writer matrix inputs.
Restart the preview after editing `scripts/mkdocs_hooks.py` to reload the Python hooks.

```bash
uv sync --frozen --group docs
make docs-serve
```

If notebook code changed or saved HTML is missing, run the notebooks first. This CI command
replaces saved outputs in place and may create example files. Review the changes before committing.

```bash
uv run --frozen --group docs jupyter nbconvert --to notebook --execute --inplace \
  --ExecutePreprocessor.timeout=120 --ExecutePreprocessor.kernel_name=python3 \
  docs/zh/examples/*.ipynb docs/en/examples/*.ipynb
```

Run `make check-docs` for Markdown lint, strict site build, example tests, bilingual checks and
format coverage. CI executes the notebooks separately before this step.

```bash
make check-docs
```
