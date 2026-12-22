# AutoParser

`AutoParser` is the main entry point for parsing chemical files. It expands paths and glob
patterns, probes extension candidates against file content, and returns a
`FileBatchModelDisk` containing successfully parsed files.

```python
from molop import AutoParser

batch = AutoParser("water_mp2.out", n_jobs=1)
print(len(batch), batch[0].detected_format_id)
```

??? example "Output"

    ```text
    1 orcaout
    ```

Use `parser_detection="orcaout"` when an extension such as `.out` is ambiguous. See
[Parse files](../../guides/parsing.md) for path normalization, frame selection, and failure handling.

Use `AutoParser("results/*.out", sidecars=True)` to find companion files for
each log. You can also pass `sidecars="job.fchk"` or `sidecars=["job.hess", "job.json"]`.
See the [selection rules by format](../../guides/parsing.md).

Set `return_report=True` for a batch and a per-path report. Expanded paths are deduplicated and sorted
by absolute path. The report indexes this sorted list. An unmatched glob contributes zero outcomes,
while a missing literal path contributes one `missing` outcome.

```python
from molop import AutoParser

report = AutoParser(
    ["water_mp2.out", "missing.out", "water_mp2.out"],
    only_last_frame=True,
    return_report=True,
)

for outcome in report.outcomes:
    print(outcome.file_path, outcome.status)
```

??? example "Output"

    ```text
    /absolute/path/missing.out missing
    /absolute/path/water_mp2.out ok
    ```

Outcomes use `ok`, `empty`, `missing`, `skipped`, `unsupported`, `mismatch`, or `error`. Reader
warnings and serializable failure details remain attached to each outcome; `report.batch` retains
the existing successful-file `FileBatchModelDisk`.

Use the top-level iterator when a successful-file batch should not be retained:

```python
from molop import iter_parse_outcomes

for outcome in iter_parse_outcomes(["water_mp2.out", "missing.out", "water_mp2.out"], n_jobs=2):
    print(outcome.input_index, outcome.file_path, outcome.status)
```

??? example "Output"

    ```text
    0 /absolute/path/water_mp2.out ok
    1 /absolute/path/missing.out missing
    2 /absolute/path/water_mp2.out ok
    ```

This is one possible output order. Results arrive in completion order. Here `input_index` indexes paths
expanded in caller order, including duplicates; repeated input paths produce
repeated outcomes. Closing the iterator early releases workers and the result stream. Set
`fail_fast=True` to raise `BatchParseError` at the first non-`ok` result and cancel remaining work.

::: molop.AutoParser
