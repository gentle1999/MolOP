# Registry

Public parsing and conversion calls use `molop.io.codec_registry.default_registry`.
To inspect only the built-in formats, create a separate registry with automatic loading disabled.
The [conversion matrix](../../reference/conversion_matrix.md) uses the same setup.

```python
from molop.io.codec_registry import Registry
from molop.io.codecs.catalog import load_builtin_codecs

registry = Registry(autoload_defaults=False)
load_builtin_codecs(registry)
modes = registry.get_writer_requirements("xyz", domain="frame")
print([mode.name for mode in modes])
```

??? example "Result"

    ```text
    ['geometry']
    ```

`get_writer_requirements` defaults to `domain="file"`. Set `domain="frame"` for a single frame.
The method returns the selected writer's declarations. To validate a particular input, use
[`check_export`](../contracts/model.md). Older plugins can return an empty tuple when they
provide no declaration. See [plugin registration](plugins.md#registration) for the two entry points.

## Registry methods

::: molop.io.codec_registry.Registry
