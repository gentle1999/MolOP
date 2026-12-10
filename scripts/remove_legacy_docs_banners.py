"""Remove the old site-wide version UI from archived mike pages before publishing."""

import re
import sys
from pathlib import Path


VERSION_CLASS = b'class="molop-docs-version"'
LEGACY_WIDGET = re.compile(
    rb'<aside class="md-banner">.*?</aside>|<details class="molop-docs-version">.*?</details>',
    re.DOTALL,
)


def remove_legacy_banners(site: Path) -> None:
    for path in site.rglob("*.html"):
        html = path.read_bytes()
        if VERSION_CLASS not in html:
            continue
        for match in LEGACY_WIDGET.finditer(html):
            widget = match.group()
            if VERSION_CLASS not in widget:
                continue
            html = html[: match.start()] + html[match.end() :]
            if path.parts[-2:] == ("versioning", "index.html"):
                # Both legacy templates put the revision between the channel label
                # and the version-guide link. Keep those exact values in the article.
                start = widget.index(b"<strong>")
                end = widget.index(b"<a ", start)
                after_title = html.index(b"</h1>") + len(b"</h1>")
                info = b'<p class="molop-snapshot-info">' + widget[start:end].strip() + b"</p>"
                html = html[:after_title] + info + html[after_title:]
            path.write_bytes(html)
            break
        else:
            raise ValueError(f"Unrecognized documentation version widget in {path}")


if __name__ == "__main__":
    remove_legacy_banners(Path(sys.argv[1]))
