---
template: docs-version.html
---

# Documentation and MolOP versions

Use the version selector to match this site to your MolOP installation. The version details on
this page show the source version, Git ref and commit. Development builds also show the stable
release for comparison. Include these details when reporting an API mismatch.

## Documentation states

| State | Meaning |
| --- | --- |
| Development documentation | A build of `main` or a local development checkout. It may describe APIs newer than the installed PyPI package. |
| Release documentation | A numbered snapshot of a release tag. This includes prerelease snapshots. |

The deployment workflow publishes `main` with the alias `dev` and each accepted release tag
under `/<version>/`. The site root opens `latest`. A new stable release can advance this alias.
Prereleases and tags older than the published stable version keep their own snapshots.
When `latest` changes, the workflow also rebuilds `main` and `dev` so their version details
show the new stable release.

For a manual backfill, set `source_ref` to the tag in the documentation workflow's
`workflow_dispatch`. Leave `update_latest` false for historical snapshots.
`scripts/resolve_docs_version.py` checks the requested tag against the published alias
before promotion.

Local builds infer the channel from Git unless deployment metadata overrides it.
A clean checkout exactly at the latest reachable stable tag is labeled as release
documentation. Other local checkouts default to development documentation.

## Check an installed version

```bash
python -c "import molop; print(molop.__version__)"
```

Compare the output with the source version on this page.

- For a PyPI installation, select the snapshot for the installed release.
- To try a development API, install the commit shown on its documentation page.

```bash
uv add "molop @ git+https://github.com/gentle1999/MolOP.git@COMMIT"
```

Replace `COMMIT` with the commit from the version details. Pin a release version or full commit for production and reproducible research.

## Plugin compatibility

Third-party reader/writer plugins should declare the tested MolOP version range in `pyproject.toml`. If a plugin depends on a new interface described only by development documentation, pin the mainline commit while developing. Before publishing the plugin, wait for that interface to enter a MolOP release and update the dependency lower bound.

See [Format development and plugin registration](../extensions/plugins.md) for the registration contract.
