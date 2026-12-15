# Release a version

GWASLab v5 has no stable release: each release is the current state of `main`. A release
is a version number, an update-log section and the files on PyPI. CI builds the files; the
maintainer uploads them by hand with a PyPI API token.

## 1. Set the version

The version has one source, `version` in `pyproject.toml`. GWASLab reads it from the
installed package metadata (or from `pyproject.toml` in a checkout without an install), so
after changing it, reinstall and regenerate the files that record it:

```bash
python -m pip install -e .
gwaslab-agent dev manifest
gwaslab-agent dev skill-ref
gwaslab-agent dev docs
gwaslab-agent dev check
```

A version number can be uploaded to PyPI only once, even if the files are deleted later.

## 2. Write the update log

Add a section `# vX.Y.Z YYYYMMDD` at the top of `docs/UpdateLogs.md`. List what a user
notices, and every change to a calculated result, with how to get the previous behavior
when there is one.

## 3. Commit, tag and build

Push the commit to `main` and wait until the Tests workflow passes. Then push the tag:

```bash
git tag vX.Y.Z
git push origin vX.Y.Z
```

The tag starts the Release build workflow (`.github/workflows/release.yml`). It builds
wheels for CPython 3.12–3.14 on Linux (x86_64, aarch64) and macOS (arm64, x86_64) and the
sdist, imports the compiled extensions in each wheel it can run, checks that the tag
matches `pyproject.toml` and that no UCSC chain file is included, and collects everything
in an artifact named `dist`. It uploads nothing to PyPI. To build without a tag, run the
workflow by hand from the Actions tab.

## 4. Download the files

```bash
gh run list --workflow release.yml --limit 3
gh run download <run-id> --name dist --dir dist-X.Y.Z
ls dist-X.Y.Z
```

## 5. Upload with a token

Create an API token on PyPI scoped to the `gwaslab-agent` project (Account settings → API
tokens) and keep it in your password manager or `~/.pypirc`, never in the repository.
Then upload:

```bash
python -m pip install -U twine
python -m twine check --strict dist-X.Y.Z/*
python -m twine upload dist-X.Y.Z/*
```

`twine upload` asks for the token (user name `__token__`) unless `~/.pypirc` or the
`TWINE_PASSWORD` environment variable provides it. To rehearse first, upload to TestPyPI
with `--repository testpypi` and a TestPyPI token.

## 6. Check the published release

```bash
python -m venv /tmp/gl-check && . /tmp/gl-check/bin/activate
pip install gwaslab-agent==X.Y.Z
gwaslab-agent version
```
