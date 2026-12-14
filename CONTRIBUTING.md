# Contributing to GWASLab

Bug reports, questions and pull requests are welcome on
[GitHub issues](https://github.com/Cloufield/gwaslab-agent/issues).

## Report a bug

Include the GWASLab version (`gwaslab-agent version`), the command or Python code you ran,
the smallest input that shows the problem (a few rows are usually enough), the result you
expected and the result you got. Do not attach individual-level or access-controlled data.

## Change the code or documentation

1. Install a development checkout: `pip install -e ".[all,dev]"` from the repository root.
2. Follow the [maintenance handbook](docs/dev/maintain-gwaslab.md) for the change you are
   making, and [ARCHITECTURE.md](ARCHITECTURE.md) for where code belongs.
3. Run the checks for the areas you changed. Every change runs at least:

   ```bash
   ruff check src
   lint-imports
   gwaslab-agent dev structure --check
   gwaslab-agent dev check
   python -m pytest test -n 8 -m 'not slow and not network and not reference and not manual_io' -q
   ```

4. Changes to calculated results need independent evidence (a hand-worked case, another
   implementation or a pinned reference tool) and maintainer review; see
   "Verify a calculation" in the handbook.

By contributing you agree that your contribution is licensed under GPL-3.0-only, the
license of this repository.
