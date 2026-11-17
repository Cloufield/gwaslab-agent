"""Plot-ready data (ARCHITECTURE.md §3 L3 viz, rule 2): pandas/numpy only, no matplotlib.

Modules take DataFrames and return new values (they never modify their input) and are
tested on values:

- :mod:`.genome` — cumulative genome x, chromosome offsets, spans and tick centres.
- :mod:`.significance` — deterministic thinning of non-significant points (rule 9).

Planned (§8 step 8b.2): region.py (window, LD join, lead), qq.py, density.py, compare.py.
"""
