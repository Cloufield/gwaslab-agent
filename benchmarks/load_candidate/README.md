# Polars load candidate (not active)

Patched `io/sumstats/load.py`, `schema/dtypes.py` and the `test/io` equality tests for a
polars text reader. It was 3.7–4.5× faster on plain TSV but failed the step-8 gate on peak
memory (2.5–3.0× the loaded frame, vs the 1.5× limit; pandas is 2.2–2.8×) and on output
identity (exact float parsing vs pandas' default parser; identical to pandas with
`float_precision="round_trip"`). See V5_PLAN step 8. Kept here pending a decision.
