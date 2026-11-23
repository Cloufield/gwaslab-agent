# Sumstats objects

A `Sumstats` object holds one GWAS study. Use `gl.load()` to read a file and
`gl.load_multi()` to work with several studies.

```python
import gwaslab as gl

s = gl.load("sumstats.tsv.gz", fmt="auto", build="19")
print(s.data.head())
print(s.meta["gwaslab"])
```

- `s.data` is a pandas DataFrame with one row per variant and
  [reserved column names](reserved_header.md) such as `CHR`, `POS`, `EA` and `P`.
- `s.meta` holds study metadata and provenance. Use `s.history()` to inspect
  the recorded operations.
- `s.log` holds progress messages, warnings and errors for the session.

## Work on a study

Operations such as `basic_check()` update the object. Use `copy()` to keep the
original. Operations that produce a table or plot return that result.

```python
checked = s.copy()
checked.basic_check(remove=True)
leads = checked.get_lead()
checked.save(fmt="gsf", out="checked.gsf")
```

Use GSF to reopen the data, metadata and history in a later session. The same
`save()` method writes formats such as LDSC or GWAS-SSF.

## Read and save logs

```python
checked.log.show()
checked.log.save("checked.log")
```

Use `verbose=False` on an operation to suppress progress messages while keeping
them in the log. On the command line, use `--quiet` to suppress progress and
`--log PATH` to write a copy of the log.

## See also

- [Load sumstats](guides/load-save/load.md) shows how to map columns and read split files.
- [Save and export](guides/load-save/save.md) covers formats and export options.
- [Work with multiple studies](guides/load-save/multiple-studies.md) covers `SumstatsMulti`.
- [Python object reference](reference/objects.md#sumstats) describes the object API.
- [GSF format](GSF_Format.md) covers checkpoints and pickle migration.
