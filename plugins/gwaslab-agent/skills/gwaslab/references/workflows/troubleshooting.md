# Troubleshooting

Read when a command fails, or succeeds but the result looks wrong. Find the symptom,
confirm the cause with the check, then fix it. Several of these problems exit 0: the
only sign is in the log (stderr or `--log PATH`), so read it before reporting a result.

## Commands that fail

| Symptom | Likely cause | Check and fix |
|---|---|---|
| Exit 2, `unrecognized arguments: --...` | Guessed flag name | Run the command with `--help` or `gwaslab-agent describe <op>` and use the listed flag. |
| Exit 3, `invalid filter expression 'CHR==7': cannot compare string with numeric type` | CHR or POS is still text because basic check has not run | Run `qc check` first, then filter the checked GSF. |
| `PermissionError: .../config.json.lock` (5.0.0), or exit 4 `cannot write its reference registry` | The data directory (default `~/.gwaslab_agent/`) is not writable, as in many agent sandboxes | Set `GWASLAB_AGENT_DATA_DIR` to a writable folder in the project. Copy `config.json` into it to keep using files already downloaded. |
| Exit 4 naming an extra, tool or reference | Missing dependency | Install the named extra or tool, or register or download the reference; see [reference data](reference-data.md). |

## Results that look wrong

| Symptom | Likely cause | Check and fix |
|---|---|---|
| The JSON `warnings` list is empty but the data look odd | Data warnings are only in the log | Read the `#WARNING!` lines and the per-step counts in the log. |
| `check_ref` log: `Raw Matching rate` well below the usual ~99%, `#WARNING! Matching rate is low`, many `reverse_complement_flipped` or `not on given reference sequence` variants | The reference FASTA or VCF is for a different genome build than the sumstats | Run `ops.infer_build` and compare `num_hg19` with `num_hg38`. Use a reference of the sumstats build, or lift over first. Example: BBJ chr7 on the hg19 FASTA matched 98.99%; the same data lifted to hg38 matched 49.81%. |
| `ops.infer_build` gives close or low counts for both builds | Too few HapMap3 variants, or wrong CHR/POS columns | Check the column mapping and run basic check; do not trust the inferred build until the evidence is clear. |
| Rows lost or alleles unaligned after liftover | Later steps still use references of the old build | Re-run reference checks with target-build references; see [build and alleles](build-and-alleles.md). |
| `check_af` reports large EAF differences, or many palindromic SNPs stay unresolved in `infer_strand` | The frequency reference represents another ancestry, or EA/NEA differ in meaning | Run `analysis.infer_ancestry` (it logs the closest superpopulation and population) and use a reference panel of that ancestry. Check the EA/EAF definitions in the [column definitions](../columns.md). |
| Regional-plot LD, clumping or LDSC results look implausible | LD panel ancestry does not match the study | Use an LD panel of the study's ancestry; see [LD](ld.md) and [LDSC](ldsc.md). |
| λGC from `ops.get_gc` well above 1 | Polygenic signal in a large study, or a scale problem in P, SE or N | High λGC alone is not an error (BBJ T2D gives 1.33). Use the LDSC intercept to separate inflation from polygenicity, and `qc.check_data_consistency` to compare P with BETA/SE. |

```bash
gwaslab-agent harmonize infer-build --in study.gsf --out inferred.gsf
gwaslab-agent harmonize infer-ancestry --in study.gsf
gwaslab-agent ops get-gc --in study.gsf
gwaslab-agent qc check-data-consistency --in study.gsf --out checked.gsf
```

If the cause is still unclear after these checks, report the command, the error or the
log lines, and what was ruled out, rather than retrying the same command.
