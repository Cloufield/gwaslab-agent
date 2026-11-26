# Reference data

Read when an operation may use local, registered, bundled, or downloaded reference
data.

## Resolve and check references

1. Identify what the operation expects. A FASTA, dbSNP lookup, allele-frequency VCF,
   LD panel, chain file and GTF serve different purposes. Check the installed op's
   path or registry-name parameters with `gwaslab-agent describe <group>.<op>`.
2. Prefer a matching supplied or installed file. For a registry name, use
   `reference.get_path` and read the JSON `value`. A false value means the file
   is unavailable. Pass the resolved path to a path parameter. For parameters
   documented as taking a registry name, pass the name itself.
3. Verify build, chromosome naming and coverage against the input. Check ancestry
   for LD or frequency panels, the frequency field and its allele where applicable,
   and any index required by the selected reader. Inspect provenance or a VCF header
   for the assembly. A usable-looking filename or successful CLI dry run gives
   insufficient evidence about assembly or population.

```bash
gwaslab-agent list refs
gwaslab-agent reference get-path --name ucsc_genome_hg19
gwaslab-agent describe reference.add_local_data
gwaslab-agent describe reference.download_ref
```

## Use a writable data directory

Reference files go to the data directory (`~/.gwaslab_agent/` by default) and are
recorded in the registry `config.json`; creating or updating the registry also creates
`config.json.lock` beside it. When home is read-only, or the user asks for a separate
data location, set both variables to a writable absolute path before starting Python or
the CLI, in every shell or job that runs GWASLab.

```bash
export GWASLAB_AGENT_DATA_DIR=/abs/writable/gwaslab_agent_data
export GWASLAB_AGENT_CONFIG="$GWASLAB_AGENT_DATA_DIR/config.json"
gwaslab-agent config get-default-directory
```

## Check network use before running

`gwaslab-agent describe <op>` lists `network` in `requires` when the op always uses the
internet and `network:optional` when only some options or uncached files do; a
pipeline's requirements are listed per step in the [built-in pipelines](../pipelines.md).
Inspect both explicit downloads and data resolved by the operation. For example,
liftover can fetch a chain when no matching local chain is available, and a regional
gene track can fetch an annotation when a local GTF is unavailable. Inspect each
resolved pipeline step as well. Prefer an explicitly supplied compatible local file,
or disable an optional track if it is outside the requested output.

If a large download is required and the user has not authorized it, present the
reference name, build, population if relevant and size when known. Download the
specific reference after approval and verify the path before running the analysis.
Report which references were used, including a mismatch or a skipped optional track.
