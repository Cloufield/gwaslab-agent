# Tutorial plan

Replaces `docs/tutorial_v4.md` and `examples/1_main_tutorial/tutorial_*.ipynb`. Status: ✅ done · 🟡 in progress · ⬜ to do.

## Two pages for two readers

| Page | Content | Time | Data |
|---|---|---|---|
| `get-started/quickstart.md` | load → check → harmonize → leads → plot, CLI and Python side by side | 10 min | `test/ref` only, offline |
| `tutorial/` (one page per chapter) | One study from raw file to publication figure; at least one figure per chapter | 1–2 h | `test/ref`; chapter 9 downloads BBJ BMI and height (~480 MB) |

The tutorial teaches the order of work and how to read the results. It does not list
parameters (ARCHITECTURE: written pages cover concepts and tutorials only); each chapter
links to the guides for details.

## Running study: BBJ type 2 diabetes

`test/ref/bbj_t2d_hm3_chr7_variants.txt.gz`: HapMap3 variants genome-wide plus all chr7
variants, GRCh37. The FASTA (`chr7.fasta.gz`) and the 1000 Genomes EAS VCF
(chr7:126,253,550–128,253,550) cover chr7 only, so harmonization, LD and fine-mapping
run on chr7.

| | Chapter | Ops | Figures |
|---|---|---|---|
| ✅ | 0 Data | what ships, what downloads | — |
| ✅ | 1 Load and look | `gl.load`, `.data`, `.meta`, `summary` | — |
| ✅ | 2 QC | `basic_check`, `lookup_status`, `filter_value`, `get_gc`; messy-file box | stratified QQ |
| ✅ | 3 Harmonize | `infer_build`, `assign_rsid`, `harmonize` (chr7), `check_af` | DAF (compare_af moves to 9: it compares two studies) |
| ✅ | 4 Genome-wide view | | Manhattan + QQ (default and adjusted), SNP density (Brisbane) |
| ✅ | 5 Loci | `get_lead`, `get_novel` (known list of 2007–08 loci; GWAS Catalog too slow for T2D) | annotated Manhattan + highlight, phenogram (known/novel), Sankey (class → effect → MAF) |
| ✅ | 6 One locus | `get_ld_matrix_from_vcf` (returns r²) | regional plot with LD, LD block (LD links moved to 10: needs the panel system) |
| ✅ | 7 Fine-mapping | ABF; SuSiE L=1 (= ABF) and L=10 via plink2 ID-converted bfile + `calculate_ld_matrix` + `run_susie_rss`; the 127.23 Mb "second signal" turns out to be the lead's shadow (conditional z −4.9); lead drops out of CS1 at L=10 (reference-LD sensitivity); built-in SuSiE vs `backend="R"` (PIP Δ < 1e-9, same CS; skipped without susieR); SuSiE skipped without plink | PIP/CS, kriging diagnostic (python backend draws it), `plot_panels` regional+pip+genes |
| ✅ | 8 Heritability and power | LDSC h2 with explicit `eas_ldscores/@` (liability with samp/pop prevalence, observed); intercept 1.09, ratio 0.19 answers ch2 λGC; trumpet of the 75 leads (`t2d_loci.tsv`, hue CLASS); `get_power` for PAX4; `plot_power` by n_case | trumpet, power curves |
| ⬜ | 9 Several studies (download) | BMI vs height, `get_lead_multi`, rg | Miami, stacked, compare_effect, effect_multi / forest, rg |
| ⬜ | 10 Compose and save | panels, styles, `save` (SSF, GSF), `io history --as-pipeline` | publication figure + CLI pipeline |

About 20 figures; the other gallery variants stay in the gallery and the plot guides.

## How it is built

1. Code on the pages is code that ran: `examples/tutorial/chNN_*.py`, one script per
   chapter, included with `--8<-- "examples/tutorial/<file>.py:<name>"` markers. Each
   script starts from the GSF the previous chapter saved (`tutorial_out/`), so a chapter
   can be rerun alone.
2. Figures go to `docs/images/tutorial/`; `examples/tutorial/render_all.py` runs every
   chapter and shrinks images like `examples/7_visualization/render_all.py`.
3. `test/api/test_tutorial_v5.py` runs the scripts with figures in a temporary folder;
   chapters needing downloads are skipped when the data is missing.
4. Each chapter: what we do and why → code → output (log excerpt, table, figure) → how
   to read it → next / see also.
5. The notebook is generated from the scripts later (not hand-maintained).
6. Python on the pages; CLI only in the quickstart and chapter 10.

## Open

- Chapter 3 needs `bcftools` on `PATH` (VCF reading); the test adds the interpreter's `bin/` to `PATH`.
- The test FASTA carries 50-bp chr1–6 stubs; the tutorial writes a chr7-only copy so other chromosomes read `no_ref`, not `not_on_ref`.

- Delete `docs/tutorial_v4.md` and the old notebooks once chapters 0–10 are done (nav
  points to the new tutorial meanwhile, the v4 page stays reachable).
