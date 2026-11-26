"""L2 harmonize: match sumstats against a lookup table (allele-aware, multiallelic expansion) and assign its fields."""

import os
from time import perf_counter

import pandas as pd
import numpy as np
from gwaslab_agent.common.formatting import format_duration
from gwaslab_agent.common.log import Log
from gwaslab_agent.io.formats.chromosome_mapper import ChromosomeMapper
from gwaslab_agent.schema.dtypes import categorical_safe_str
from gwaslab_agent.harmonize.lookup_table import _iter_lookup_table_chunks, _lookup_table_columns, _lookup_table_has_rows


def _lookup_chromosome_series_to_middle(
    series: pd.Series,
    mapper: ChromosomeMapper,
    reference_file: str | None = None,
) -> pd.Series:
    """Map lookup-table CHR values (e.g. chrX, NC_*) to middle-layer ints to match sumstats.
"""

    def _one(v):
        if v is None:
            return pd.NA
        if isinstance(v, (int, np.integer)):
            return int(v)
        if isinstance(v, float):
            if np.isnan(v):
                return pd.NA
            return int(v)
        s = str(v).strip()
        if not s or s.lower() == "nan":
            return pd.NA
        if s.isdigit():
            return int(s)
        n = mapper.reference_to_number(s, reference_file=reference_file)
        if pd.notna(n):
            try:
                return int(n)
            except (TypeError, ValueError):
                pass
        n2 = mapper.sumstats_to_number(s)
        if pd.notna(n2):
            try:
                return int(n2)
            except (TypeError, ValueError):
                pass
        low = s.lower()
        if low.startswith("chr") and len(s) > 3:
            n3 = mapper.sumstats_to_number(s[3:])
            if pd.notna(n3):
                try:
                    return int(n3)
                except (TypeError, ValueError):
                    pass
        return pd.NA

    return series.map(_one).astype("Int64")


def _lookup_table_exists(lookup_table, log):
    from gwaslab_agent.harmonize.lookup_cache import is_lookup_bundle

    if not isinstance(lookup_table, str):
        return True
    if is_lookup_bundle(lookup_table):
        if os.path.isdir(lookup_table):
            return True
        log.warning(f"Lookup bundle not found: {lookup_table}, skipping assignment...")
        return False
    if not os.path.exists(lookup_table):
        log.warning(f"Lookup table not found: {lookup_table}, skipping assignment...")
        return False
    return True


def _log_lookup_summary(log, started, batch, filled, flipped):
    log.write(
        f" -[Match and fill] Finished (batches: {batch:,}, unique variants filled: {filled:,}, "
        f"with swapped alleles: {flipped:,}, {format_duration(perf_counter() - started)} elapsed)"
    )
    if not filled:
        log.write(" -[Match and fill] No matching variants with annotations to fill")


def _assign_from_lookup(
    sumstats: pd.DataFrame,
    lookup_table,
    *,
    assign_cols=("rsID",),
    log: Log,
    rm_tmp_lookup=False,
    mapper: ChromosomeMapper | None = None,
    reference_file: str | None = None,
    log_run_plan: bool = False,
    swapped_af_col: str | None = None,
):
    """Assign annotation values from a lookup table to sumstats by matching CHR:POS:EA:NEA.

    This function performs allele-aware matching, handling both forward (EA:NEA) and
    reverse (NEA:EA) allele orders. It processes the lookup table in chunks for memory
    efficiency and tracks which variants were updated and which had allele flips.
"""
    chrom, pos, ea, nea = "CHR", "POS", "EA", "NEA"
    import pandas as pd
    import numpy as np
    chunksize = 5_000_000  # Process lookup table in chunks of 5M rows to manage memory
    started = perf_counter()
    source = "in-memory lookup table" if isinstance(lookup_table, pd.DataFrame) else lookup_table
    log.write(f" -[Match and fill] Starting with {source}")

    if not _lookup_table_exists(lookup_table, log):
        return sumstats

    # ============================================================================
    # Step 2: Read lookup table header to understand structure
    # ============================================================================
    lookup_header = _lookup_table_columns(lookup_table)

    # ============================================================================
    # Step 3: Initialize ALLELE_FLIPPED column if not present
    # ============================================================================
    # ALLELE_FLIPPED is used to track which variants had swapped alleles during matching
    # It should be initialized before we start processing
    sumstats = sumstats.copy(deep=False)  # annotation columns are written below
    if "ALLELE_FLIPPED" not in sumstats.columns:
        sumstats["ALLELE_FLIPPED"] = False
        log.write(" -Initialized ALLELE_FLIPPED column")
    if swapped_af_col is not None and swapped_af_col not in sumstats.columns:
        sumstats[swapped_af_col] = pd.NA

    # ============================================================================
    # Step 4: Check if lookup table has any data
    # ============================================================================
    if not _lookup_table_has_rows(lookup_table):
        log.write(" -[Match and fill] No matching variants. The lookup table is empty")
        return sumstats

    # ============================================================================
    # Step 4: Detect allele column naming convention in lookup table
    # ============================================================================
    # Lookup tables can use either REF/ALT (VCF convention) or EA/NEA (sumstats convention)
    # We need to identify which columns represent effect/non-effect alleles
    if ("REF" in lookup_header) and ("ALT" in lookup_header):
        # VCF convention: REF = non-effect allele, ALT = effect allele
        lookup_nea_col = "REF"
        lookup_ea_col  = "ALT"
        mode = "REF_ALT"
    elif ("NEA" in lookup_header) and ("EA" in lookup_header):
        # Sumstats convention: NEA = non-effect allele, EA = effect allele
        lookup_nea_col = "NEA"
        lookup_ea_col  = "EA"
        mode = "EA_NEA"
    else:
        raise ValueError(f"Lookup must contain REF/ALT or NEA/EA. Found: {lookup_header}")

    log.write(f" -Detected allele mode: {mode} using {lookup_ea_col}(EA/ALT) / {lookup_nea_col}(NEA/REF)...")

    # ============================================================================
    # Step 5: Normalize ID column names (rsID vs ID)
    # ============================================================================
    # Save original requested columns for reporting dropped fields
    original_assign_cols = assign_cols

    # Determine which ID column exists in lookup (rsID preferred over ID)
    # Case 1: lookup has both → prefer rsID
    if "rsID" in lookup_header and "ID" in lookup_header:
        id_col = "rsID"
    # Case 2: lookup has only one
    elif "rsID" in lookup_header:
        id_col = "rsID"
    elif "ID" in lookup_header:
        id_col = "ID"
    else:
        id_col = None  # no rsID or ID in lookup

    # ============================================================================
    # Step 6: Map requested columns to available columns in lookup
    # ============================================================================
    # Convert requested assign_cols to columns that actually exist in lookup
    # - If user requests "rsID" or "ID", use whichever exists (id_col)
    # - For other columns, only include if they exist in lookup
    lookup_header_set = set(lookup_header)  # Use set for O(1) lookup performance
    normalized_assign_cols = []
    for col in assign_cols:
        if col in ("rsID", "ID"):
            # User requested ID/rsID - use whichever column exists in lookup
            if id_col is not None:
                normalized_assign_cols.append(id_col)
        elif col in lookup_header_set:
            # Column exists in lookup, include it
            normalized_assign_cols.append(col)

    # Remove duplicates but preserve order (dict.fromkeys maintains insertion order)
    assign_cols = tuple(dict.fromkeys(normalized_assign_cols))

    # ============================================================================
    # Step 7: Report any requested columns that are not available
    # ============================================================================
    dropped = set(original_assign_cols) - set(assign_cols)
    if dropped:
        log.warning("Annotation columns not available in lookup, skipped: {}...".format(dropped))

    # ============================================================================
    # Step 8: Early exit if no columns to assign
    # ============================================================================
    if not assign_cols:
        log.write(" -[Match and fill] Skipped because the lookup table has no requested annotation columns")
        return sumstats

    # ============================================================================
    # Step 9: Initialize missing annotation columns in sumstats
    # ============================================================================
    # Create columns in sumstats if they don't exist, fill with NA
    for col in assign_cols:
        if col not in sumstats.columns:
            sumstats[col] = pd.NA
    # ALLELE_FLIPPED column is already initialized earlier (before early exit check)

    # ============================================================================
    # Step 9b: Chromosome mapper for lookup CHR (chrX / NC_* vs numeric sumstats)
    # ============================================================================
    if mapper is None:
        with log.muted():
            mapper = ChromosomeMapper(log=log)
        if chrom in sumstats.columns and not sumstats.empty:
            try:
                mapper.detect_sumstats_format(sumstats[chrom])
            except Exception:  # noqa: BLE001 — best-effort notation detection; the default mapping is used on failure
                pass

    if reference_file is not None:
        try:
            mapper.detect_reference_format(reference_file)
        except Exception:  # noqa: BLE001 — best-effort notation detection; the default mapping is used on failure
            pass
    elif isinstance(lookup_table, str):
        try:
            mapper.detect_reference_format(lookup_table)
        except Exception:  # noqa: BLE001 — best-effort notation detection; the default mapping is used on failure
            pass

    # ============================================================================
    # Step 10: Prepare column selection and data types for chunked reading
    # ============================================================================
    # Define which columns to read from lookup table
    usecols = [chrom, pos, lookup_ea_col, lookup_nea_col] + list(assign_cols)
    # POS int64; CHR may be chrX/NC in streamed VCF-derived tables — infer CHR dtype
    dtype = {pos: "int64", lookup_ea_col: "category", lookup_nea_col: "category"}

    # ============================================================================
    # Step 11: Track initial state of missing annotations
    # ============================================================================
    # Record which rows have missing annotations BEFORE assignment
    # This allows us to track which rows were newly filled (not just overwritten)
    assign_cols_list = list(assign_cols)
    initial_missing = sumstats[assign_cols_list].isna()

    # ============================================================================
    # Step 12: Early exit if all annotations already filled
    # ============================================================================
    if not initial_missing.any().any():
        log.write(" -[Match and fill] Skipped because all annotation columns are already filled")
        return sumstats

    # ============================================================================
    # Step 13: Initialize tracking sets for statistics
    # ============================================================================
    # Track which rows were updated and which had allele flips for final reporting
    updated_rows = set()  # Set of row indices that were newly annotated
    flipped_rows = set()  # Set of row indices that had allele flips

    # ============================================================================
    # Step 14: Chunk-wise streaming processing
    # ============================================================================
    # Process lookup table in chunks to manage memory for large files
    # Pre-compute unique chromosomes in sumstats for faster filtering (ints; matches normalized lookup CHR)
    sumstats_chr_int = pd.to_numeric(sumstats[chrom], errors="coerce")
    sumstats_chrs = {int(x) for x in sumstats_chr_int.dropna().unique()}

    chr_row_index: dict[int, np.ndarray] = {}
    for c in sumstats_chrs:
        chr_row_index[c] = sumstats.index[sumstats_chr_int == c].to_numpy()

    need_mask = initial_missing.any(axis=1)
    pos_filter_by_chr: dict[int, set[int]] = {}
    if need_mask.any():
        sub_chr = pd.to_numeric(sumstats.loc[need_mask, chrom], errors="coerce")
        sub_pos = sumstats.loc[need_mask, pos]
        for c in sub_chr.dropna().unique():
            ci = int(c)
            pos_filter_by_chr[ci] = {
                int(x) for x in sub_pos.loc[sub_chr == c].dropna().unique()
            }

    def finish_batch(batch, filled=0):
        log.write(
            f" -[Match and fill] Batch {batch:,} finished (filled this batch: {filled:,}, "
            f"unique variants filled so far: {len(updated_rows):,}, "
            f"{format_duration(perf_counter() - started)} elapsed)"
        )

    chunks = _iter_lookup_table_chunks(
        lookup_table,
        usecols,
        dtype,
        chunksize,
        chrs=sumstats_chrs,
        pos_filter_by_chr=pos_filter_by_chr,
    )
    batch = 0
    for batch, chunk in enumerate(chunks, start=1):
        log.write(f" -[Match and fill] Matching batch {batch:,} ({len(chunk):,} lookup rows)")
        # ========================================================================
        # Step 14a: Skip empty chunks
        # ========================================================================
        if chunk.empty:
            finish_batch(batch)
            continue

        # ========================================================================
        # Step 14b: Expand multi-allelic variants
        # ========================================================================
        # Some variants have multiple alternate alleles (e.g., REF=A, ALT=T,G)
        # Expand these into separate rows for each ALT allele
        chunk = _expand_lookup_chunk(chunk, lookup_ea_col, lookup_nea_col, assign_cols, log)

        if chunk.empty:
            finish_batch(batch)
            continue

        chunk[chrom] = _lookup_chromosome_series_to_middle(
            chunk[chrom], mapper, reference_file=reference_file
        )
        chunk = chunk.loc[chunk[chrom].notna()].copy()
        if chunk.empty:
            finish_batch(batch)
            continue

        # ========================================================================
        # Step 14c: Filter by chromosome for efficiency
        # ========================================================================
        # Only process chromosomes that exist in both sumstats and this chunk
        # This avoids unnecessary processing of non-matching chromosomes
        chunk_chrs = {int(x) for x in chunk[chrom].unique()}
        matching_chrs = chunk_chrs & sumstats_chrs  # Set intersection
        if not matching_chrs:
            log.write(" -No matching CHR in this chunk, skipping...")
            finish_batch(batch)
            continue

        idx = np.concatenate([chr_row_index[c] for c in sorted(matching_chrs)])
        if len(idx) == 0:
            log.write(" -No matching CHR in this chunk, skipping...")
            finish_batch(batch)
            continue

        pos_idx = pd.Index(idx)  # chr_row_index holds index labels, not positions

        # ========================================================================
        # Step 14d: Create unified allele symbol space
        # ========================================================================
        allele_space = set()
        allele_space.update(sumstats.loc[pos_idx, ea].dropna().unique())
        allele_space.update(sumstats.loc[pos_idx, nea].dropna().unique())
        allele_space.update(chunk[lookup_ea_col].dropna().unique())
        allele_space.update(chunk[lookup_nea_col].dropna().unique())

        if not allele_space:
            log.write(" -No valid alleles in chunk, skipping...")
            finish_batch(batch)
            continue

        alleles = pd.CategoricalDtype(categories=list(allele_space), ordered=False)
        ea_sub = sumstats.loc[pos_idx, ea].astype(alleles)
        nea_sub = sumstats.loc[pos_idx, nea].astype(alleles)
        chunk[lookup_ea_col] = chunk[lookup_ea_col].astype(alleles)
        chunk[lookup_nea_col] = chunk[lookup_nea_col].astype(alleles)

        # ========================================================================
        # Step 14e: Create lookup index for fast matching
        # ========================================================================
        # Build a MultiIndex lookup table keyed by CHR:POS:NEA:EA
        # Remove duplicates first (keep first occurrence if same variant appears multiple times)
        # Note: The order of deduplication may differ from the old method (which uses
        # vcf_reader.fetch() and preserves VCF file order), potentially leading to minor
        # differences (0.12% in test cases) when multiple rsIDs exist at the same position.
        lookup = (
            chunk.drop_duplicates([chrom, pos, lookup_nea_col, lookup_ea_col])
                 .set_index([chrom, pos, lookup_nea_col, lookup_ea_col])[list(assign_cols)]
        )

        if lookup.empty:
            log.write(" -Lookup index is empty after deduplication, skipping...")
            finish_batch(batch)
            continue

        # ========================================================================
        # Step 14f: Create MultiIndex keys for sumstats variants
        # ========================================================================
        # Create two sets of keys to match against lookup:
        # - key_fwd: CHR:POS:NEA:EA (forward orientation, matches if alleles are in same order)
        # - key_rev: CHR:POS:EA:NEA (reverse orientation, matches if alleles are swapped)
        # This allows us to handle cases where sumstats and lookup have opposite allele orders
        key_fwd = pd.MultiIndex.from_arrays(
            [sumstats.loc[pos_idx, chrom], sumstats.loc[pos_idx, pos], nea_sub, ea_sub],
            names=[chrom, pos, nea, ea]
        )
        key_rev = pd.MultiIndex.from_arrays(
            [sumstats.loc[pos_idx, chrom], sumstats.loc[pos_idx, pos], ea_sub, nea_sub],
            names=[chrom, pos, ea, nea]
        )

        # ========================================================================
        # Step 14g: Lookup annotation values for both orientations
        # ========================================================================
        # Try to find matches in lookup table for both forward and reverse allele orders
        # vals_fwd: annotation values when alleles match in forward order
        # vals_rev: annotation values when alleles match in reverse order (flipped)
        vals_fwd = lookup.reindex(key_fwd).to_numpy()
        vals_rev = lookup.reindex(key_rev).to_numpy()
        if swapped_af_col is not None:
            rev_af = vals_rev[:, 0] if getattr(vals_rev, "ndim", 1) == 2 else vals_rev
            sumstats.loc[pos_idx, swapped_af_col] = rev_af

        # ========================================================================
        # Step 14h: Determine which variants had allele flips
        # ========================================================================
        # A variant is "flipped" if reverse match succeeded.
        # This matches the old method's logic which checks:
        #   1. if record.ref == NEA and EA in record.alts → return ALT_AF (forward)
        #   2. elif record.ref == EA and NEA in record.alts → return 1-ALT_AF (reverse/flipped)
        # The old method returns the FIRST match, so if reverse matches, it uses 1-ALT_AF.
        # To match this behavior, we mark as flipped if reverse match succeeded,
        # regardless of whether forward also succeeded (we'll prefer forward if both succeed,
        # but the ALLELE_FLIPPED flag indicates that reverse was a valid match).
        # However, to match the old method exactly, we should mark as flipped ONLY if
        # forward failed and reverse succeeded (old method's elif condition).
        # But actually, if both succeed, the old method would use forward (first condition),
        # so we should NOT mark as flipped. Only mark as flipped if forward failed.
        vals_fwd_na = pd.isna(vals_fwd)
        vals_rev_notna = pd.notna(vals_rev)
        # Mark as flipped if forward failed AND reverse succeeded
        # This matches the old method's elif condition (only checked if first condition failed)
        flipped = vals_fwd_na.all(axis=1) & vals_rev_notna.any(axis=1)

        # ========================================================================
        # Step 14i: Combine forward and reverse matches
        # ========================================================================
        # Use forward values where available (element-wise), otherwise use reverse values
        # This handles cases where some columns matched forward and others matched reverse
        assigned = np.where(pd.notna(vals_fwd), vals_fwd, vals_rev)

        # ========================================================================
        # Step 14j: Identify rows that need annotation updates
        # ========================================================================
        # Only update rows where annotations are currently missing
        # This prevents overwriting existing annotations
        missing_mask = sumstats.loc[pos_idx, assign_cols].isna().any(axis=1).to_numpy()
        rows_now = pos_idx[missing_mask]

        has_match = pd.notna(vals_fwd).any(axis=1) | pd.notna(vals_rev).any(axis=1)
        rows_with_match = pos_idx[has_match]

        # Debug: Count flipped variants in this chunk
        flipped_count = flipped.sum()
        if flipped_count > 0:
            log.write(f" -Found {flipped_count} flipped variants in this chunk")

        if len(rows_now) == 0:
            log.write(" -No missing annotations in this chunk, skipping annotation updates...")
            # Even if no annotations to update, we should still update ALLELE_FLIPPED
            # for rows that have matches in the lookup table
            if len(rows_with_match) > 0:
                sumstats.loc[rows_with_match, "ALLELE_FLIPPED"] |= flipped[has_match]
                log.write(f" -Updated ALLELE_FLIPPED for {len(rows_with_match)} variants (no missing annotations)")
            finish_batch(batch)
            continue

        # ========================================================================
        # Step 14k: Update sumstats with annotation values
        # ========================================================================
        # Assign annotation values to rows that were missing them
        sumstats.loc[rows_now, assign_cols] = assigned[missing_mask]
        # Update ALLELE_FLIPPED flag for variants that had swapped alleles
        # Update for all rows with matches, not just rows with missing annotations
        if len(rows_with_match) > 0:
            sumstats.loc[rows_with_match, "ALLELE_FLIPPED"] |= flipped[has_match]
            flipped_updated = flipped[has_match].sum()
            if flipped_updated > 0:
                log.write(f" -Updated ALLELE_FLIPPED=True for {flipped_updated} variants in this chunk")

        # ========================================================================
        # Step 14l: Track which rows were newly filled (not just overwritten)
        # ========================================================================
        # Determine which rows were updated for the FIRST time (were missing before)
        # This is different from rows_now because rows_now includes all missing rows,
        # but we only want to count rows that were actually filled (not NA after assignment)
        newly_filled = (
            initial_missing.loc[rows_now, :] &  # Was missing before
            sumstats.loc[rows_now, assign_cols].notna()  # Is filled now
        )
        new_rows = newly_filled.index[newly_filled.any(axis=1)]
        updated_rows.update(new_rows.tolist())

        # ========================================================================
        # Step 14m: Track which newly filled rows had allele flips
        # ========================================================================
        # Map flipped flags to the corresponding sumstats indices for this chunk
        # Only count flips for rows that were newly filled (not pre-existing annotations)
        flipped_now = pd.Series(flipped[missing_mask], index=rows_now)
        flipped_new = flipped_now.loc[new_rows]
        flipped_rows.update(flipped_new.index[flipped_new].tolist())

        # ========================================================================
        # Step 14n: Update baseline missing map for next iteration
        # ========================================================================
        # Update the initial_missing tracking to reflect current state
        # This ensures we don't double-count rows in subsequent chunks
        initial_missing.loc[rows_now, :] = sumstats.loc[rows_now, assign_cols].isna()

        # ========================================================================
        # Step 14o: Log progress for this chunk
        # ========================================================================
        finish_batch(batch, len(new_rows))

    _log_lookup_summary(log, started, batch, len(updated_rows), len(flipped_rows))

    # ============================================================================
    # Step 16: Cleanup temporary lookup file if requested
    # ============================================================================
    # If lookup table was a temporary file created during processing,
    # remove it to free up disk space
    if rm_tmp_lookup:
        if isinstance(lookup_table, str) and os.path.exists(lookup_table):
            try:
                os.remove(lookup_table)
                log.write(f" -Cleaning lookup: {lookup_table}...")
            except OSError:
                pass

    # ============================================================================
    # Step 17: Return updated sumstats
    # ============================================================================
    return sumstats





def _expand_lookup_chunk(chunk, ea_col, nea_col, assign_cols, log):
    """One row per ALT allele, with numeric INFO values (AF) split in step with the ALTs.

    INFO values have one value per ALT; the ID column belongs to the whole record.
    """
    per_alt_cols = [c for c in assign_cols if c not in ("ID", "rsID")]
    try:
        chunk = _expand_multiallelic_fast(chunk, ea_col, nea_col, value_cols=per_alt_cols)
    except Exception:  # noqa: BLE001 — fallback to the unexpanded rows is logged
        log.warning(" -Multiallelic expansion failed: using original rows...")
    return _numeric_info_values(chunk, per_alt_cols)


def _numeric_info_values(df, cols):
    """Numeric INFO columns as numbers, with bcftools' ``.`` as missing.

    A column is converted only when every value other than ``.`` parses as a number, so text
    INFO tags requested by ``fields`` stay text.
    """
    for col in cols:
        if col not in df.columns or pd.api.types.is_numeric_dtype(df[col]):
            continue
        text = categorical_safe_str(df[col])
        text = text.where(text != ".")
        numbers = pd.to_numeric(text, errors="coerce")
        if (numbers.notna() | text.isna()).all():
            df[col] = numbers
    return df


def _expand_multiallelic_fast(df, ea_col, nea_col, value_cols=()):
    """Expand multi-allelic lookup rows in a fast and memory-efficient way.
    A,T,G → 3 biallelic rows. Columns in ``value_cols`` (VCF ``Number=A`` INFO values such as
    AF) are split in step with the ALT alleles, so each row keeps the value of its own ALT.
"""

    ea_series = categorical_safe_str(df[ea_col])
    nea_series = categorical_safe_str(df[nea_col])

    # Detect if any multiallelic rows exist
    if not ea_series.str.contains(",").any():
        return df  # nothing to do

    # ------------------------------
    # Split EA (ALT) column
    # ------------------------------
    ea_split = ea_series.str.split(",", expand=True)

    # Pre-split NEA/REF only if necessary
    if nea_series.str.contains(",").any():
        nea_split = nea_series.str.split(",", expand=True)
    else:
        # Avoid unnecessary expansion → more memory efficient
        nea_split = None

    out_frames = []

    # ------------------------------
    # Expand each ALT allele column
    # ------------------------------
    for i in range(ea_split.shape[1]):
        ea_i = ea_split[i]

        if ea_i.isna().all():
            continue  # no more alternate alleles

        df_i = df.copy()

        # Assign EA/ALT
        df_i[ea_col] = ea_i

        # Assign NEA/REF
        if nea_split is None:
            # Avoid allocating new arrays: repeat scalar NEA values
            pass
        else:
            df_i[nea_col] = nea_split[i]

        # Per-ALT values: the i-th comma-separated value of each multi-allelic row
        multi = ea_series.str.contains(",", regex=False)
        for col in value_cols:
            if col in df.columns:
                parts = categorical_safe_str(df[col]).str.split(",", expand=True)
                part_i = parts[i] if i < parts.shape[1] else pd.Series(pd.NA, index=df.index)
                df_i[col] = df_i[col].astype(object).where(~multi, part_i)

        # Keep only rows where this allele exists
        df_i = df_i[ea_i.notna()]

        out_frames.append(df_i)

    # Concatenate efficiently
    return pd.concat(out_frames, ignore_index=True)
