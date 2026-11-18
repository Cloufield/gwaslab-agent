"""L0 schema: the per-variant STATUS code.

v5 layout (ARCHITECTURE §3 ``schema/status``): ``FIELDS`` registry, ``is_`` / ``set`` / ``get`` /
``decode`` by field and value name, presets, ``from_legacy`` / ``to_legacy`` for v4 7-digit
codes and ``to_hm_code`` / ``from_hm_code`` for GWAS Catalog codes.

The v4 helpers (``vchange_status``, ``status_match``, ...) stay importable from here until
every writer is migrated (§8 step 18); they live in ``_v4``.
"""
from gwaslab.schema.status._v4 import (  # noqa: F401  v4 7-digit helpers, removed in phase 6
    INTEGER_DTYPES,
    STATUS_CATEGORIES,
    STATUS_CODE_LENGTH,
    _normalize_to_integer_series,
    copy_status,
    get_status_prefix,
    get_status_suffix,
    match_status,
    set_status_build,
    set_status_digit,
    status_match,
    vchange_status,
)
from gwaslab.schema.status.boundary import (  # noqa: F401
    MEMORY_FORM,
    SHADOW,
    build_value,
    ensure_status_int,
    frame_for_output,
    shadow_mismatch,
    shadow_set,
    shadow_status,
    start_shadow,
    status_columns,
    status_for_output,
    unchecked_status,
    view,
)
from gwaslab.schema.status.code import (  # noqa: F401
    decode_status,
    get_field,
    is_status,
    new_status,
    set_status,
)
from gwaslab.schema.status.doc import status_doc_blocks, sync_status_page  # noqa: F401
from gwaslab.schema.status.fields import FIELDS, PRESETS, RESETS, VERSION, Field  # noqa: F401
from gwaslab.schema.status.hm_code import (  # noqa: F401
    from_hm_code,
    to_hm_code,
    to_hm_coordinate_conversion,
)
from gwaslab.schema.status.legacy import LEGACY_MERGES, from_legacy, legacy_view, to_legacy  # noqa: F401

# short names for code that does ``from gwaslab.schema import status`` (§3 rules)
is_ = is_status
set = set_status  # noqa: A001  (module attribute, the builtin stays untouched elsewhere)
get = get_field
decode = decode_status
new = new_status
