"""L0 schema: the per-variant STATUS code.

v5 layout (ARCHITECTURE §3 ``schema/status``): ``FIELDS`` registry, ``is_`` / ``set`` / ``get`` /
``decode`` by field and value name, presets, ``from_legacy`` / ``to_legacy`` for v4 7-digit
codes and ``to_hm_code`` / ``from_hm_code`` for GWAS Catalog codes.

Ops write fields with ``write_status``; ``STATUS`` in memory holds v5 codes.
"""
from gwaslab_agent.schema.status.boundary import (  # noqa: F401
    build_summary,
    build_value,
    ensure_status_int,
    frame_for_output,
    status_columns,
    status_for_output,
    unchecked_status,
    write_status,
)
from gwaslab_agent.schema.status.code import (  # noqa: F401
    decode_status,
    get_field,
    is_status,
    new_status,
    set_status,
)
from gwaslab_agent.schema.status.doc import status_doc_blocks, sync_status_page  # noqa: F401
from gwaslab_agent.schema.status.fields import FIELDS, PRESETS, RESETS, VERSION, Field  # noqa: F401
from gwaslab_agent.schema.status.hm_code import (  # noqa: F401
    from_hm_code,
    to_hm_code,
    to_hm_coordinate_conversion,
)
from gwaslab_agent.schema.status.legacy import LEGACY_MERGES, from_legacy, legacy_view, to_legacy  # noqa: F401

# short names for code that does ``from gwaslab_agent.schema import status`` (§3 rules)
is_ = is_status
set = set_status  # noqa: A001  (module attribute, the builtin stays untouched elsewhere)
get = get_field
decode = decode_status
new = new_status
