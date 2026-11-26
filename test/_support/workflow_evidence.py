"""Project synthetic workflow outputs onto the public evidence fields."""

from gwaslab_agent.schema import status


def observe(frame, columns=(), fields=()):
    """Return rows keyed by their test condition, with nullable values as JSON null."""
    result = frame[list(columns)].astype(object)
    for field in fields:
        result[f"STATUS.{field}"] = status.get(frame["STATUS"], field).astype(object)
    return result.where(result.notna(), None).to_dict("index")
