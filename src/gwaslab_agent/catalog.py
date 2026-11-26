"""Discover GWASLab operations and built-in pipelines without running them.

The CLI and Python expose the same records. For example,
`search("lead variants", input="sumstats")` finds candidates and
`describe("ops.get_lead")` returns the complete interface for one.
"""

from _gwaslab_agent_catalog import (
    describe,
    list_ops,
    list_pipelines,
    list_topics,
    search,
)

__all__ = ["describe", "list_ops", "list_pipelines", "list_topics", "search"]
