"""Run one op on a GSF in this fresh process and print time and peak RSS as JSON.

    python test/perf/_run_op.py <gsf> <method> '<json kwargs>'
"""

import json
import resource
import sys
import time


def _rss_mb() -> float:
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 2**20 if sys.platform == "darwin" else peak / 2**10  # bytes on macOS, KiB on Linux


def main() -> None:
    gsf, method, kwargs = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
    from gwaslab_agent.sumstats.sumstats import load_gsf

    s = load_gsf(gsf, verbose=False)
    loaded = _rss_mb()
    t = time.perf_counter()
    getattr(s, method)(verbose=False, **kwargs)
    seconds = time.perf_counter() - t
    print(json.dumps({"seconds": seconds, "loaded_mb": loaded, "peak_mb": _rss_mb()}))


if __name__ == "__main__":
    main()
