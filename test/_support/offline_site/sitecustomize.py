"""Install the offline guard in Python subprocesses of tests (see test/_support/offline.py).

This directory is put on PYTHONPATH only while a test without the ``network`` mark runs.
"""

import os

if os.environ.get("GWASLAB_TEST_OFFLINE_LOG"):
    import importlib.util

    _path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "offline.py")
    _spec = importlib.util.spec_from_file_location("_gwaslab_test_offline", _path)
    _module = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_module)
    _module.install()
