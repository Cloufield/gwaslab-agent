#!/usr/bin/env python3
"""Example: draw BEDPE contacts with ``gl.plot_arc`` (run simulate_bedpe.py first)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "src"))

import gwaslab as gl

region = "10:127000000-128000000"

# Uniform arcs, at most 100 contacts
gl.plot_arc("test_sim.bedpe.gz", region=region, max_arcs=100, out="example_arc_region.png")

# Arcs coloured by the score column, with a colour bar; style keys of the "arcs" section
gl.plot_arc("test_sim.bedpe.gz", region=region, max_arcs=100, score_col="score",
            style_overrides={"arcs.cmap": "plasma", "arcs.alpha": 0.6, "figure.width": "double"},
            out="example_arc_score.png")

print("All examples completed!")
