"""Shared pytest setup for CodeEvo.

Forces matplotlib's non-interactive Agg backend BEFORE any model module is
imported, so the whole suite runs headless (no window, works in CI). Also
silences the harmless "Animation was deleted without rendering" warning that
matplotlib emits when an animation object from a sim module is garbage-collected
without a display.
"""
import os
import warnings

# Must happen before matplotlib is imported anywhere.
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg", force=True)

warnings.filterwarnings(
    "ignore",
    message="Animation was deleted without rendering anything.*",
    category=UserWarning,
)
