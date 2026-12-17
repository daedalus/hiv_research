"""Headless matplotlib setup shared by the tracks."""


def pyplot():
    """Return pyplot configured with the Agg backend (safe without a display)."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt
