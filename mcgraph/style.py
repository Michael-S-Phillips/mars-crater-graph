"""Figure colors, shared by every figure script ("rust and teal").

In figures about age, OLDER and YOUNGER keep that meaning. In figures with no ages (model
fits, data sources) the same colors are ordinary series colors. The four series colors stay
distinct under simulated protanopia and deuteranopia (Machado et al., 2009). THIRD is light
on white, so label those lines directly or give them their own marker.
"""
OLDER, YOUNGER, THIRD, FOURTH = "#b5432a", "#007fa0", "#d9962b", "#5a3d99"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"

RAMP = ["#e0aa5e", "#c5622f", "#913318", "#521a12"]  # ordered classes, light to dark
DEPTH_COLORS = RAMP                                  # chain depth 0, 1, 2, 3+
DEG_COLORS = {4: RAMP[0], 3: RAMP[1], 2: RAMP[2], 1: RAMP[3]}  # rim class; darker = more degraded
OVERLAP_EDGE = YOUNGER                               # rim-overlap arrows, against the rust rings
PERIOD_COLORS = {"N": OLDER, "H": THIRD, "A": YOUNGER}


def sequential():
    """Continuous colormap, light to dark, through the RAMP colors."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("rust", ["#f8ead0"] + RAMP)


def diverging():
    """Continuous colormap: younger (teal), neutral, older (rust)."""
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("teal_rust", ["#00445a", YOUNGER, "#f2f1ee", OLDER, "#661000"])
