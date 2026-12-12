"""Exact inputs shared by the two independently evaluated cycle calculations."""

from itertools import product


def map_points():
    """Yield tau, theta, compressor and turbine efficiency in units of 1/64."""
    # Start with two exact irreversible crossovers and their neighbours.
    for centre, a in ((144, 60), (136, 51)):
        for x in range(centre - 1, centre + 2):
            yield x, 256, a, 48
    # At theta = 4 and eta_t = 1/2, A = a/32. Exercise both sides of A = 1.
    for a in (31, 32, 37):
        yield 72, 256, a, 32

    for y, (a, b) in product((144, 196, 256, 288, 324, 352, 400, 512),
                             ((64, 64), (56, 60), (48, 48), (56, 56),
                              (54, 58), (64, 52), (52, 64))):
        for x in range(65, 513):
            yield x, y, a, b

    # Two of the sixteen box corners already occur in the last ideal sweep.
    for x, y, a, b in product((65, 512), (65, 512), (1, 64), (1, 64)):
        if (y, a, b) != (512, 64, 64):
            yield x, y, a, b

    # Three adjacent compressor ratios straddling each of 39 work ceilings.
    for y, a in product((192, 288, 448), range(43, 56)):
        centre = a * 57 * y // 4096
        for x in range(centre - 1, centre + 2):
            yield x, y, a, 57


# tau, theta, eta_c, eta_t, regenerator effectiveness
CYCLES = {
    "ideal recovery": ("3/2", "4", "1", "1", "1"),
    "ideal crossover": ("2", "4", "1", "1", "3/4"),
    "ideal peak": ("5/2", "25/4", "1", "1", "1/2"),
    "ideal collapse": ("4", "4", "1", "1", "1"),
    "real peak": ("2", "25/4", "4/5", "4/5", "3/4"),
    "real crossover": ("2", "15/4", "4/5", "4/5", "1"),
    "real collapse": ("4", "25/4", "4/5", "4/5", "1/2"),
    "above real ceiling": ("9/2", "25/4", "4/5", "4/5", "1/2"),
    "marginal product": ("9/8", "25/16", "4/5", "4/5", "1"),
    "insufficient product": ("9/8", "3/2", "4/5", "4/5", "1"),
}

# The first two refute unconditional savings. The third tests whether the
# ideal crossover can be carried over to irreversible machines unchanged.
COUNTEREXAMPLES = {
    "ideal reverse heat flow": ("3", "4", "1", "1", "3/4"),
    "real reverse heat flow": ("3", "25/4", "4/5", "4/5", "1/2"),
    "real recovery above ideal crossover": ("13/5", "25/4", "4/5", "4/5", "1/2"),
}

# tau, theta, eta_c, eta_t, liquid volume (m^3/kg), pressure rise (kPa),
# pump efficiency and delivered steam turbine work (kJ/kg)
BACK_WORK = (
    ("7/5", "4", "1", "1", "1/1000", "14000", "4/5", "1000"),
    ("81/50", "5", "4/5", "81/100", "1/1000", "12000", "4/5", "1000"),
    ("13/5", "4", "1", "1", "1/1000", "10400", "4/5", "1000"),
)
