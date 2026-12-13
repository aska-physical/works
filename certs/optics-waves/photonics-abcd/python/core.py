"""Small common interface for exact Python witnesses."""
from fractions import Fraction as Q


def check(condition, message):
    if not condition:
        raise ValueError(message)
