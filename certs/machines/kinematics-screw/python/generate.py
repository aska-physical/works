"""Emit the canonical corpus on stdout. Generation is separate from acceptance."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact import Q
import linkages
import motors
import singular


def main():
    for module in (motors, linkages, singular):
        for tag, values in module.records():
            row = " ".join([tag, *(str(Q(x)) for x in values)])
            sys.stdout.buffer.write((row + "\n").encode("ascii"))


if __name__ == "__main__":
    main()
