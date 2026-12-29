"""Generate exact forward kinematics for the deterministic six-link batches."""

import sys

# Coefficients of cos and sin of the half angle, with denominator 25.
ANGLES = ((25, 0), (24, 7), (24, -7), (20, 15), (20, -15),
          (15, 20), (15, -20), (7, 24), (7, -24), (0, 25))
# Rotation axis (quaternion coordinate) and pure half-translation, local frame.
LINKS = ((3, (0, 0, 0, 1)), (2, (0, 2, 0, 0)), (2, (0, 2, 0, 0)),
         (1, (0, 1, 0, 0)), (2, (0, 0, 1, 0)), (1, (0, 1, 0, 0)))


def product(a, b):
    w, x, y, z = a
    r, i, j, k = b
    return (w*r - x*i - y*j - z*k, w*i + x*r + y*k - z*j,
            w*j + y*r + z*i - x*k, w*k + z*r + x*j - y*i)


def forward(index):
    """Append each rotation and then its local translation, retaining scale."""
    digits = f"{(271828 + 104729 * index) % 1000000:06d}"
    real = (1, 0, 0, 0)
    dual = (0, 0, 0, 0)
    for digit, (axis, offset) in zip(digits, LINKS):
        c, s = ANGLES[int(digit)]
        joint = [c, 0, 0, 0]
        joint[axis] = s
        real = product(real, joint)
        rotated = product(dual, joint)
        shifted = product(real, offset)
        dual = tuple(a + b for a, b in zip(rotated, shifted))
    if sum(a*a for a in real) != 25**12 or sum(a*b for a, b in zip(real, dual)) != 0:
        raise ValueError("invalid output motor")
    return real + dual


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("4096", "16384", "65536"):
        print("usage: kernel.py 4096|16384|65536", file=sys.stderr)
        return 2
    result = bytearray()
    for index in range(int(sys.argv[1])):
        for component in forward(index):
            result.extend(component.to_bytes(4, "little", signed=True))
    sys.stdout.buffer.write(result)
    return 0


if __name__ == "__main__":
    sys.exit(main())
