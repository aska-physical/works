"""Draw only rectangles that have a common stability verdict throughout."""

from fractions import Fraction as Q
from math import ceil, floor


def render(band):
    # 6,000 to 24,000 rpm. At b <= 1 mm, r < 5/4 and t <= 5/2,
    # so n+1/2 < tr rules out every n >= 3.
    z = Q(401, 80400)
    outer, inner = [], []

    def pixel(rpm):
        return (rpm-6000)/20

    def stripe(paths, y, start, end):
        x, stop = max(0, start), min(900, end)
        if x < stop:
            paths.append(f"M{x} {y}H{stop}v2H{x}Z")

    # A slab spans 1/200 mm. Cover possible crossings at its upper depth
    # in white and paint definite instability at its lower depth in orange.
    for i in range(1, 201):
        q = Q(i, 800)
        if q < 2*z*(1+z):
            continue
        y = 400-2*i
        for n in range(3):
            (a, b), (c, d) = band(z, q, n, 1000, 4)
            stripe(outer, y, ceil(pixel(a))-1, floor(pixel(d))+1)
            if i < 200:
                stripe(inner, y-2, floor(pixel(b))+1, ceil(pixel(c))-1)

    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1024" height="548" viewBox="0 0 1024 548">',
           '<title>Spindle speed and depth of cut for the four-flute example</title>',
           '<desc>The stable region includes 12,000 to 15,000 rpm at 0.8 mm. '
           'Thin white strips separate certified stable and unstable cells.</desc>',
           '<rect width="1024" height="548" fill="#fafbfc"/>',
           '<g font-family="sans-serif" font-size="16" fill="#162d42" transform="translate(88 70)">',
           '<text y="-28" font-size="19" font-weight="bold">Depth of cut (mm)</text>',
           '<rect width="900" height="400" fill="#76cfc2"/>',
           '<path fill="white" d="' + "".join(outer) + '"/>',
           '<path fill="#f5b37c" d="' + "".join(inner) + '"/>']
    for j, (key, colour) in enumerate((("Stable", "#76cfc2"), ("Unstable", "#f5b37c"),
                                       ("Unresolved", "white"))):
        x = 480+j*145
        svg += [f'<rect x="{x}" y="-43" width="20" height="16" fill="{colour}" stroke="#45596b"/>',
                f'<text x="{x+29}" y="-29">{key}</text>']
    for j in range(7):
        x = 150*j
        svg += [f'<path stroke="#233549" stroke-opacity="0.2" d="M{x} 0V400"/>',
                f'<text x="{x}" y="427" text-anchor="middle">{6000+3000*j:,}</text>']
    for j in range(6):
        y = 400-j*80
        svg += [f'<path stroke="#233549" stroke-opacity="0.2" d="M0 {y}H900"/>',
                f'<text x="-15" y="{y+6}" text-anchor="end">{j//5}.{2*(j%5)}</text>']
    svg += ['<text x="450" y="462" text-anchor="middle">Spindle speed (rpm)</text>',
            '<path stroke="#162d42" stroke-width="6" d="M300 80H450"/>',
            '<path stroke="#162d42" stroke-width="3" d="M300 71V89M450 71V89"/>',
            '<text x="375" y="63" font-size="16" text-anchor="middle" font-weight="bold">0.8 mm</text>',
            '</g></svg>']
    return ("\n".join(svg) + "\n").encode("ascii")
