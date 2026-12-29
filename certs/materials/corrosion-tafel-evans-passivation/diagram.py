"""Draw the Evans diagram from exact decade positions in the certificate."""

from fractions import Fraction as Q


def _x(amps):
    microamps = Q(amps) * 10**6
    for exponent in range(-1, 4):
        if microamps == Q(10)**exponent:
            return 116 + 156 * (exponent + 1)
    raise ValueError("current is outside the decade grid")


def _y(millivolts):
    return 338 - (millivolts + 480)


def draw(evans):
    rows = evans["samples"]
    mixed = evans["mixed"]
    x, y = _x(mixed["I_corr_A"]), _y(mixed["E_corr_mV"])
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 416" role="img" aria-labelledby="title desc">',
        '<title id="title">Evans diagram for two unequal electrodes</title>',
        '<desc id="desc">The anodic and cathodic branches meet at minus 360 millivolts '
        'and 10 microamperes on a logarithmic current axis.</desc>',
        '<rect width="800" height="416" fill="#fbfaf6"/>',
        '<g font-family="sans-serif" fill="#142c3f" font-size="15">',
        '<text x="30" y="40" font-size="24" font-weight="bold">Mixed potential</text>',
        '<text x="30" y="74">Potential (mV)</text>',
        '<path d="M394 35h32" stroke="#ae431b" stroke-width="4"/>',
        '<text x="435" y="40">Anode · 1 cm²</text>',
        '<path d="M590 35h32" stroke="#006c83" stroke-width="4" stroke-dasharray="8 4"/>',
        '<text x="631" y="40">Cathode · 4 cm²</text>',
    ]
    for k, tick in enumerate(("0.1", "1", "10", "100", "1 000")):
        p, v = 116 + 156*k, 98 + 60*k
        svg += [
            f'<path d="M{p} 98v240 M116 {v}h624" stroke="#ccd4d3" fill="none"/>',
            f'<text x="{p}" y="365" text-anchor="middle">{tick}</text>',
            f'<text x="99" y="{v+5}" text-anchor="end">−{240+60*k}</text>',
        ]
    for key, colour, dash in (("Ia_A", "#ae431b", "none"), ("Ic_A", "#006c83", "10 5")):
        points = " ".join(f'{_x(r[key])},{_y(r["E_mV"])}' for r in rows)
        svg.append(f'<polyline points="{points}" fill="none" stroke="{colour}" '
                   f'stroke-width="4" stroke-dasharray="{dash}"/>')
    svg += [
        f'<path d="M116 {y}H{x}V338" stroke="#142c3f" stroke-dasharray="3 4" fill="none"/>',
        f'<circle cx="{x}" cy="{y}" r="7" stroke="#fbfaf6" stroke-width="3" fill="#142c3f"/>',
        f'<text x="{x}" y="{y-42}" font-weight="bold" text-anchor="middle">−360 mV</text>',
        f'<text x="{x}" y="{y-23}" text-anchor="middle">10 µA</text>',
        '<text x="428" y="398" text-anchor="middle">Total current magnitude (µA, logarithmic scale)</text>',
        '</g></svg>',
    ]
    return ("\n".join(svg) + "\n").encode("utf-8")
