"""Draw the certified tenfold resistance comparison from its exact junction grid."""

from fractions import Fraction as Q


def decimal(value):
    # Coordinates and annotations are rounded only for display.
    hundreds = round(100 * value)
    return f"{hundreds // 100}.{hundreds % 100:02d}"


def curve(nodes, resistance):
    points = []
    for node in nodes:
        j = Q(node["current"])
        v = Q(node["junction"]) - resistance * j
        points.append((1000 * v, 1000 * j))
    while points[1][0] <= 0:
        points.pop(0)
    # Intersect the first chord with the short-circuit axis.
    (a, b), (c, d) = points[:2]
    points[0] = (0, (c * b - a * d) / (c - a))
    return points


def render(data):
    trial = data["defects"][1]
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="400" viewBox="0 0 1040 400">',
        '<title>Effect of a tenfold increase in series resistance</title>',
        '<desc>Peak power density falls by half at unchanged open-circuit voltage. '
        'Dots mark the maximum-power points on both plots.</desc>',
        '<rect width="1040" height="400" fill="#f8fafb" rx="14"/>',
        '<g font-family="sans-serif" font-size="16" fill="#293b4d">',
    ]
    for side, heading in enumerate(("Current density (mA/cm²)", "Power density (mW/cm²)")):
        left = 60 + 516 * side
        svg.append(f'<g transform="translate({left} 0)">')
        svg.append(f'<text y="38" font-size="20" font-weight="bold">{heading}</text>')
        for i in range(5):
            x, y = 100 * i, 326 - 64 * i
            svg.extend([
                f'<path d="M0 {y}h420 M{x} 70V326" stroke="#d3dfe6"/>',
                f'<text x="-12" y="{y + 5}" text-anchor="end">{i * (5 if side else 10)}</text>',
                f'<text x="{x}" y="350" text-anchor="middle">{150 * i}</text>',
            ])
        svg.append('<path d="M0 70V326H420" stroke="#8295a5" fill="none"/>')
        svg.append('<text x="210" y="382" text-anchor="middle">Terminal voltage (mV)</text>')

        def xy(v, j):
            ordinate = v * j / 500 if side else j
            return f"{decimal(v * Q(2, 3))} {decimal(326 - ordinate * Q(32, 5))}"

        for name, scale, colour in (("nominal", 1, "#00658f"), ("damaged", 10, "#b74c12")):
            points = curve(data["nodes"], scale * Q(trial["rs"]))
            commands = ["M" + xy(*points[0])]
            for (v, j), (w, k) in zip(points, points[1:]):
                # A linear J(V) gives an exact quadratic Bezier for P(V).
                if side:
                    cross = (v * k + w * j) / 1000
                    control = decimal((v + w) / 3) + " " + decimal(326 - cross * Q(32, 5))
                    commands.append("Q" + control + " " + xy(w, k))
                else:
                    commands.append("L" + xy(w, k))
            dash = ' stroke-dasharray="9 5"' if scale == 10 else ""
            svg.append(f'<path d="{" ".join(commands)}" stroke="{colour}"{dash} '
                       'stroke-width="3.5" stroke-linejoin="round" fill="none"/>')
            peak = trial[name]
            centre = xy(1000 * Q(peak["voltage"]), 1000 * Q(peak["current"]))
            svg.append(f'<g transform="translate({centre})" fill="{colour}">')
            svg.append('<circle r="6" stroke="#fff" stroke-width="2"/>')
            if side:
                label = decimal(1000 * Q(peak["power"]))
                svg.append(f'<text y="-13" text-anchor="middle" font-weight="bold">{label}</text>')
            svg.append('</g>')
        svg.append('</g>')
    svg.append('</g></svg>')
    return ("\n".join(svg) + "\n").encode("utf-8")
