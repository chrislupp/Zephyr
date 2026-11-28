#!/usr/bin/env python3
#
#     Project Zephyr
#
#     Copyright 2024-2026, Christopher A. Lupp
#
#     This program is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#     This work has been cleared for public release, distribution unlimited,
#     case number: AFRL-2026-2198.
#
#     The views expressed are those of the authors and do not reflect the
#     official guidance or position of the United States Government, the
#     Department of Defense or of the United States Air Force.
#
#     Statement from DoD: The Appearance of external hyperlinks does not
#     constitute endorsement by the United States Department of Defense (DoD)
#     of the linked websites, of the information, products, or services
#     contained therein. The DoD does not exercise any editorial, security, or
#     other control over the information you may find at these locations.
"""Render the Zephyr logo, its icon and favicon.

The mark is a Z. Its diagonal is a swept vortex lattice, each panel filled
with its own loading; its top and bottom bars are thin swept lines that
continue the lattice's edges and curve into the Z at their needle tips.

The panel fills are Zephyr's solution of the mark's own shape, not an
illustration. The diagonal is treated as an oblique wing: chord along x (flow
from the left), span along the band, constant sweep from end to end, uniform
panels, no symmetry plane, 5 degrees angle of attack. Each value below is the
panel loading dCp = 2 Gamma / (V dx) with unit freestream speed, normalised
by its maximum. To regenerate them, solve with the public API:

    let mut wing = Surface::new("Band");
    wing.set_chordwise_panel_count(nc);       // 4 (mark) or 3 (icon)
    wing.set_spanwise_panel_count(ns);        // 10 (mark) or 5 (icon)
    wing.set_chordwise_spacing(SpacingType::Uniform);
    wing.set_spanwise_spacing(SpacingType::Uniform);
    wing.add_section(Section::new(Vec3::new(le_top, top, 0.0), chord, 0.0));
    wing.add_section(Section::new(Vec3::new(le_bot, bot, 0.0), chord, 0.0));
    // mark: top 16, bot 84, le_top 69, le_bot 4, chord 27
    // icon: top 18, bot 82, le_top 64, le_bot 4, chord 32

and print 2 * circulation[i] / chordwise_width for each vortex, ordered
top to bottom, then leading to trailing edge.

The wordmark is Host Grotesk (the documentation's typeface), outlined so the
files render without the font. Outlining needs fontTools; PNG exports need
rsvg-convert. Run from anywhere:

    python3 docs/scripts/render_logo.py

Files are written to docs/static/img/ (favicon) and docs/static/img/logo/.
"""
import math
import shutil
import subprocess
from pathlib import Path

DOCS = Path(__file__).resolve().parent.parent
STATIC = DOCS / "static" / "img"
OUT = STATIC / "logo"
FONT = DOCS / "src" / "fonts" / "host-grotesk-latin-wght-normal.woff2"

INK_DARK_GROUND = "#e6edf3"   # --z-ink, dark theme
INK_LIGHT_GROUND = "#0d1520"  # --z-ink, light theme
TILE = "#161e27"              # --z-raised, dark theme
TILE_EDGE = "#2c3a48"         # --z-line-strong, dark theme

# Normalised panel loading, rows top to bottom, columns leading to trailing edge.
LOAD_MARK = [
    [0.8342, 0.2140, 0.0806, 0.0306],
    [0.9659, 0.3521, 0.1660, 0.0706],
    [1.0000, 0.3996, 0.2156, 0.1043],
    [0.9987, 0.4132, 0.2359, 0.1226],
    [0.9767, 0.4109, 0.2409, 0.1297],
    [0.9377, 0.3981, 0.2370, 0.1302],
    [0.8802, 0.3759, 0.2263, 0.1261],
    [0.7985, 0.3420, 0.2083, 0.1179],
    [0.6795, 0.2900, 0.1796, 0.1041],
    [0.4889, 0.2021, 0.1284, 0.0796],
]
LOAD_ICON = [
    [0.9137, 0.2426, 0.0793],
    [1.0000, 0.3589, 0.1532],
    [0.9643, 0.3705, 0.1765],
    [0.8550, 0.3358, 0.1679],
    [0.6374, 0.2480, 0.1316],
]

# The mark is drawn in a 100 x 100 box. The icon cut is the same construction
# with fewer, larger panels and heavier bars so it holds at 16 px.
MARK = dict(top=16, bot=84, chord=27, bar=2.8, rise=6.5, gap=0.55, swell=0.9, load=LOAD_MARK)
ICON = dict(top=18, bot=82, chord=32, bar=6.0, rise=7.0, gap=1.3, swell=0.6, load=LOAD_ICON)
X_LEFT, X_RIGHT = 4.0, 96.0

VIRIDIS = [
    (0.0, (68, 1, 84)), (0.13, (71, 44, 122)), (0.25, (59, 81, 139)),
    (0.38, (44, 113, 142)), (0.5, (33, 144, 141)), (0.63, (39, 173, 129)),
    (0.75, (92, 200, 99)), (0.88, (170, 220, 50)), (1.0, (253, 231, 37)),
]
# Only the part of the map that stays clear of the ground it sits on: no deep
# purple on graphite, no pale yellow-green on white.
SLICE = {"dark": (0.30, 0.92), "light": (0.22, 0.80)}


def viridis(t):
    t = min(max(t, 0.0), 1.0)
    for (t0, c0), (t1, c1) in zip(VIRIDIS, VIRIDIS[1:]):
        if t <= t1:
            f = (t - t0) / (t1 - t0)
            return "#%02x%02x%02x" % tuple(round(a + (b - a) * f) for a, b in zip(c0, c1))
    return "#fde725"


def path(points):
    return "M" + " L".join(f"{x:.2f} {y:.2f}" for x, y in points) + " Z"


def inset(quad, g):
    """Shrink a parallelogram toward its centre by g along both of its axes."""
    a = (quad[1][0] - quad[0][0], quad[1][1] - quad[0][1])
    b = (quad[3][0] - quad[0][0], quad[3][1] - quad[0][1])
    ua = (a[0] / math.hypot(*a), a[1] / math.hypot(*a))
    ub = (b[0] / math.hypot(*b), b[1] / math.hypot(*b))
    signs = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
    return [(p[0] + sa * ua[0] * g + sb * ub[0] * g, p[1] + sa * ua[1] * g + sb * ub[1] * g)
            for p, (sa, sb) in zip(quad, signs)]


def bar(x_root, y_edge, x_tip, width, rise, side, swell, straight=0.64, n=240):
    """Thin swept bar lying flush on y_edge (side +1 above it, -1 below it).

    It grows from a slightly swollen root at the lattice corner, runs at
    constant width, then curves toward the inside of the Z and tapers to a
    needle.
    """
    centre, widths = [], []
    for i in range(n + 1):
        u = i / n
        v = max(0.0, (u - straight) / (1 - straight))
        centre.append((x_root + (x_tip - x_root) * u, y_edge - side * width / 2 + side * rise * v ** 2.2))
        widths.append(width * (1 + swell * math.exp(-u / 0.05)) * ((1 - v ** 1.4) ** 0.9 if v > 0 else 1))
    left, right = [], []
    for i, (p, w) in enumerate(zip(centre, widths)):
        a, b = centre[max(i - 1, 0)], centre[min(i + 1, n)]
        dx, dy = b[0] - a[0], b[1] - a[1]
        m = math.hypot(dx, dy)
        nx, ny = -dy / m, dx / m
        left.append((p[0] + nx * w / 2, p[1] + ny * w / 2))
        right.append((p[0] - nx * w / 2, p[1] - ny * w / 2))
    return left + right[::-1]


def mark(cut, ink, ground, uid, mono=False):
    """SVG body of the mark in its 100 x 100 box."""
    top, bot, chord = cut["top"], cut["bot"], cut["chord"]
    load = cut["load"]
    ns, nc = len(load), len(load[0])
    k = (X_LEFT - X_RIGHT + chord) / (bot - top)  # x shift per unit y along the sweep
    trailing = lambda y: X_RIGHT + (y - top) * k
    leading = lambda y: trailing(y) - chord
    lo, hi = SLICE[ground]
    body = []
    for j in range(ns):
        ya, yb = top + (bot - top) * j / ns, top + (bot - top) * (j + 1) / ns
        for c in range(nc):
            ca, cb = c / nc, (c + 1) / nc
            quad = [(leading(ya) + chord * ca, ya), (leading(ya) + chord * cb, ya),
                    (leading(yb) + chord * cb, yb), (leading(yb) + chord * ca, yb)]
            fill = ink if mono else viridis(lo + (hi - lo) * load[j][c])
            body.append(f'<path d="{path(inset(quad, cut["gap"]))}" fill="{fill}"/>')
    top_bar = bar(trailing(top) + 8, top, X_LEFT, cut["bar"], cut["rise"], +1, cut["swell"])
    bottom_bar = bar(leading(bot) - 8, bot, X_RIGHT, cut["bar"], cut["rise"], -1, cut["swell"])
    # Each bar's root is cut along the lattice's slanted edge.
    clip_top = [(trailing(top - 20), top - 20), (trailing(top + 4), top + 4), (-60, top + 4), (-60, top - 20)]
    clip_bot = [(leading(bot - 4), bot - 4), (leading(bot + 20), bot + 20), (160, bot + 20), (160, bot - 4)]
    body.append(f'<clipPath id="{uid}t"><path d="{path(clip_top)}"/></clipPath>'
                f'<clipPath id="{uid}b"><path d="{path(clip_bot)}"/></clipPath>')
    body.append(f'<path clip-path="url(#{uid}t)" d="{path(top_bar)}" fill="{ink}"/>')
    body.append(f'<path clip-path="url(#{uid}b)" d="{path(bottom_bar)}" fill="{ink}"/>')
    return "".join(body)


def wordmark(text, cap_height, fill):
    """Host Grotesk outlines for text, baseline at y = 0; returns (svg, width)."""
    from fontTools.pens.boundsPen import BoundsPen
    from fontTools.pens.svgPathPen import SVGPathPen
    from fontTools.pens.transformPen import TransformPen
    from fontTools.ttLib import TTFont
    from fontTools.varLib.instancer import instantiateVariableFont

    font = instantiateVariableFont(TTFont(FONT), {"wght": 560})
    glyphs, cmap = font.getGlyphSet(), font.getBestCmap()
    units = font["head"].unitsPerEm
    pen, bounds, x = SVGPathPen(glyphs), BoundsPen(glyphs), 0.0
    for ch in text:
        g = glyphs[cmap[ord(ch)]]
        g.draw(TransformPen(pen, (1, 0, 0, -1, x, 0)))
        g.draw(TransformPen(bounds, (1, 0, 0, 1, x, 0)))
        x += g.width - 0.01 * units
    s = cap_height / font["OS/2"].sCapHeight
    x0, _, x1, _ = bounds.bounds
    return (f'<path transform="translate({-x0 * s:.3f} 0) scale({s:.5f})" d="{pen.getCommands()}" fill="{fill}"/>',
            (x1 - x0) * s)


def svg(view, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{view}" role="img" aria-label="{title}">'
            f'<title>{title}</title>{body}</svg>\n')


def write(name, text):
    target = OUT / name if not name.startswith("../") else STATIC / name[3:]
    target.write_text(text)
    return target


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    view = "0 10 100 80"
    for ground, ink in (("dark", INK_DARK_GROUND), ("light", INK_LIGHT_GROUND)):
        write(f"zephyr-mark-{ground}.svg", svg(view, mark(MARK, ink, ground, "m"), "Zephyr"))
        write(f"zephyr-icon-{ground}.svg", svg(view, mark(ICON, ink, ground, "i"), "Zephyr"))
        write(f"zephyr-mark-mono-{ground}.svg", svg(view, mark(MARK, ink, ground, "o", mono=True), "Zephyr"))
        # Lockup: the icon cut beside the wordmark; the lattice spans 1.35 cap heights.
        cap = 40.0
        scale = cap * 1.35 / (ICON["bot"] - ICON["top"])
        word, width = wordmark("Zephyr", cap, ink)
        mark_w = 100 * scale
        body = (f'<g transform="translate(0 {-10 * scale:.3f}) scale({scale:.4f})">{mark(ICON, ink, ground, "l")}</g>'
                f'<g transform="translate({mark_w + 0.4 * cap:.3f} {40 * scale + cap / 2:.3f})">{word}</g>')
        write(f"zephyr-logo-{ground}.svg",
              svg(f"0 0 {mark_w + 0.4 * cap + width:.2f} {80 * scale:.2f}", body, "Zephyr"))
    # Favicon and app icon: the icon cut on the graphite tile, so it holds on any tab bar.
    tile = (f'<rect x="1" y="1" width="98" height="98" rx="22" fill="{TILE}" stroke="{TILE_EDGE}" stroke-width="1.5"/>'
            f'<g transform="translate(8 8) scale(0.84)">{mark(ICON, INK_DARK_GROUND, "dark", "f")}</g>')
    favicon = write("../favicon.svg", svg("0 0 100 100", tile, "Zephyr"))
    app = write("zephyr-app-icon.svg", svg("0 0 100 100", tile, "Zephyr"))
    if shutil.which("rsvg-convert"):
        for size, name in ((180, "apple-touch-icon.png"), (512, "zephyr-app-icon-512.png")):
            subprocess.run(["rsvg-convert", "-w", str(size), "-h", str(size), str(app), "-o", str(OUT / name)], check=True)
    print(f"wrote {favicon} and {OUT}/")


if __name__ == "__main__":
    main()
