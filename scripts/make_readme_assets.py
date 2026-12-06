#!/usr/bin/env python3
"""Generate the SVG artwork used by README.md (docs/assets/).

Presentation only: nothing written here feeds a verified value or table,
and nothing here is checksummed.

* docs/assets/lightcurve_{light,dark}.svg -- the differential V-band light
  curve of IRAS 22272+5435 (Hrivnak et al.) exactly as the v3.7 fit used it
  (results/v37/prepared/cool_lcs/IRAS22272+5435.parquet). Epochs appear in
  time order once when the page loads; the static end state is the plot.
* docs/assets/icons/*.svg -- monochrome 16 px section icons.

    python scripts/make_readme_assets.py
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "assets"
STAR = "IRAS22272+5435"

FONT = "-apple-system,BlinkMacSystemFont,'Segoe UI','Noto Sans',Helvetica,Arial,sans-serif"
THEMES = {  # GitHub Primer neutrals
    "light": dict(bg="#ffffff", fg="#1f2328", muted="#59636e", grid="#d1d9e0", ink="#0969da"),
    "dark": dict(bg="#0d1117", fg="#f0f6fc", muted="#9198a1", grid="#3d444d", ink="#4493f8"),
}


def write(path: Path, svg: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(svg.strip() + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {path.relative_to(ROOT).as_posix()}")


def jd_to_year(jd):
    return 2000.0 + (np.asarray(jd) - 2451544.5) / 365.25


def lightcurve(theme: str) -> None:
    c = THEMES[theme]
    lc = pd.read_parquet(ROOT / "results/v37/prepared/cool_lcs" / f"{STAR}.parquet")
    v = lc[lc.band == "V"].sort_values("t")
    yr, mag = jd_to_year(v.t.to_numpy()), v.mag.to_numpy()

    W, H = 960, 260
    L, R, T, B = 64, 20, 34, 46
    pw, ph = W - L - R, H - T - B
    x0, x1 = np.floor(yr.min()), np.ceil(yr.max())
    pad = 0.04 * (mag.max() - mag.min())
    m0, m1 = mag.min() - pad, mag.max() + pad
    X = lambda y: L + (y - x0) / (x1 - x0) * pw
    Y = lambda m: T + (m - m0) / (m1 - m0) * ph

    grid, labels = [], []
    for y in range(int(x0), int(x1) + 1, 2):
        grid.append(f'<line x1="{X(y):.1f}" y1="{T}" x2="{X(y):.1f}" y2="{T + ph}"/>')
        labels.append(f'<text x="{X(y):.1f}" y="{T + ph + 18}" text-anchor="middle">{y}</text>')
    for m in np.arange(np.ceil(m0 * 10) / 10, m1, 0.1):
        grid.append(f'<line x1="{L}" y1="{Y(m):.1f}" x2="{L + pw}" y2="{Y(m):.1f}"/>')
        labels.append(f'<text x="{L - 8}" y="{Y(m) + 4:.1f}" text-anchor="end">{m:.1f}</text>'.replace(">-", ">−"))

    span = 2.4
    pts = "".join(
        f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="2" style="animation-delay:{span * (a - yr.min()) / (yr.max() - yr.min()):.2f}s"/>'
        for a, b in zip(yr, mag)
    )
    svg = f"""
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img" aria-labelledby="t">
<title id="t">Differential V-band light curve of IRAS 22272+5435, {len(yr)} epochs, {yr.min():.0f} to {yr.max():.0f}, as used in the v3.7 fit</title>
<style>
  text{{font-family:{FONT};font-size:12px;fill:{c['muted']}}}
  .g line{{stroke:{c['grid']};stroke-width:1}}
  .p circle{{fill:{c['ink']};opacity:0;animation:in .35s ease-out forwards}}
  @keyframes in{{to{{opacity:.85}}}}
  @media (prefers-reduced-motion:reduce){{.p circle{{animation:none;opacity:.85}}}}
</style>
<rect width="{W}" height="{H}" fill="{c['bg']}"/>
<text x="{L}" y="20" style="fill:{c['fg']};font-size:13px;font-weight:600">IRAS 22272+5435</text>
<text x="{L + 122}" y="20">differential V, Hrivnak et al.; {len(yr)} epochs as used in the v3.7 fit (classified oscillatory SHO, Q50 = 1.81)</text>
<g class="g">{''.join(grid)}</g>
<rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="none" stroke="{c['muted']}" stroke-width="1"/>
<g>{''.join(labels)}</g>
<text x="{L + pw / 2}" y="{H - 6}" text-anchor="middle">Year</text>
<text transform="translate(16 {T + ph / 2}) rotate(-90)" text-anchor="middle">ΔV (mag)</text>
<g class="p">{pts}</g>
</svg>
"""
    write(OUT / f"lightcurve_{theme}.svg", svg)


ICON_COLOR = "#8c959f"
ICONS = {
    "results": '<path d="M2 2v12h12"/><path d="M5 10l3-3 2 2 4-4"/>',
    "check": '<path d="M8 1.5l5.5 2v4.2c0 3.2-2.3 5.8-5.5 6.8-3.2-1-5.5-3.6-5.5-6.8V3.5z"/><path d="M5.5 8l1.8 1.8L10.5 6.5"/>',
    "flow": '<circle cx="3.5" cy="4" r="1.5"/><circle cx="3.5" cy="12" r="1.5"/><circle cx="12.5" cy="8" r="1.5"/><path d="M5 4h2.5A2.5 2.5 0 0 1 10 6.5V8h1M5 12h2.5A2.5 2.5 0 0 0 10 9.5V8"/>',
    "audit": '<path d="M1.5 8h3l1.5-4.5 3 9 1.5-4.5h4"/>',
    "folder": '<path d="M1.5 4a1 1 0 0 1 1-1h3.5l1.5 1.5h6a1 1 0 0 1 1 1V12a1 1 0 0 1-1 1h-11a1 1 0 0 1-1-1z"/>',
    "data": '<ellipse cx="8" cy="3.5" rx="5.5" ry="1.8"/><path d="M2.5 3.5v9c0 1 2.5 1.8 5.5 1.8s5.5-.8 5.5-1.8v-9M2.5 8c0 1 2.5 1.8 5.5 1.8s5.5-.8 5.5-1.8"/>',
    "cite": '<path d="M3 4h3.5v3.5c0 2.3-1.1 3.8-3 4.5M9.5 4H13v3.5c0 2.3-1.1 3.8-3 4.5"/>',
    "law": '<path d="M8 2v12M4 14h8M2.5 5h11M4.5 5L2.5 9.5a2 2 0 0 0 4 0zM11.5 5l-2 4.5a2 2 0 0 0 4 0z"/>',
}


def icons() -> None:
    for name, body in ICONS.items():
        write(
            OUT / "icons" / f"{name}.svg",
            f'<svg xmlns="http://www.w3.org/2000/svg" width="16" height="16" viewBox="0 0 16 16" fill="none" '
            f'stroke="{ICON_COLOR}" stroke-width="1.3" stroke-linecap="round" stroke-linejoin="round" '
            f'aria-hidden="true">{body}</svg>',
        )


if __name__ == "__main__":
    for th in THEMES:
        lightcurve(th)
    icons()
