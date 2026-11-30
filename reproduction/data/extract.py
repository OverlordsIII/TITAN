"""Regenerate the published data files from the paper's figures (provenance; not run by default).

Inputs (download them yourself):
  supplement   https://ars.els-cdn.com/content/image/1-s2.0-S1755436520300463-mmc1.docx
  figure 3, 4  nihms-1668653-f0003.jpg and -f0004.jpg from PMC7940592 (author manuscript figures)

  python data/extract.py --supplement mmc1.docx --figure3 nihms-1668653-f0003.jpg \
      --figure4 nihms-1668653-f0004.jpg --out data
Needs pymupdf and pillow in addition to requirements.txt.

The supplement's Figures S1-S7 are EMF files that embed the original PDF (a Mac Office GDI comment).
The PDFs hold every ggplot2 element as vector paths: the 2000 grey per-run curves of Figures S4-S6
(alpha 0.05), the Figure S7 bars and the S1-S3 step functions. Figures 3 and 4 are only available as
raster images, so their regression lines are digitized by colour (Figure 3, slate grey) or grey level
(Figure 4) and fitted in data coordinates from the axis ticks.
"""
import argparse
import csv
import json
import zipfile
from pathlib import Path

import numpy as np


def embedded_pdfs(docx):
    """{'S1': bytes, ...} from word/media/image1..7.emf."""
    out = {}
    with zipfile.ZipFile(docx) as z:
        for i in range(1, 8):
            data = z.read(f"word/media/image{i}.emf")
            start, end = data.find(b"%PDF"), data.rfind(b"%%EOF")
            out[f"S{i}"] = data[start : end + 5]
    return out


def drawings(pdf_bytes):
    import pymupdf

    page = pymupdf.open(stream=pdf_bytes, filetype="pdf")[0]
    items = []
    for d in page.get_drawings():
        pts = []
        for it in d["items"]:
            if it[0] == "l":
                if not pts or pts[-1] != (it[1].x, it[1].y):
                    pts.append((it[1].x, it[1].y))
                pts.append((it[2].x, it[2].y))
            elif it[0] == "re":
                pts += [(it[1].x0, it[1].y0), (it[1].x1, it[1].y1)]
        items.append(
            dict(
                color=d.get("color"),
                fill=d.get("fill"),
                width=d.get("width") or 0,
                opacity=d.get("stroke_opacity"),
                type=d["type"],
                pts=pts,
            )
        )
    return items


def major_grid(items):
    grid = [
        d
        for d in items
        if d["color"]
        and abs(d["color"][0] - 0.827) < 0.01
        and abs(d["width"] - 0.64) < 0.01
    ]
    vx = sorted(
        d["pts"][0][0] for d in grid if abs(d["pts"][0][0] - d["pts"][1][0]) < 1e-6
    )
    hy = sorted(
        d["pts"][0][1] for d in grid if abs(d["pts"][0][1] - d["pts"][1][1]) < 1e-6
    )
    return vx, hy


def curves(items, x_step, y_step):
    """Per-run degree counts from the alpha-0.05 grey strokes; -1 marks values clipped above the plot."""
    vx, hy = major_grid(items)
    sx, sy = (vx[1] - vx[0]) / x_step, (hy[-1] - hy[-2]) / y_step
    out = []
    for d in items:
        if (
            d["opacity"]
            and d["opacity"] < 0.1
            and len(d["pts"]) > 2
            and abs(d["color"][0] - 0.745) < 0.01
        ):
            x = np.rint([(p[0] - vx[0]) / sx for p in d["pts"]]).astype(int)
            y = np.rint([(hy[-1] - p[1]) / sy for p in d["pts"]]).astype(int)
            out.append(np.r_[np.full(x[0], -1), y].tolist())
    return out


def figure_s4_s6(pdfs, out):
    parts = [
        curves(drawings(pdfs["S4"]), 20, 50),
        curves(drawings(pdfs["S5"]), 1, 100),
        curves(drawings(pdfs["S6"]), 2, 50),
    ]
    assert all(len(p) == 2000 for p in parts)
    cols = (
        [f"inj_{k}" for k in range(55)]
        + [f"sex_{k}" for k in range(5)]
        + [f"sexinj_{k}" for k in range(9)]
    )
    with (out / "figure_s4_s6_curves.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["curve"] + cols)
        for i in range(2000):
            values = parts[0][i] + parts[1][i] + parts[2][i]
            w.writerow([i] + ["" if v < 0 else v for v in values])


def figure_s7(pdfs, out):
    items = drawings(pdfs["S7"])
    grid = [
        d
        for d in items
        if d["color"] and abs(d["color"][0] - 0.827) < 0.01 and d["type"] == "s"
    ]
    vx = sorted(
        {
            round(d["pts"][0][0], 3)
            for d in grid
            if abs(d["pts"][0][0] - d["pts"][1][0]) < 1e-6
        }
    )
    hy = sorted(
        {
            round(d["pts"][0][1], 3)
            for d in grid
            if abs(d["pts"][0][1] - d["pts"][1][1]) < 1e-6
        }
    )
    x_per, y_per = (vx[2] - vx[0]) / 100, (
        hy[-1] - hy[-3]
    ) / 50  # majors at 0/100/200 and 0/50/100/150
    bars = sorted(
        (
            min(p[0] for p in d["pts"]),
            max(p[0] for p in d["pts"]),
            min(p[1] for p in d["pts"]),
            max(p[1] for p in d["pts"]),
        )
        for d in items
        if d["type"] == "fs" and d["fill"] and abs(d["fill"][0] - 0.827) < 0.01
    )
    with (out / "figure_s7.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["left", "right", "runs"])
        for x0, x1, top, bottom in bars:
            w.writerow(
                [
                    round((x0 - vx[0]) / x_per, 3),
                    round((x1 - vx[0]) / x_per, 3),
                    round((bottom - top) / y_per),
                ]
            )


def regression_line(
    image, x_cal, y_cal, cols, rows, rgb=None, grey=None, keep_x=None, minres=2.0
):
    """Least-squares line through the line pixels of one panel, in data units."""
    from PIL import Image

    im = np.asarray(Image.open(image)).astype(float)
    if rgb is not None:
        mask = np.sqrt(((im - np.array(rgb)) ** 2).sum(2)) < 28
    else:
        g = im if im.ndim == 2 else im.mean(2)
        mask = (g > grey[0]) & (g < grey[1])
    (c0, v0), (c1, v1) = x_cal
    (r0, w0), (r1, w1) = y_cal
    pts = []
    for c in range(*cols):
        rr = np.flatnonzero(mask[rows[0] : rows[1], c])
        if 1 <= len(rr) <= 10:
            pts.append(
                (
                    v0 + (c - c0) * (v1 - v0) / (c1 - c0),
                    w0 + (rows[0] + rr.mean() - r0) * (w1 - w0) / (r1 - r0),
                )
            )
    x, y = np.array(pts).T
    if keep_x is not None:
        k = x >= keep_x
        x, y = x[k], y[k]
    A = np.c_[x, np.ones_like(x)]
    keep = np.ones(len(x), bool)
    for _ in range(4):
        slope, intercept = np.linalg.lstsq(A[keep], y[keep], rcond=None)[0]
        res = np.abs(y - (slope * x + intercept))
        keep = res < max(minres, 3 * np.median(res))
    return slope, intercept, x[keep].min(), x[keep].max()


FIGURE3 = {  # panel: x calibration (pixel, value) pairs, x pixel range, row of the y-axis calibration
    "components": (((258.5, 4), (718.0, 16)), (120, 745), 1),
    "main_size": (((899.5, 380), (1462.0, 430)), (875, 1500), 1),
    "density": (((247.0, 0.010), (641.5, 0.013)), (120, 745), 2),
    "betweenness": (((976.5, 0.0060), (1431.5, 0.0075)), (875, 1500), 2),
    "distance": (((260.5, 3.50), (627.5, 4.00)), (120, 745), 3),
    "diameter": (((899.5, 7), (1473.5, 10)), (875, 1500), 3),
    "centralization": (((162.0, 0.050), (623.5, 0.125)), (120, 745), 4),
    "two_core": (((991.0, 0.15), (1346.0, 0.25)), (875, 1500), 4),
}
FIGURE3_ROWS = {
    1: (303.0, 220.5),
    2: (706.5, 623.5),
    3: (1109.0, 1026.5),
    4: (1512.5, 1429.5),
}  # y=0 and y=100


def figures_3_4(figure3, figure4, out):
    rows = []
    for panel, (xcal, cols, row) in FIGURE3.items():
        y0, y100 = FIGURE3_ROWS[row]
        s, i, lo, hi = regression_line(
            figure3,
            xcal,
            ((y0, 0), (y100, 100)),
            cols,
            (int(y100) - 192, int(y0) + 5),
            rgb=(112, 128, 144),
        )
        rows.append(("3", panel, s, i, lo, hi))
    s, i, lo, hi = regression_line(
        figure3,
        ((279.0, 0.05), (657.5, 0.15)),
        ((1915, 0), (1843, 200)),
        (120, 745),
        (1640, 1930),
        rgb=(112, 128, 144),
        keep_x=0.045,
        minres=3.0,
    )
    rows.append(("3", "transitivity", s, i, 0.0149, 0.166))
    for panel, xcal, cols in [
        ("ii_degree", ((141.5, 10), (238.0, 20)), (112, 595)),
        ("ii_betweenness", ((719.0, 0.0), (829.5, 0.05)), (700, 1205)),
        ("ii_eccentricity", ((1327.0, 4), (1478.0, 5)), (1300, 1790)),
    ]:
        s, i, lo, hi = regression_line(
            figure4, xcal, ((692, 0), (472, 100)), cols, (60, 705), grey=(60, 135)
        )
        rows.append(("4", panel, s, i, lo, hi))
    with (out / "figure3_4_lines.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["figure", "panel", "slope", "intercept", "x_min", "x_max"])
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--supplement", type=Path, required=True)
    p.add_argument("--figure3", type=Path)
    p.add_argument("--figure4", type=Path)
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    pdfs = embedded_pdfs(a.supplement)
    figure_s4_s6(pdfs, a.out)
    figure_s7(pdfs, a.out)
    if a.figure3 and a.figure4:
        figures_3_4(a.figure3, a.figure4, a.out)


if __name__ == "__main__":
    main()
