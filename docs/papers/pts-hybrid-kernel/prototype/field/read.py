"""Digitize the first pulse from the Eklund report.
"""
import csv
import hashlib
import io
import logging

import numpy as np
from pypdf import PdfReader

FILES = {
    'p16t': '4673e835b18066229793bb6b36419f5eab03f4fba6869b8844e2fce26363ddb6',
}
# Raw scan coordinates, before PDF scaling. Each tuple specifies PDF page,
# x at t=0, dx per 1000 s, baseline y, baseline dy per 1000 s, two y ticks
# and their values, and a half-open row window excluding the time axis.
# The valve is read from the recorded trace, never fitted to an output.
SCALES = {
    'E': [
        (60, 566, 240, 479, -3.35, 479, 50, 375.5, 55, 290, 464),
        (60, 569, 242, 817, -2.5, 817.5, 300, 620.5, 500, 660, 754),
        (60, 572, 243, 1157, -2.35, 1107.5, 130, 1009, 140, 977, 1139),
        (60, 578, 243, 1836, -3, 1785.5, 120, 1688, 140, 1632, 1812),
        (61, 393, 242, 410, -0.45, 358, 400, 234.5, 450, 180, 387),
    ],
    'J': [
        (67, 445, 243, 400, 0.6, 400, 35, 303.5, 40, 216, 390),
        (67, 446, 243, 740, 0.1, 644.5, 200, 546.5, 300, 580, 659),
        (67, 447, 242, 1080, 0, 1080, 100, 885.5, 120, 921, 1070),
        (67, 449, 241, 1758, -0.75, 1709.5, 60, 1606.5, 80, 1590, 1735),
        (68, 566, 241, 404, 5.7, 404, 200, 282, 250, 198, 391),
    ],
}
TIMES = [t for t in range(30, 691, 30) if t not in (120, 420)]


def read_curve(img, spec, time):
    _, x0, width, base, tilt, ya, va, yb, vb, lo, hi = spec
    x = x0 + time * width / 1000
    col = round(x)
    for _ in range(3):
        rows = lo + np.nonzero(img[lo:hi, col-1:col+2])[0]
        # The report contains isolated dark specks. Retain the densest
        # connected stroke within the window, without using the other plot.
        if rows.size:
            rows = max(np.split(rows, np.where(np.diff(rows) > 2)[0]+1), key=len)
        if not rows.size:
            raise ValueError((spec, time, 'empty column'))
        y = np.median(rows)
        col = round(x + (base - y) * tilt / width)
    if np.ptp(rows) > 30:
        raise ValueError((spec, time, 'inspect steep segment'))
    return va + (vb - va) * (y - tilt*time/1000 - ya) / (yb - ya)


def extract(folder):
    logging.getLogger("pypdf").setLevel(logging.ERROR)
    traces = {}
    for name, sha in FILES.items():
        path = folder / (name + '.pdf')
        if hashlib.sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError(f'Check the edition and pixel calibration of {path}')
        doc = PdfReader(path)
        scans = {}
        for run in 'EJ':
            data = []
            for spec in SCALES[run]:
                page = spec[0]
                if page not in scans:
                    image = max((r.image for r in doc.pages[page-1].images),
                                key=lambda im: im.width*im.height)
                    scans[page] = np.asarray(image.convert("L")) < 128
                data.append([read_curve(scans[page], spec, t) for t in TIMES])
            traces[run] = np.asarray(data).T

    stream = io.StringIO()
    out = csv.writer(stream, lineterminator='\n')
    out.writerow(['trial','time_s','valve_pct_approx','feedwater_t_h',
                  'drum_kgf_cm2','active_MW','steam_t_h'])
    for first in 'EJ':
        a = traces[first]
        for t, (v, f, p, power, flow) in zip(TIMES, a):
            out.writerow([first,t,f'{v:.1f}',f'{f:.0f}',f'{p:.1f}',
                          f'{power:.1f}',f'{flow:.0f}'])
    return stream.getvalue()
