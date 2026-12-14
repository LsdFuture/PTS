"""Compare two publications of the P16 data. Source curves only, no PTS simulation."""
import csv
import hashlib
import io

from pypdf import PdfReader
import numpy as np

# Page, time-zero x, horizontal pixels per 1000 s, change in y per 1000 s,
# two tick positions and values, and a half-open window to reject labels/axes.
PLOTS = {
    'E': [
        (94,255,446.5,-2.,909.5,7.70,1049.5,7.66,835,1035),
        (94,256,446.5,-2.,1231.5,105,1401.5,95,1210,1432),
        (94,257,446.,-1.5,1616.5,105,1707.5,100,1570,1760),
    ],
    'J': [
        (91,263,445.5,0.,840,4.34,1052.5,4.30,827,1040),
        (91,262,446,0.,1258.5,60,1398.5,50,1196,1414),
        (91,261.5,445.5,0.,1558.5,65,1669.5,55,1570,1760),
    ]
}


def read_point(image, spec, t):
    _, x0, step, drift, a, va, b, vb, low, high = spec
    x = round(x0 + step*t/1000)
    # SIMNON plotted stair steps. Use the horizontal line near a tick,
    # favouring the longer horizontal part over a vertical edge.
    strip = image[low:high, x-2:x+3].sum(axis=1)
    if strip.max() == 0:
        raise ValueError((spec, t, 'empty scan column'))
    selected = np.flatnonzero(strip >= min(3, strip.max()))
    runs = np.split(selected, np.where(np.diff(selected) > 1)[0]+1)
    line = max(runs, key=lambda r: strip[r].sum())
    y = low + float(np.median(line)) - drift*t/1000
    return va + (y-a)*(vb-va)/(b-a)


def check(folder, local):
    original = folder/'data3192.pdf'
    if hashlib.sha256(original.read_bytes()).hexdigest() != 'd01e6fc042439d6da06f40deff1845a6eb9feb411dd3bdba432345bc7bc65f93':
        raise ValueError('Recheck scan version and calibration before use')
    pdf = PdfReader(original)
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator='\n')
    out.writerow(['trial','log','time_s','fuel_kg_s_plot','steam_kg_s_plot','feedwater_kg_s_plot'])
    with (local/'p16.csv').open(encoding='ascii') as f:
        records = list(csv.DictReader(f))
    for case, code in [('E','D105A'),('J','D111A')]:
        specs = PLOTS[case]
        scan = max((r.image for r in pdf.pages[specs[0][0]-1].images),
                   key=lambda im: im.width * im.height)
        image = np.asarray(scan.convert('L')) < 128
        errors = []
        for row in records:
            if row['trial'] != case:
                continue
            t = int(row['time_s'])
            fuel, steam, feed = [read_point(image, s, t) for s in specs]
            out.writerow([case,code,t,f'{fuel:.3f}',f'{steam:.1f}',f'{feed:.1f}'])
            errors.append([steam - 0.231*float(row['steam_t_h']),
                           feed - 0.252*float(row['feedwater_t_h'])])
        assert len(errors)==21
        print(code, 'mean and max abs. differences from scaled 1971 curves, steam and feed (kg/s)')
        print(np.abs(errors).mean(0).round(2), np.abs(errors).max(0).round(2))
    return stream.getvalue()
