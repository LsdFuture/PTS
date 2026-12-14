"""Read level, active power and manual valve position on the pressure grid.

The scan is Eklund (1971), Figs. 5.5 and 5.10.  No PTS result is read.
"""
import csv
import hashlib
import io
from pypdf import PdfReader
from continuation import scan
import read

# Untilted y ticks are 0 and +100 mm (E) or 0 and +200 mm (J).
LEVEL = {
    'E': (60, 575, 243, 1496.5, -2.6, 1397, 0, 1299, 100, 1220, 1470),
    'J': (67, 448, 242, 1418.5, -0.4, 1321.5, 0, 1225.5, 200, 1190, 1405),
}


def extract(folder):
    path = folder / 'p16t.pdf'
    if hashlib.sha256(path.read_bytes()).hexdigest() != read.FILES['p16t']:
        raise ValueError('Unexpected edition of the thesis')
    thesis = PdfReader(path)
    stream = io.StringIO()
    out = csv.writer(stream, lineterminator='\n')
    out.writerow(['trial', 'time_s', 'valve_pct_approx', 'drum_level_mm', 'active_MW'])
    for c, level in LEVEL.items():
        img = scan(thesis, level[0])
        for t in range(30, 1081, 30):
            if t in (120, 420, 720, 900):
                continue
            valve, height, power = [read.read_curve(img, s, t)
                                    for s in (read.SCALES[c][0], level, read.SCALES[c][3])]
            out.writerow([c, t, f'{valve:.1f}', f'{height:.0f}', f'{power:.1f}'])
    return stream.getvalue()
