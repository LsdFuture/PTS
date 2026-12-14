"""Read the next pulse, without resetting the state or estimating new parameters."""
import csv
import hashlib
import io

import numpy as np
from pypdf import PdfReader
import read
import check_inputs

def scan(doc,page):
    img=max((r.image for r in doc.pages[page-1].images),key=lambda im:im.width*im.height)
    return np.asarray(img.convert('L'))<128

def extract(folder):
    source=folder/'p16t.pdf'
    log=folder/'data3192.pdf'
    if hashlib.sha256(source.read_bytes()).hexdigest()!=read.FILES['p16t'] or \
       hashlib.sha256(log.read_bytes()).hexdigest()!='d01e6fc042439d6da06f40deff1845a6eb9feb411dd3bdba432345bc7bc65f93':
        raise ValueError('Check the version of the scans')
    thesis,report=PdfReader(source),PdfReader(log)
    buf=io.StringIO()
    out=csv.writer(buf,lineterminator='\n')
    out.writerow(['trial','time_s','fuel_kg_s_plot','steam_kg_s_plot','feedwater_kg_s_plot','drum_kgf_cm2'])
    for c in 'EJ':
        specs=check_inputs.PLOTS[c].copy()
        # Extend the window for the additional feedwater transient.
        specs[2]=(*specs[2][:-1],1775 if c=='J' else 1790)
        scale=read.SCALES[c][2]
        signals=scan(report,specs[0][0])
        pressure=scan(thesis,scale[0])
        for t in range(750,1081,30):
            if t==900:
                continue
            fuel,steam,feed=[check_inputs.read_point(signals,s,t) for s in specs]
            p=read.read_curve(pressure,scale,t)
            out.writerow([c,t,f'{fuel:.3f}',f'{steam:.1f}',f'{feed:.1f}',f'{p:.1f}'])
    return buf.getvalue()
