"""P16-G16 two valve pulses: field comparison with prescribed or predicted steam flow."""
import csv
import math
import os
import subprocess
import p16 as b

WORK = b.BUILD
aux = b.rows('outputs.csv')
assert aux.keys() == b.inputs.keys()
for key in aux:
    if key[1]<=690:
        assert all(aux[key][f]==b.obs[key][f] for f in ('valve_pct_approx','active_MW'))
FIELDS = ('pressure_kPa','steam_kg_s','power_MW','level_mm')
GRID = b.times+b.later
STEPS = (120,420,720,900)


def valve(c,t):
    return float(aux[c,t]['valve_pct_approx'])


def measured(c,t):
    return (b.pressure(c,t)/1e3,float(b.inputs[c,t]['steam_kg_s_plot']),
            float(aux[c,t]['active_MW']),float(aux[c,t]['drum_level_mm']))


def slope(c):
    """Fit local q/p ratio to the reported valve position on the first pulse only."""
    p0,q0,*_ = measured(c,90)
    xy = [(valve(c,t)-valve(c,90),measured(c,t)[1]*p0/(measured(c,t)[0]*q0)-1)
          for t in b.score]
    return sum(x*y for x,y in xy)/sum(x*x for x,y in xy)


def run(c,mode,n=1,interval=GRID,offset=0.,*,steam_factor=1.,ce2=.50,
        cap=95.,ua=1400.,heat=1.,circulation=(),ks=0.):
    p0,q0,power,level = measured(c,90)
    # A constant scale cancels in the regression of q*p0/(q0*p) on position.
    q0 *= steam_factor
    k = slope(c) if mode=='valve' else 0.
    pre = ' '.join(str(b.pressure(c,t)) for t in b.times[:3])
    lines = [pre, f'{power} {level} {valve(c,90)} {k}']
    for t in interval:
        v = b.inputs[c,t]
        drive = valve(c,t) if mode=='valve' and t>90 else float(v['steam_kg_s_plot'])*steam_factor
        if mode=='valve' and t<90:
            # Exactly the same prehistory as in the signal-driven run.
            drive+=ks*(b.pressure(c,t)-b.pressure(c,90))/1.e6
        fw = float(v['feedwater_kg_s_plot'])-offset
        lines.append(f"{t} {v['fuel_kg_s_plot']} {drive} {fw}")
    out = subprocess.run([str(WORK/'pts-p16.exe'),str(cap),str(n),'0',str(heat),str(ua),mode,str(ce2),
                          str(ks if mode=='flow' else 0.),*map(str,circulation)],
                         input='\n'.join(lines)+'\n',text=True,stdout=subprocess.PIPE,check=True,
                         cwd=WORK,env=dict(os.environ,PATH=str(b.BUILD)+';'+os.environ['PATH']))
    data = [list(map(float,row.split())) for row in out.stdout.splitlines()]
    if not all(math.isfinite(v) for row in data for v in row) or max(data[-1][:2])>1.e-7:
        raise ValueError('Conservation or finiteness check failed')
    y = {90:(p0,q0,power,level,0.)}
    for t,p,q,w,h,dm in data[1:-1]:
        y[int(t)] = (p/1e3,q,w,h,dm)
    transitions = [t+dt for t in STEPS if t<interval[-1] for dt in (1,10)]
    assert list(y)==sorted(list(range(90,interval[-1]+1,30))+transitions)
    info=dict(heat_MW=data[0][0]*heat/1e6,mass_defect=data[-1][0],energy_defect=data[-1][1])
    if circulation:
        info.update(riser_W=data[-1][2],drum_kg_s=data[-1][3])
    return y,info


def metrics(c,y,ts,mode,steam_factor=1.):
    result = {}
    for j,field in enumerate(FIELDS):
        if mode=='flow' and j==1:  # an imposed boundary is not a prediction
            continue
        d = [y[t][j]-measured(c,t)[j]*(steam_factor if j==1 else 1.) for t in ts]
        result[field] = dict(rmse=b.rms(d),bias=sum(d)/len(d),max_abs=max(map(abs,d)))
    return result
