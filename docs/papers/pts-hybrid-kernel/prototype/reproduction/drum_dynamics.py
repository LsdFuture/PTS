"""P16-G16. Riser and submerged-steam balances in the PTS equation block.

Run field/prepare.py before starting. --checks adds sensitivity tests.
"""
import csv
import hashlib
import io
import math
import os
import subprocess
import sys
import outputs as o
import p16 as b

# Vr, Ad, Adc, Td, Vsd_ref, feed temperature, initial water m3 (0: use
# the existing 40 t), account for observed pressure drift on initialization.
DYNAMIC = (37.,20.,.35,12.,8.,300.,0.,1)
ORIGINAL = ()
UNIT = (1.,1.)
T = (b.score,b.later)
WINDOWS = (90,390,690,870)


def factor(c):
    return .2447/.231 if c=='E' else 1.


def simulate(c,geom=DYNAMIC,gains=UNIT,mode='flow',**kw):
    return o.run(c,mode,steam_factor=factor(c)*gains[1],ce2=.44 if c=='E' else .50,
                 heat=gains[0],circulation=geom,**kw)


def fit(c,geom=DYNAMIC,weight=5.,**kw):
    """Two dimensionless gains. No second-pulse inputs or outputs in the fit.

    Equal weighting of 100 kPa and 20 mm is a numerical scale choice.
    This is deterministic Gauss-Newton, not a measurement-noise model.
    """
    def errors(h,s):
        y,_=simulate(c,geom,(h,s),interval=b.times,**kw)
        assert max(y)==690
        return [(y[t][j]-o.measured(c,t)[j])*w for t in b.score for j,w in [(0,1.),(3,weight)]]

    def dot(a,bv):
        return math.fsum(u*v for u,v in zip(a,bv))

    h=s=1.
    eps=1.e-5
    for _ in range(10):
        r=errors(h,s)
        u=[(a-bv)/eps for a,bv in zip(errors(h+eps,s),r)]
        v=[(a-bv)/eps for a,bv in zip(errors(h,s+eps),r)]
        aa,ab,bb=dot(u,u),dot(u,v),dot(v,v)
        ar,br=dot(u,r),dot(v,r)
        det=aa*bb-ab*ab
        if det<1.e-8*aa*bb:
            raise ValueError('Cannot distinguish the two gain sensitivities')
        dh,ds=(ab*br-bb*ar)/det,(ab*ar-aa*br)/det
        h+=dh
        s+=ds
        if max(abs(dh),abs(ds))<1.e-8:
            return round(h,7),round(s,7)
    raise ValueError('Two-gain fit did not converge')


def scores(c,y):
    return tuple(b.rms([y[t][j]-o.measured(c,t)[j] for t in ts]) for ts in T for j in (0,3))


def free_thermal(ks):
    """Exploratory six-parameter fit, using both first pulses. Scaled QR."""
    def residual(z):
        values=[]
        for j,c in enumerate('EJ'):
            y,_=simulate(c,DYNAMIC,(z[2+j],z[4+j]),cap=z[0],ua=z[1],ks=ks,interval=b.times)
            values.extend((y[t][i]-o.measured(c,t)[i])*w
                          for t in b.score for i,w in [(0,1.),(3,5.)])
        return values
    def dot(u,v):
        return math.fsum(a*b0 for a,b0 in zip(u,v))
    h=[1.,10.,.0002,.0002,.0001,.0001]
    z=[150.,500. if ks else 1000.,1.,1.,1.,1.]
    for _ in range(20):
        residual0=residual(z)
        q=[]
        r=[[0.]*6 for i in range(6)]
        for j in range(6):
            point=z.copy()
            point[j]+=h[j]
            v=[a-b0 for a,b0 in zip(residual(point),residual0)]
            for i,u in enumerate(q):
                r[i][j]=dot(u,v)
                v=[a-r[i][j]*b0 for a,b0 in zip(v,u)]
            r[j][j]=math.sqrt(dot(v,v))
            if r[j][j]<1.e-9:
                raise ValueError('Singular exploratory fit')
            q.append([a/r[j][j] for a in v])
        dz=[0.]*6
        for i in reversed(range(6)):
            dz[i]=(-dot(q[i],residual0)-dot(r[i],dz))/r[i][i]
        z=[a+s*d for a,s,d in zip(z,h,dz)]
        if max(map(abs,dz))<.001:
            return z
    raise ValueError('Thermal fit did not converge')


def original_level(y):
    """Bt4 applied to exactly the same PTS inventory and steam history."""
    return {t:(p,q,w,y[90][3]+(dm+(380./3.)*(q-y[90][1]))/18.,dm)
            for t,(p,q,w,l,dm) in y.items()}


def swings(y):
    return [y[t+60][3]-y[t][3] for t in WINDOWS]


def report(c,name,y):
    print(f'{c} {name:<20} '+ ' '.join(f'{v:8.3f}' for v in scores(c,y)))


def check_run(c,mode,params,y,info):
    # The 690-s prefix must not depend on any of the future input records.
    first,_=simulate(c,DYNAMIC,params,mode,interval=b.times)
    if any(y[t]!=row for t,row in first.items()):
        raise ValueError('second pulse affected prefix')
    half,_=simulate(c,DYNAMIC,params,mode,n=2)
    tiny,_=simulate(c,DYNAMIC,params,mode,n=4)
    def difference(u,v):
        return [max(abs(u[t][j]-v[t][j]) for t in b.score+b.later) for j in (0,3)]
    delta,refinement=difference(y,half),difference(half,tiny)
    if not all(a>b0 for a,b0 in zip(delta,refinement)):
        raise ValueError('step refinement did not reduce differences')
    print(c,mode,'audit',info,'step change [kPa, mm]',delta,refinement)
    if mode=='flow':
        mass=0.
        def rate(t):
            return float(b.inputs[c,t]['feedwater_kg_s_plot'])-factor(c)*params[1]*o.measured(c,t)[1]
        for a,t in zip(o.GRID[2:],o.GRID[3:]):
            mass+=(t-a)*(rate(a)+rate(t))*.5
            if abs(mass-y[t][4])>1.e-4:
                raise ValueError('mass integral disagrees with PTS')
        print('Final net inflow (kg)',round(mass,3))


def steady_and_step():
    """Independent, synthetic checks near the pressure in Fig. 5 of the paper.

    Define a steady heat input through the driver prehistory. No field data.
    A step with 10 kg/s extra steam must first raise, then lower, the level.
    """
    for extra in (0,10):
        lines=['8500000 8500000 8500000','65 0 40 0']
        lines.extend(f'{t} 5 {50+(extra if t>90 else 0)} 50' for t in b.times)
        args=['195','1','0','1','0','flow','.50','0',*map(str,(*DYNAMIC[:5],240.,57.2,2))]
        run=subprocess.run([str(o.WORK/'pts-p16.exe'),*args],input='\n'.join(lines)+'\n',
            text=True,stdout=subprocess.PIPE,check=True,cwd=o.WORK,
            env=dict(os.environ,PATH=str(b.BUILD)+';'+os.environ['PATH']))
        r=[list(map(float,line.split())) for line in run.stdout.splitlines()]
        points={int(t):(p/1000.,lvl) for t,p,q,w,lvl,dm in r[1:-1]}
        if extra==0:
            if any(abs(p-8500)>1.e-5 or abs(l)>1.e-5 for p,l in points.values()):
                raise ValueError('stationary state drift')
        else:
            if not (points[150][0]<8500 and points[150][1]>0 and points[270][1]<0):
                raise ValueError('unexpected shrink and swell response')
            print('Synthetic +10 kg/s test at +30 s and +150 s (kPa, mm)',points[150],points[270])


def study(checks=False):
    stream=io.StringIO()
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(['trial','time_s','field_kPa','field_mm']+
               [name+'_'+unit for name in ('base','unfitted','flow','valve') for unit in ('kPa','mm')]+
               ['same_inputs_Bt4_mm','flow_net_kg'])
    print('First / second pulse RMSE pairs in kPa, mm')
    for c in 'EJ':
        params=fit(c)
        print(c,'heat, steam gains',params,'effective steam coefficient',factor(c)*.231*params[1])
        base,_=simulate(c,ORIGINAL)
        pure,_=simulate(c,(38.,*DYNAMIC[1:]))
        nofit,_=simulate(c)
        # Exactly the old aggregate volume and heat store in this control.
        if max(abs(pure[t][0]-base[t][0]) for t in base)>1.e-4:
            raise ValueError('passive partition changed the pressure')
        report(c,'Bt4',base)
        report(c,'partition only',pure)
        report(c,'unfitted',nofit)
        calculation={}
        for mode in ('flow','valve'):
            old=base if mode=='flow' else simulate(c,ORIGINAL,mode=mode)[0]
            y,info=simulate(c,DYNAMIC,params,mode)
            matched=original_level(y)
            if mode=='valve':
                report(c,'Bt4 valve',old)
                report(c,'unfitted valve',simulate(c,mode='valve')[0])
            report(c,mode+' fitted',y)
            report(c,mode+' matched Bt4',matched)
            check_run(c,mode,params,y,info)
            calculation[mode]=y
            # Table 1. Steam is an input in the flow case and an output in the valve case.
            errors=o.metrics(c,y,b.later,mode,factor(c)*params[1])
            digits={'steam_kg_s':2,'pressure_kPa':1,'level_mm':1,'power_MW':2}
            print('Table 1',o.measured(c,90)[2],'MW',mode,
                  ' '.join(f"{k}={errors[k]['rmse']:.{n}f}" for k,n in digits.items() if k in errors))
            if mode=='flow':
                for label,series in [('field',{t:o.measured(c,t) for t in o.GRID[2:]}),
                                     ('Bt4',old),('unfitted',nofit),('matched',matched),('dynamic',y)]:
                    print(label,'level changes (mm)',[round(v,2) for v in swings(series)])
            print(c,mode,'690-s bias (mm), final net inflow (kg), power RMSE (MW)',
                  round(y[690][3]-o.measured(c,690)[3],3),round(y[1080][4],3),
                  round(b.rms([y[t][2]-o.measured(c,t)[2] for t in b.later]),3))
        y=calculation['flow']
        matched=original_level(y)
        for t in y:
            field=o.measured(c,t) if t in o.GRID else [None]*4
            line=[row[j] for row in (field,base[t],nofit[t],y[t],calculation['valve'][t]) for j in (0,3)]
            w.writerow([c,t]+['' if v is None else f'{v:.4f}' for v in line+[matched[t][3],y[t][4]]])
        if checks:
            for label,geom,par,opts in [
                    ('stationary start',(*DYNAMIC[:-1],0),UNIT,{}),
                    ('nominal metal',DYNAMIC,UNIT,dict(cap=195.,ua=0.)),
                    ('heat gain only',DYNAMIC,(params[0],1.),{}),
                    ('steam gain only',DYNAMIC,(1.,params[1]),{}),
                    ('Bt4 refitted',ORIGINAL,fit(c,ORIGINAL),{}),
                    ('low level weight',DYNAMIC,fit(c,weight=2.5),{}),
                    ('high level weight',DYNAMIC,fit(c,weight=10.),{}),
                    ('pressure correction',DYNAMIC,fit(c,ks=4.8),dict(ks=4.8))]:
                report(c,label,simulate(c,geom,par,**opts)[0])
    if checks:
        for ks in (0.,4.8):
            z=free_thermal(ks)
            print('Exploratory heat fit',ks,z)
            for j,c in enumerate('EJ'):
                report(c,'free thermal',simulate(c,DYNAMIC,(z[2+j],z[4+j]),cap=z[0],ua=z[1],ks=ks)[0])
    return stream.getvalue()


if __name__=='__main__':
    if set(sys.argv[1:])-{'--checks'}:
        raise SystemExit('Usage: drum_dynamics.py [--checks]')
    steady_and_step()
    content=study('--checks' in sys.argv).encode('ascii')
    if hashlib.sha256(content).hexdigest()!='efd33eeb98ad6ee128fcbab47cee367c8c0d89ea2e06b8fd39186b670c6a787d':
        raise ValueError('P16 time series differ from the paper at the stored precision')
    dst=b.ROOT/'out/development/p16/results/p16_dynamics.csv'
    dst.parent.mkdir(parents=True,exist_ok=True)
    dst.write_bytes(content)
    print('P16 dynamic cases verified.')
