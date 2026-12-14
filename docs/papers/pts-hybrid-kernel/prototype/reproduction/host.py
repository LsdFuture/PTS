"""Check the same governor across embedded, native and FMI hosts.
Run in the PTS tree using the project Python. --run needs the Windows binaries.
The FMU contains PTS. This verifies interfaces, not plant fidelity.
"""
import csv, hashlib, json, math, sys, tempfile
from contextlib import closing
from pathlib import Path
import feedback as f
from feedback import ROOT, H, DURATION, OUTPUTS, check, load, write, sha
BASE=ROOT/'out/development/pts-evidence-20261214'
OUT=BASE/'results'
PAPER=Path(__file__).resolve().parents[1]
SIGNALS=list(OUTPUTS)
def embedded(p):
    scene,_=f.scenario(p,False)
    dest=OUT/f'embedded-{p}.csv'
    stat=OUT/f'embedded-{p}.json'
    # All cycles are required for the interface test and the inverse shaft balance.
    f.exe('run',f.PKG,'--solver',OUT/'fixed.yaml','--scenario',scene,'--cycles',DURATION,
        '--trajectory-sample-every-cycles',1,'--offline-ignore-deadline','--run-mode','fast',
        '--output',dest,'--status-report-json',stat)
    s=load(stat)
    check(s['committed_cycle']==DURATION and not s['approximate_step_count'],'incomplete')
    with dest.open(encoding='utf-8-sig',newline='') as h:
        data={round(float(r['time_s'])/H):{k:float(r[o+'.'+a]) for k,(o,a) in OUTPUTS.items()}
              for r in csv.DictReader(h) if int(r['substeps'])==1}
    check(list(data)==list(range(1,DURATION+1)),'embedded time axis')
    return data

def native(p,m):
    scene,par=f.scenario(p,True)
    data={}
    with closing(f.Host(OUT,f'native-{p}-{m}',f.config(scene,m))) as child:
        check(child.ready['event']=='ready','load')
        y=child.ready['frame']['values']
        gov=f.Governor(par,y['speed'])
        for k in range(0,DURATION,m):
            if k%p==0:
                u=gov.sample(y['speed'])
                check(child.request('set_inputs',expected_cycle=k,sequence=1+k//p,values={'valve':u})['ok'],'set')
            r=child.request('step',expected_cycle=k)['result']
            check(r['status']=='ready' and r['cycle']==k+m and r['applied_input_sequence']==1+k//p,'advance')
            y=r['values']
            data[k+m]=y
    return data

def fmu_step(box,p,lag):
    _,par=f.scenario(p,True)
    names=['output.'+i for i in SIGNALS]
    read=lambda:dict(zip(SIGNALS,box.get(*names),strict=True))
    y=read()
    controller=f.Governor(par,y['speed'])
    data={}
    max_demand_error=0.
    prev=None
    for k in range(DURATION):
        if k%p==0:
            u=controller.sample(y['speed'])
        # Synthetic one-cycle actuation delay for the remainder of the test.
        # The host still samples the current speed. The generator schedule is untouched.
        v=prev if lag and k>=f.TIMES[0] else u
        prev=u
        max_demand_error=max(max_demand_error,abs(v-u))
        box.slave.setReal([box.variables['input.valve']],[v])
        box.slave.doStep(k/50,H)
        y=read()
        data[k+1]=y
    audit=f.c.torque(data,True)
    check(audit['max_error_Nm']<3.e-9,'applied generator torque')
    return data,audit['max_error_Nm'],max_demand_error

def compare(a,b):
    check(set(a)<=set(b),'sample times')
    return {k:max(abs(a[i][k]-b[i][k]) for i in a)*unit for k,unit in zip(SIGNALS,f.FACTORS)}

def experiment():
    from verify_fmu import FMU, export, validate_fmu
    import fmpy
    # Work only within the dedicated calculation root. The FMU build is a
    # disposable export of existing binaries, never a change to the project model.
    f.OUT=OUT
    f.SUMMARY=OUT/'summary'
    f.PKG=OUT/'start.simpkg'
    f.setup()
    scene,_=f.scenario(1,True)
    conf=OUT/'fmi.json'
    write(conf,f.config(scene,1))
    results={'fmpy':fmpy.__version__,'tests':[]}
    with tempfile.TemporaryDirectory(dir=BASE,prefix='export-') as tmp:
        archive=export(conf,Path(tmp)/'steam.fmu')
        errors=validate_fmu(str(archive))
        check(not errors,errors)
        print('FMPy',fmpy.__version__,'FMU validation passed',flush=True)
        for p in (1,5,10):
            a=embedded(p)
            b=native(p,1)
            q=native(p,p) if p!=1 else b
            with closing(FMU(archive,Path(tmp)/f'p{p}',stop=60.)) as box:
                c,err,uerr=fmu_step(box,p,False)
            if p==1:ref=c
            row=dict(period_ms=20*p,cycles=len(a),equal_native20=(a==b),equal_fmi20=(a==c),
                     equal_exchange=all(q[i]==b[i] for i in q),exchange_points=len(q),
                     torque_residual_Nm=err,
                     peak_kPa_200ms=compare({i:c[i] for i in c if i%10==0},ref)['chest'],
                     peak_kPa_cycle=compare(c,ref)['chest'])
            check(uerr==0.,'controller')
            results['tests'].append(row)
            print(row,'max diff',compare(c,a),flush=True)
        with closing(FMU(archive,Path(tmp)/'delay',stop=60.)) as box:
            d,err,uerr=fmu_step(box,1,True)
        pos=max(d,key=lambda i:abs(d[i]['chest']-ref[i]['chest']))
        results['delay']=dict(first_different_end_s=min(i for i in d if d[i]!=ref[i])/50,
            max_demand_error=uerr,torque_residual_Nm=err,peak_time_s=pos/50,
            peak_cycle=compare(d,ref),peak_200ms=compare({i:d[i] for i in d if i%10==0},ref))
        print(results['delay'],flush=True)
    refs=[Path(__file__),PAPER/'data/tests.json',ROOT/'src/integration/fmi2_adapter.cpp',
          ROOT/'tests/tools/verify_fmu.py',ROOT/'tools/package_fmu.py',ROOT/'tools/package_signal_module.ps1']
    results['files']={i.relative_to(ROOT).as_posix():sha(i) for i in refs}
    write(OUT/'summary/host.json',results)
    return results

def verify(z):
    check([r['period_ms'] for r in z['tests']]==[20,100,200],'periods')
    for r in z['tests']:
        check(r['equal_native20'] and r['equal_fmi20'] and r['equal_exchange'],'host match')
        check(r['cycles']==3000 and r['exchange_points']==60000//r['period_ms'],'counts')
        check(r['torque_residual_Nm']<3.e-9,'load error')
    check(z['delay']['first_different_end_s']==40.22 and z['delay']['peak_cycle']['chest']>0,'lag')
    if '--files' in sys.argv:
        for key,v in z['files'].items():check(sha(ROOT/key)==v,key)
    print('Checked FMI and native controller tests and injected valve delay')

if __name__=='__main__':
    f.c.verify(f.PREV/'data')
    f.verify(PAPER/'data')
    old=load(PAPER/'data/host.json')
    verify(old)
    if '--run' in sys.argv:
        fresh=experiment()
        verify(fresh)
        check(all(fresh[k]==old[k] for k in ('tests','delay')),'different results')
        print('Reproduced all matched-host comparisons and delayed command test')
