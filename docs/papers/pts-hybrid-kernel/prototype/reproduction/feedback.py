"""Closed-loop controller relocation, PTS steam cycle. Run in the project tree.
Uses the previous cycle's protocol adapters, not an archived pressure trace as input.
"""
import csv, json, math, sys
from contextlib import closing
from pathlib import Path
HERE=Path(__file__).resolve().parent
PAPER=HERE.parent
PREV=PAPER.parent/'transient'
sys.path.insert(0,str(PREV/'reproduction'))
import cycle as c
from cycle import (ROOT, SRC, H, OUTPUTS, TIMES, TARGETS, DURATION, SHAFT, Host,
                   check, load, write, configuration, exe, sha)

OUT=ROOT/'out/development/pts-prototype-20261214/results'
SUMMARY=OUT/'summary'
PKG=OUT/'initial.simpkg'
SPEED=30/math.pi
GID='turbine_speed_governor'
VALVE=OUTPUTS['opening'][0]
KEYS=list(OUTPUTS)
FACTORS=(SPEED,1.,1.,.001,.001,1.,SPEED,1.)
PERIODS=(1,5,10)

def setup():
    SUMMARY.mkdir(parents=True,exist_ok=True)
    raw=OUT/'plant.simpkg'
    exe('compile',SRC/'model.yaml','--initial',SRC/'initial-condition.sinic','--output',raw)
    exe('initialize',raw,'--solver',SRC/'solver-initialize.yaml','--scenario',SRC/'scenario-initialize.yaml','--output',PKG)
    exe('inspect',PKG,'--output',OUT/'inspect.json')
    check(load(OUT/'inspect.json')['equation_system']['equation_count']==111,'plant dimension')
    write(OUT/'fixed.yaml',dict(load(SRC/'solver-rt.yaml'),allowed_substeps=[1]))

def scenario(m,outside):
    s=load(SRC/'scenario-runtime.yaml')
    check(not s['events'] and len(s['controllers'])==3,'runtime changed')
    for i,(k,v) in enumerate(zip(TIMES,TARGETS),1):
        # Both arrangements read the SAME internal schedule. Register one tick
        # ahead to match the applied load of the earlier external-target test.
        s['events'].append(dict(priority=0,stable_id='load-'+str(i),
              event_time_s=(k-1)/50,input_id='generator_load',value=v,sequence=i))
    gov=next(x for x in s['controllers'] if x['id']==GID)
    gov['period_s']=m/50
    if outside:
        s['controllers'].remove(gov)
        s['device_commands'].append(dict(device_id=VALVE,
            device_input='opening_command',input_id=gov['manual_output_input_id']))
    name=OUT/f"gov-{m}-{'out' if outside else 'in'}.yaml"
    write(name,s)
    return name,gov

class Governor:
    """Discrete PI computed by Python, without reading internal controller state."""
    def __init__(self,p,w):
        self.p=p
        self.dt=p['period_s']
        self.gain=-math.expm1(-self.dt/p['measurement_filter_time_constant_s'])
        self.setpoint=p['setpoint_program'][0]['value']
        self.filtered=w*SPEED
        self.integral=p['initial_integral']
        y=p['bias']+p['proportional_gain']*(self.setpoint-self.filtered)+self.integral
        self.output=min(p['output_maximum'],max(p['output_minimum'],y))
    def sample(self,w):
        p=self.p
        self.filtered+=self.gain*(w*SPEED-self.filtered)
        e=self.setpoint-self.filtered
        lo=max(p['output_minimum'],self.output-p['maximum_output_fall_per_s']*self.dt)
        hi=min(p['output_maximum'],self.output+p['maximum_output_rise_per_s']*self.dt)
        def bound(z):return min(max(z,p['integral_minimum']),p['integral_maximum'])
        def valve(z):return min(max(z,lo),hi)
        a=p['bias']+p['proportional_gain']*e
        b=bound(self.integral+p['integral_gain_per_s']*e*self.dt)
        u=a+b
        self.integral=bound(b+p['anti_windup_gain_per_s']*(valve(u)-u)*self.dt)
        self.output=valve(a+self.integral)
        return self.output

def config(path,m):
    cf=configuration(OUT,water=True)
    cf.update(model_package=str(PKG),solver=str(OUT/'fixed.yaml'),scenario=str(path))
    cf['time']['communication_step_s']=m/50
    cf['inputs']=[dict(id='valve',control_id=f'device:{VALVE}.opening_command',source='external')]
    cf['outputs']=[{'id':k,'pipe_segment_id' if k in ('alpha','header','chest') else 'device_id':obj,
                'measurement_id':'vapor_volume_fraction' if k=='alpha' else prop}
                for k,(obj,prop) in OUTPUTS.items()]
    return cf

def host(m):
    path,params=scenario(m,True)
    rows={}
    with closing(Host(OUT,'regulator-'+str(m),config(path,m))) as program:
        check(program.ready.get('event')=='ready',str(program.ready)[:500])
        x=program.ready['frame']['values']
        governor=Governor(params,x['speed'])
        for k in range(0,DURATION,m):
            y=governor.sample(x['speed'])
            seq=1+k//m
            q=program.request('set_inputs',expected_cycle=k,sequence=seq,values={'valve':y})
            check(q['ok'],q)
            r=program.request('step',expected_cycle=k)['result']
            check(r['status']=='ready' and r['cycle']==k+m and r['applied_input_sequence']==seq,
                  str(r)[:400])
            x=r['values']
            if (k+m)%10==0:rows[k+m]=x
    return rows

def internal(m):
    path,_=scenario(m,False)
    dest=OUT/f'embedded-{m}.csv'
    stat=OUT/f'embedded-{m}.status.json'
    exe('run',PKG,'--solver',OUT/'fixed.yaml','--scenario',path,'--cycles',DURATION,
        '--trajectory-sample-every-cycles',10,'--offline-ignore-deadline','--run-mode','fast',
        '--output',dest,'--status-report-json',stat)
    s=load(stat)
    check(s['committed_cycle']==DURATION and not s['approximate_step_count'],'incomplete')
    with dest.open(encoding='utf-8-sig',newline='') as f:
        rows={round(float(r['time_s'])/H):{k:float(r[o+'.'+p]) for k,(o,p) in OUTPUTS.items()}
              for r in csv.DictReader(f)}
    del rows[0]
    return rows

def diffs(a,b):
    check(list(a)==list(b)==list(range(10,DURATION+1,10)),'time labels')
    return {k:max(abs(a[t][k]-b[t][k])*v for t in a) for k,v in zip(KEYS,FACTORS)}

def retry(cap,allowed):
    """Every accepted cycle is needed to count retries near the phase change."""
    import subprocess
    from interaction import property_environment
    tag=f'cap-{cap}-'+''.join(map(str,allowed))
    cfg=OUT/(tag+'.yaml')
    write(cfg,dict(load(SRC/'solver-rt.yaml'),allowed_substeps=allowed,max_newton_iterations=cap))
    d,s=OUT/(tag+'.csv'),OUT/(tag+'.json')
    args=['run',PKG,'--solver',cfg,'--scenario',OUT/'gov-1-in.yaml','--cycles',DURATION,
          '--trajectory-sample-every-cycles',1,'--offline-ignore-deadline','--run-mode','fast',
          '--output',d,'--status-report-json',s]
    r=subprocess.run([str(c.CLI),'model',*map(str,args)],env=property_environment(),cwd=ROOT,
                     capture_output=True,encoding='utf8',errors='replace',timeout=150)
    z=load(s)
    check((r.returncode,z['status']) in [(0,'COMPLETED'),(2,'STOPPED_SOLVER_FAILURE')],r.stderr[-300:])
    passed=z['committed_cycle']
    check(z['approximate_step_count']==0 and (not r.returncode or 'Newton iteration limit' in z['detail']),tag)
    with d.open(encoding='utf-8-sig',newline='') as fp:
        rows=[q for q in csv.DictReader(fp) if int(q['substeps'])>0]
    check([round(float(q['time_s'])/H) for q in rows]==list(range(1,passed+1)),tag)
    split=[[i,int(q['substeps'])] for i,q in enumerate(rows,1) if int(q['substeps'])>1]
    info=dict(cap=cap,allowed=allowed,accepted=passed,splits=split,
              first_failure=z['attempted_cycle'] if r.returncode else None)
    print(info,flush=True)
    return info,rows

def rollback():
    # 200 ms request, all controls internal. The same run failed at cycle 2087
    # when called from the CLI with the four-iteration limit.
    p,_=scenario(1,False)
    cf=config(p,10)
    cf['inputs']=[dict(id='load',control_id=f'device:{SHAFT}.load_torque_nm',source='internal')]
    cf['solver']=str(OUT/'cap-4-124.yaml')
    with closing(Host(OUT,'rollback',cf)) as program:
        check(program.ready.get('event')=='ready','rollback initialisation')
        frame=program.ready['frame']
        for k in range(0,DURATION,10):
            r=program.request('step',expected_cycle=k)['result']
            if r['status']=='failed':
                check(r['interval_rolled_back'] and r['cycle']==frame['cycle']==k and
                      r['simulation_time_s']==frame['simulation_time_s'] and r['values']==frame['values']
                      and 'NONLINEAR_NOT_CONVERGED' in r['error'],'unexpected failure')
                return dict(begin=k/50,requested=(k+10)/50,returned=r['simulation_time_s'],
                            unchanged=len(r['values']))
            check(r['status']=='ready' and r['cycle']==k+10,'unexpected status')
            frame=r
    raise RuntimeError('expected solver rejection did not occur')

def retry_data(internal_ref):
    tests=[]
    for cap,allowed in [(3,[1,2,4]),(4,[1,2,4]),(5,[1]),(5,[1,2,4]),(10,[1,2,4])]:
        item,rows=retry(cap,allowed)
        tests.append(item)
        if cap==5 and len(allowed)>1:a=rows
        if cap==10:b=rows
    col='turbine_steam_chest.pressure_pa'
    dp=[float(x[col])-float(y[col]) for x,y in zip(a,b,strict=True)]
    check(len(dp)==DURATION and all(float(b[t-1][col])==z['chest'] for t,z in internal_ref.items()),
          'default trajectory mismatch')
    peak=max(range(len(dp)),key=lambda j:abs(dp[j]))
    return dict(cases=tests,rollback=rollback(),first_difference_s=(1+next(i for i,d in enumerate(dp) if d))/50,
        default_iterations_2087=int(b[2086]['newton_iterations']),
        peak_abs_Pa=abs(dp[peak]),peak_time_s=(peak+1)/50,
        first_liquid_s=(1+next(j for j,x in enumerate(b) if float(x['turbine_steam_chest.void_fraction'])<1))/50)

def run():
    setup()
    comparison=[]
    aux={}
    for m in PERIODS:
        a=internal(m)
        b=host(m)
        if m==1:
            ref=b
            embedded=a
        aux[m]=b
        key=max(b,key=lambda t:abs(b[t]['chest']-ref[t]['chest']))
        row=dict(period_ms=m*20,updates=DURATION//m,observations=len(a),
                 placement=diffs(a,b),period=diffs(b,ref),
                 pressure_at_load_kPa=(b[2010]['chest']-ref[2010]['chest'])/1000,
                 rpm_at_load=(b[2010]['speed']-ref[2010]['speed'])*SPEED,
                 peak_pressure_time_s=None if m==1 else key/50)
        comparison.append(row)
        print(row,flush=True)
    with (PREV/'data/cycle.csv').open(encoding='utf8') as fp:
        for q in csv.DictReader(fp):
            b=ref[round(float(q['time_s'])/H)]
            for val,name in [(b['speed']*SPEED,'rpm'),(b['opening'],'valve'),(b['flow'],'flow_kg_s'),
                             (b['header']/1000,'header_kPa'),(b['chest']/1000,'chest_kPa'),(1-b['alpha'],'liquid')]:
                check(float(format(val,'.10g'))==float(q[name]),'base case: '+name)
    rows=[]
    for t in ref:
        if t<2000:continue
        row={'time_s':t/50}
        for k,factor,title in [('speed',SPEED,'rpm'),('chest',.001,'chest_kPa')]:
            for m in PERIODS[1:]:
                row[f'd_{title}_{20*m}ms']=format((aux[m][t][k]-ref[t][k])*factor,'.10g')
        rows.append(row)
    with (SUMMARY/'feedback.csv').open('w',encoding='utf8',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    checks=retry_data(embedded)
    refs=[HERE/'feedback.py',PREV/'data/audit.json',ROOT/'src/runtime/runtime_program_compile.cpp',
          ROOT/'src/model/engineering_input.cpp']
    write(SUMMARY/'tests.json',dict(controller=comparison,retry=checks,table_sha256=sha(SUMMARY/'feedback.csv'),
         files={f.relative_to(ROOT).as_posix():sha(f) for f in refs}))
    print(checks['rollback'],checks['peak_abs_Pa'],flush=True)

def verify(folder):
    z=load(folder/'tests.json')
    check(sha(folder/'feedback.csv')==z['table_sha256'],'table')
    if '--files' in sys.argv:
        for f,h in z['files'].items():check(sha(ROOT/f)==h,f)
    check([x['period_ms'] for x in z['controller']]==[20,100,200],'periods')
    with (folder/'feedback.csv').open(encoding='utf8') as fp:
        rows=list(csv.DictReader(fp))
    check([float(q['time_s']) for q in rows]==[k/5 for k in range(200,301)],'feedback time grid')
    for x,r,p in zip(z['controller'],[0,.716,1.594],[0,14.260,30.733],strict=True):
        check(max(x['placement'].values())==0 and len(x['placement'])==8 and x['observations']==300,'placement')
        check(round(x['period']['chest'],3)==p and round(x['period']['speed'],3)==r,'sample period')
        if p:
            for key,target,t in [('rpm',r,44.),('chest_kPa',p,45.2)]:
                name=f"d_{key}_{x['period_ms']}ms"
                q=max(rows,key=lambda item:abs(float(item[name])))
                check(float(q['time_s'])==t and round(abs(float(q[name])),3)==target,'plot grid')
    v=z['retry']
    check([q['accepted'] for q in v['cases']]==[2085,2086,2086,3000,3000],'iteration limits')
    check([q['splits'] for q in v['cases']]==[[[1,2],[2,2]],[],[],[[2087,2]],[]],'splits')
    check(v['rollback']==dict(begin=41.6,requested=41.8,returned=41.6,unchanged=8),'rollback')
    check(v['first_liquid_s']==41.72 and v['default_iterations_2087']==6 and v['first_difference_s']==41.74
          and round(v['peak_abs_Pa'],2)==55.29 and v['peak_time_s']==41.98,'retry response')
    print('Checked controller replacement, sampling, retry and interval rejection')

if __name__=='__main__':
    c.verify(PREV/'data')
    if '--run' in sys.argv:
        run()
        verify(SUMMARY)
        check(load(SUMMARY/'tests.json')==load(PAPER/'data/tests.json'),'new numerical summaries or files differ')
        print('Reproduced both controller and retry comparisons')
    else:verify(PAPER/'data')
