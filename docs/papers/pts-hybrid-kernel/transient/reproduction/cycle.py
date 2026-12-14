"""Replay the closed-loop PTS steam cycle. No reference measurements are used.
Run from the repository root with the project Python and existing Windows binaries.
Default checks the retained tables. --run writes only into the dedicated test root.
"""
import csv, hashlib, json, math, sys
from pathlib import Path
from contextlib import closing

HERE=Path(__file__).resolve().parent
PAPER=HERE.parent
sys.path.insert(0,str(PAPER.parent/'reproduction'))
from interaction import ROOT, BUILD, CLI, SIGNAL, exe, load, write, check, configuration, Host
SRC=ROOT/'tests/models/M4-SYS01'
OUT=ROOT/'out/development/pts-system-study-20261214/results'
PKG=OUT/'start.simpkg'
REPORT=OUT/'summary'
H=.020
DURATION=3000
TIMES=(2010,2310)
TARGETS=(63662*.90,63662.)
SHAFT='turbine_generator_shaft'
TURB='condensing_turbine_stage_group'
OUTPUTS={
    'speed':(SHAFT,'driver_speed_rad_s'),
    'opening':('main_steam_regulating_valve','opening'),
    'flow':(TURB,'mass_flow_kg_s'),
    'header':('main_steam_header','pressure_pa'),
    'chest':('turbine_steam_chest','pressure_pa'),
    'alpha':('turbine_steam_chest','void_fraction'),
    'generator':(SHAFT,'load_speed_rad_s'),
    'torque':(TURB,'transmitted_torque_nm')}
FIELDS=list(OUTPUTS)[:6]
FACTORS=(30/math.pi,1,1,.001,.001,1)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()

def initialize():
    OUT.mkdir(exist_ok=True,parents=True)
    raw=OUT/'raw.simpkg'
    exe('compile',SRC/'model.yaml','--initial',SRC/'initial-condition.sinic','--output',raw)
    exe('initialize',raw,'--solver',SRC/'solver-initialize.yaml','--scenario',SRC/'scenario-initialize.yaml','--output',PKG)
    exe('inspect',PKG,'--output',OUT/'inspect.json')
    check(load(OUT/'inspect.json')['equation_system']['equation_count']==111,'plant changed')
    s=load(SRC/'scenario-runtime.yaml')
    cmd=next(i for i in s['inputs'] if i['id']=='generator_load')
    check(not s['events'] and len(s['controllers'])==3 and
          all(c['period_s']==H for c in s['controllers']),'control configuration')
    check(cmd['initial_value']==TARGETS[1] and
          cmd['maximum_rise_rate_per_s']==cmd['maximum_fall_rate_per_s']==6000,'torque limits')
    write(OUT/'limited.yaml',s)
    for k in ('maximum_rise_rate_per_s','maximum_fall_rate_per_s'):del cmd[k]
    write(OUT/'unlimited.yaml',s)
    for n in (1,2,4):
        write(OUT/f'grid-{n}.yaml',dict(load(SRC/'solver-rt.yaml'),allowed_substeps=[n]))

def cli(n,kind,limited=True,every=10):
    s=load(OUT/('limited.yaml' if limited else 'unlimited.yaml'))
    check(s['events']==[],'unintended events')
    if kind!='base':
        for j,(k,v) in enumerate(zip(TIMES,TARGETS),1):
            if kind=='early':k-=1
            s['events'].append(dict(priority=0,stable_id=f'edge-{j}',event_time_s=k/50,
                                    input_id='generator_load',value=v,sequence=j))
    name=('slew' if limited else 'free')+f'-{kind}-{n}'
    scene=OUT/(name+'.yaml')
    write(scene,s)
    f=OUT/(name+'.csv')
    status=OUT/(name+'.status.json')
    exe('run',PKG,'--solver',OUT/f'grid-{n}.yaml','--scenario',scene,'--cycles',DURATION,
        '--trajectory-sample-every-cycles',every,'--offline-ignore-deadline','--run-mode','fast',
        '--output',f,'--status-report-json',status)
    state=load(status)
    check(state['committed_cycle']==DURATION and not state['approximate_step_count'],name)
    rows={}
    with f.open(encoding='utf-8-sig',newline='') as fp:
        for r in csv.DictReader(fp):
            k=round(float(r['time_s'])/H)
            check(not k or int(r['substeps'])==n,'unexpected substep count')
            check(all(float(r[SHAFT+'.'+t+'_brake_reaction_torque_nm'])==0
                      for t in ('driver','load')),'brakes')
            rows[k]={i:float(r[o+'.'+m]) for i,(o,m) in OUTPUTS.items()}
    check(list(rows)==list(range(0,DURATION+1,every)),name)
    del rows[0]
    return rows

def external(n,limited=True,m=10):
    cfg=configuration(OUT,water=True)
    cfg.update(model_package=str(PKG),solver=str(OUT/f'grid-{n}.yaml'),
               scenario=str(OUT/('limited.yaml' if limited else 'unlimited.yaml')))
    cfg['time']['communication_step_s']=m/50
    cfg['inputs']=[dict(id='load',control_id=f'device:{SHAFT}.load_torque_nm',source='external')]
    cfg['outputs']=[]
    for key,(obj,prop) in OUTPUTS.items():
        is_pipe=key in ('header','chest','alpha')
        cfg['outputs'].append({'id':key,'pipe_segment_id' if is_pipe else 'device_id':obj,
                               'measurement_id':'vapor_volume_fraction' if key=='alpha' else prop})
    with closing(Host(OUT,f'host-{n}-{limited}-{m}',cfg)) as host:
        check(host.ready.get('event')=='ready',str(host.ready)[:200])
        data={}
        for k in range(0,DURATION,m):
            if k in TIMES:
                j=TIMES.index(k)
                q=host.request('set_inputs',expected_cycle=k,sequence=j+1,values={'load':TARGETS[j]})
                check(q['ok'],q)
            f=host.request('step',expected_cycle=k)
            check(f['ok'] and f['result']['status']=='ready' and f['result']['cycle']==k+m,str(f)[:200])
            data[k+m]=f['result']['values']
    return data

def delta(a,b,keys=FIELDS):
    check(set(b)<=set(a),'different clocks')
    return {s:max(abs(a[t][s]-b[t][s])*factor for t in b)
            for s,factor in zip(keys,FACTORS)}

def torque(rows,external):
    # Infer the generator torque from the sum of the two angular momentum equations.
    errors=[]
    first=[]
    for t in range(2,DURATION+1):
        z=rows[t]
        target=TARGETS[1]
        for j,k in enumerate(TIMES):
            steps=max(0,t-k-(0 if external else 1))
            target+=(-1 if j==0 else 1)*min(steps*120.,TARGETS[1]-TARGETS[0])
        estimate=z['torque']-sum(J*(z[key]-rows[t-1][key])/H
            for J,key in [(600.,'speed'),(1000.,'generator')])
        errors.append(abs(estimate-target))
        if t in (2011,2012,2311,2312):first.append(round(estimate,5))
    return {'estimated_Nm':first,'max_error_Nm':max(errors)}

def csv_out(name,rows):
    with (REPORT/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def run():
    initialize()
    REPORT.mkdir(parents=True,exist_ok=True)
    base=cli(1,'base')
    cli1=cli(1,'same',every=1)
    h1=external(1,m=1)
    audit={'same_stamp_cli':torque(cli1,False),'external':torque(h1,True)}
    print(audit,flush=True)
    results=[]
    hosts={}
    for n,limited in [(1,True),(2,True),(4,True),(1,False)]:
        ext=external(n,limited)
        if n==1 and limited:
            check(all(h1[t]==z for t,z in ext.items()),'host interval mismatch')
            c={t:cli1[t] for t in ext}
        else:c=cli(n,'same',limited)
        match=cli(n,'early') if limited else c
        check(all(match[t]==z for t,z in ext.items()),'matched replay mismatch')
        d=delta(c,ext)
        d['tmax_chest_s']=max(ext,key=lambda t:abs(c[t]['chest']-ext[t]['chest']))/50 if d['chest'] else ''
        print('limited' if limited else 'free',n,d,flush=True)
        results.append(dict(n=n,limit_Nm_s=6000 if limited else 'none',**d))
        if limited: hosts[n]=ext
    csv_out('differences',results)
    audit['grids']={f'{a}-{b}':delta(hosts[a],hosts[b]) for a,b in [(1,2),(2,4),(1,4)]}
    audit['samples']=len(hosts[1])
    audit['edges']={}
    for name,rows in [('external',h1),('same_stamp_cli',cli1)]:
        wet=[t for t in rows if t>=2000 and rows[t]['alpha']<1]
        audit['edges'][name]=[t/50 for t in rows if t>2000 and
                             (rows[t]['alpha']<1)!=(rows[t-1]['alpha']<1)]
        audit['edges'][name+'_max_liquid']=max(1-rows[t]['alpha'] for t in wet)
    print('grids and switching',audit,flush=True)
    z=hosts[1]
    samples=[dict(time_s=t/50,rpm=z[t]['speed']*30/math.pi,
                 valve=z[t]['opening'],flow_kg_s=z[t]['flow'],header_kPa=z[t]['header']/1000,
                 chest_kPa=z[t]['chest']/1000,liquid=1-z[t]['alpha'],
                 base_rpm=base[t]['speed']*30/math.pi,base_flow_kg_s=base[t]['flow'],
                 base_header_kPa=base[t]['header']/1000,base_chest_kPa=base[t]['chest']/1000,
                 same_stamp_minus_host_kPa=(cli1[t]['chest']-z[t]['chest'])/1000,
                 n2_minus_host_kPa=(hosts[2][t]['chest']-z[t]['chest'])/1000)
                 for t in z if t>=2000]
    csv_out('cycle',[{k:format(v,'.10g') for k,v in r.items()} for r in samples])
    import order
    order.build()
    audit['projection']=order.probe()
    archive(audit)

def archive(audit):
    refs=[
          HERE/'cycle.py',HERE/'order.py',PAPER.parent/'reproduction/interaction.py',
          PAPER.parent/'reproduction/study.py',ROOT/'tests/tools/verify_signal_module.py']
    refs.extend(SRC/f for f in ['model.yaml','initial-condition.sinic','scenario-runtime.yaml',
                               'solver-rt.yaml','solver-initialize.yaml','scenario-initialize.yaml'])
    refs.extend(ROOT/'src'/f for f in ['application/signal_module.cpp','runtime/runtime_program.cpp',
                'devices/double_inertia_shaft.cpp','solver/five_equation_network.cpp'])
    audit['files']={f.relative_to(ROOT).as_posix():sha(f) for f in refs}
    audit['tables']={name:sha(REPORT/name) for name in ('cycle.csv','differences.csv')}
    write(REPORT/'audit.json',audit)

def verify(d):
    z=load(d/'audit.json')
    for f,digest in z['tables'].items():check(sha(d/f)==digest,f)
    if '--files' in sys.argv:
        for f,digest in z['files'].items():check(sha(ROOT/f)==digest,f)
        print('Fingerprints matched:',len(z['files']))
    def table(f):
        with (d/f).open(encoding='utf8') as fp:return list(csv.DictReader(fp))
    data=[{k:float(v) for k,v in row.items()} for row in table('cycle.csv')]
    check([r['time_s'] for r in data]==[i/5 for i in range(200,301)],'plot grid')
    for key,pick,loc,value in [('rpm',max,42.6,3045.29),('rpm',min,48.6,2964.45),
                               ('valve',min,43.8,.6534),('flow_kg_s',min,44.2,22.825),
                               ('header_kPa',max,44.,6795.68),('chest_kPa',min,44.2,5427.68),
                               ('same_stamp_minus_host_kPa',max,42.8,9.441),
                               ('same_stamp_minus_host_kPa',min,47.8,-7.331)]:
        r=pick(data,key=lambda r:r[key])
        check(r['time_s']==loc and abs(r[key]-value)<.0051,key)
    check(max(abs(r['base_rpm']-3000) for r in data)<.007,'base speed')
    check(abs(max(r['base_chest_kPa']-r['chest_kPa'] for r in data)-961.859)<.001,'pressure change')
    check(max(abs(r['n2_minus_host_kPa']) for r in data)<4.131,'subdivision')
    for row,p in zip(table('differences.csv'),(9.441,9.469,9.484,0),strict=True):
        check(round(float(row['chest']),3)==p and (not p or row['tmax_chest_s']=='42.8'),'same stamps')
    check(z['samples']==300 and z['edges']['external']==[41.72,54.5]
          and z['edges']['same_stamp_cli']==[41.74,54.52],'phase observations')
    for key,first in [('same_stamp_cli',[63662,63542,57295.8,57415.8]),
                      ('external',[63542,63422,57415.8,57535.8])]:
        check(z[key]['estimated_Nm']==first and z[key]['max_error_Nm']<3.e-9,'torque audit')
    check([(p['time_s'],round(p['post_p_Pa']-p['p_Pa'],2)) for p in z['projection']]
          ==[(41.72,139.30),(54.5,-15.14)],'phase projection')
    print('Steam cycle, load history, timing and phase comparisons checked')

if __name__=='__main__':
    if '--run' in sys.argv:
        run()
        verify(REPORT)
        z=load(REPORT/'audit.json')
        previous=load(PAPER/'data/audit.json')
        check(all(z[k]==previous[k] for k in z if k!='files'),'new results differ from archive')
        print('Replay matches both tables and event summaries')
    else:verify(PAPER/'data')
