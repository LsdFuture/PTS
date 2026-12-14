"""Optional comparison for the position of the phase projection only."""
from cycle import OUT,ROOT,BUILD,PKG,DURATION,TURB,SHAFT,check,csv
import subprocess, sys
from pathlib import Path
from study import WRAPPER
from interaction import property_environment
def generate(destination):
    # Relocate the map and its property refresh after confirmation and the two
    # property copies. No equation, threshold, tolerance, or public file is edited.
    original=(ROOT/'src/solver/five_equation_network.cpp').read_text(encoding='utf8')
    begin=original.index('            // A phase projection preserves total M/U')
    end=original.index('            success = advance_substep(',begin)
    new=original.index('\n',original.index('std::ranges::copy(liquid_properties_, reference_liquid_properties_.begin());',
        original.index('update_phase_transition_candidates(substep_previous_);',end)))+1
    block=original[original.index('            bool phase_changed = false;',begin):end]
    check('apply_pending_phase_transitions(' in block and 'property_batch_->evaluate(' in block,'Unexpected kernel revision')
    other=original[:begin]+original[end:new]+block+original[new:]
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(other, encoding='utf8')

def build():
    subprocess.run([str(WRAPPER), 'pts-order-cli'],cwd=ROOT,check=True)

def probe():
    # Compare the same rate-limited internal events at identical stamps.
    path=OUT/'post.csv'
    env=property_environment()
    env['PATH']=str(BUILD)+';'+env['PATH']
    cmd=[BUILD/'pts-order-cli.exe','model','run',PKG,'--solver',OUT/'grid-1.yaml','--scenario',OUT/'slew-same-1.yaml',
          '--cycles',str(DURATION),'--trajectory-sample-every-cycles','1','--offline-ignore-deadline',
          '--run-mode','fast','--output',path,'--status-report-json',OUT/'post.status.json']
    run=subprocess.run(cmd,cwd=ROOT,env=env,capture_output=True,encoding='utf8',errors='replace',timeout=150)
    check(run.returncode==0,str(run.returncode)+run.stdout[-590:]+run.stderr[-580:])
    def read(p):
        with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
    a=read(OUT/'slew-same-1.csv')
    b=read(path)
    check(len(a)==len(b)==3001,'incomplete')
    state=list(a[0])[1:112]
    check(list(a[0])[112]=='newton_iterations' and list(a[0])==list(b[0]),'trajectory schema')
    changes=[]
    for i,(x,y) in enumerate(zip(a,b)):
        check(x['time_s']==y['time_s'] and int(x['substeps'])==int(y['substeps']),'cycle mismatch')
        keys=[k for k in state if x[k]!=y[k]]
        if not keys:continue
        check(len(keys)==4 and all(k.startswith('turbine_steam_chest.') for k in keys),
              str(keys))
        key='turbine_steam_chest.'
        changes.append(dict(time_s=i/50,p_Pa=float(x[key+'pressure_pa']),
                            post_p_Pa=float(y[key+'pressure_pa']),
                            alpha=float(x[key+'void_fraction']),
                            post_alpha=float(y[key+'void_fraction'])))
    print('Phase projection. Changed cycles:',changes)
    return changes
if __name__=='__main__':
    if len(sys.argv)!=3 or sys.argv[1]!='--generate':
        raise SystemExit('Use cycle.py --run for the projection comparison.')
    generate(Path(sys.argv[2]))
