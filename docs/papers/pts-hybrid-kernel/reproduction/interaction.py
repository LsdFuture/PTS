"""Run sim-cli and the native controller using the same build."""
import subprocess, sys
from study import ROOT, BUILD, CLI, SIGNAL, check
sys.path.insert(0, str(ROOT/'tests/tools'))
from verify_signal_module import configuration, Host, property_environment, load, write

def exe(*args):
    p=subprocess.run([str(CLI),'model',*map(str,args)],cwd=ROOT,env=property_environment(),
                     capture_output=True,encoding='utf8',errors='replace',timeout=120)
    check(p.returncode==0,p.stdout[-1200:]+p.stderr[-1600:])
    return p.stdout
