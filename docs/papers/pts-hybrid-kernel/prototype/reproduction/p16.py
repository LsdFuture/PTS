"""Load digitized inputs prepared by field/prepare.py."""
import csv, math
from pathlib import Path

HERE=Path(__file__).resolve().parent
PAPER=HERE.parent
ROOT=PAPER.parents[3]
BUILD=ROOT/'build/dev-windows-msvc'
FIELD=ROOT/'out/development/p16/inputs'
if not (FIELD/'outputs.csv').exists():
    raise SystemExit('Prepare the two source reports first. See the P16 section of README.md.')

UNIT=98066.5
def rows(name):
    with (FIELD/name).open(encoding='utf-8-sig') as f:
        return {(r['trial'],int(r['time_s'])):r for r in csv.DictReader(f)}

obs=rows('p16.csv')
inputs=rows('p16_inputs.csv')
assert set(obs)==set(inputs)
times=[t for t in range(30,691,30) if t not in (120,420)]
score=times[3:]
assert set(obs)=={(c,t) for c in 'EJ' for t in times}

later=[t for t in range(750,1081,30) if t!=900]
tail=rows('continuation.csv')
assert set(tail)=={(c,t) for c in 'EJ' for t in later}
obs.update(tail)
inputs.update(tail)

def pressure(c,t):
    return float(obs[c,t]['drum_kgf_cm2'])*UNIT

def rms(v):
    return math.sqrt(sum(x*x for x in v)/len(v))
