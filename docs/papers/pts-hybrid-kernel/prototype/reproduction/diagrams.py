"""Draw the seven manuscript figures. Use --steam for only the closed-loop study."""
import sys
from pathlib import Path
paper=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(paper.parent/'transient/reproduction'))
import plots as p
from figures import begin,txt,vertical,axes,step,line,path,arrow,rect,blue,black
g=p.g
grey='#888888'

def framework():
    begin('architecture',247)
    step(79,229,143,'Components and ports','Initial conditions')
    step(249,229,132,'Compile network','Initialize plant')
    step(419,229,144,'Plant package','Equations and state')
    arrow((150.5,229),(183,229))
    arrow((315,229),(347,229))
    line(419,213,419,198)
    line(123,198,419,198)
    for x in (123,377):
        arrow((x,198),(x,181))
    txt(250,201,'One initialized model',10.7,f='i')
    for j,x in enumerate((123,377)):
        rect(x-115,9,230,172,.75)
        txt(x,165,['(a)   Embedded control','(b)   External control'][j],12,f='i')
        step(x,128,158,*[('C++ governor','PTS command-line program'),
                          ('Python governor','Separate process')][j])
        step(x,45,196,'Implicit network and equipment solver',
             ['PTS command-line program','PTS signal process'][j])
        arrow((x-56,61),(x-56,112))
        arrow((x+56,112),(x+56,61))
        txt(x-61,87,'Speed',10.3,'r')
        txt(x+61,87,'Valve',10.3,'l')
        txt(x+61,75,'demand',10.3,'l')
        txt(x,91,['Internal','Signal'][j],10.3,f='i')
        txt(x,79,['variables','exchange'][j],10.3,f='i')
        txt(x,16,'Pressure and feedwater control in PTS',10.5)
    g.c.save()

def periods():
    begin('period',270)
    series=g.read('feedback')
    for i,(y,code,label,yrange,ticks) in enumerate([
       (147,'rpm','Speed difference (rpm)',(-1.9,1.9),[-1.5,-.75,0,.75,1.5]),
       (34,'chest_kPa','Pressure difference (kPa)',(-22,37),[-20,-10,0,10,20,30])]):
        X,Y=axes(57,y,431,99,(40,60),yrange,range(40,61,2),ticks,xnumbers=i==1)
        vertical(11,y+49.5,label,11)
        for t in (40.2,46.2):line(X(t),y+.3,X(t),y+98.7,grey,.68,(1.7,2))
        line(X(40),Y(0),X(60),Y(0),grey,.65)
        for ms,col,dash in [(100,black,(5,2.1)),(200,blue,())]:
            path([(X(r['time_s']),Y(r[f'd_{code}_{ms}ms'])) for r in series],col,1.34,dash)
        txt(479,y+83,['(a)','(b)'][i],11,'r',f='i')
        key='d_'+code+'_200ms'
        peak=max(series,key=lambda r:abs(r[key]))
        xx,yy=X(peak['time_s']),Y(peak[key])
        txt(xx+10 if i==0 else xx-7,yy-1.6,f"{peak[key]:.2f}".replace('-','−'),10.3,'l' if i==0 else 'r')
    line(64,258,90,258,black,1.3,(5,2.1));txt(97,254.6,'100 ms − 20 ms',10.8,'l')
    line(204,258,230,258,blue,1.4);txt(237,254.6,'200 ms − 20 ms',10.8,'l')
    line(350,258,376,258,grey,.75,(1.7,2));txt(383,254.6,'Load ramp starts',10.8,'l')
    txt(269,4,'Time (s)',11.5)
    g.c.save()

def circulation():
    import csv
    from outputs import measured
    with (paper.parents[3]/'out/development/p16/results/p16_dynamics.csv').open(encoding='ascii') as f:
        data=list(csv.DictReader(f))
    begin('circulation',305)
    series=[('flow',blue,(),'Prescribed steam flow',168),
            ('valve',g.red,(6,2.3),'Prescribed valve position',321)]
    g.mark(31,293,'o',black,2.18)
    txt(40,289.7,'Field measurements',10.9,'l')
    for key,col,dash,label,left in series:
        line(left,293,left+23,293,col,1.4,dash)
        txt(left+29,289.7,label,10.9,'l')
    limits=[(((12.5,13.7),[12.6,12.9,13.2,13.5]),((-95,225),[-50,0,50,100,150,200])),
            (((9.88,11.2),[10,10.3,10.6,10.9,11.2]),((-150,145),[-100,-50,0,50,100]))]
    for j,c in enumerate('EJ'):
        left=49+j*237
        rows=[r for r in data if r['trial']==c]
        initial_mw = measured(c, 90)[2]
        txt(left+102,267,f"({'ab'[j]})  Initial output {initial_mw:.1f} MW",12,f='i')
        for i,(unit,divisor,y,title) in enumerate([('kPa',1000,153,'Drum pressure (MPa)'),
                                                  ('mm',1,35,'Drum level (mm)')]):
            lim,ticks=limits[j][i]
            X,Y=axes(left,y,204,105,(60,1110),lim,range(120,1081,240),ticks,xnumbers=i==1)
            if j==0:vertical(10,y+52.5,title,11)
            line(X(720),y+.2,X(720),y+104.7,grey,.68,(1.6,1.9))
            if i:line(left+.2,Y(0),left+203.8,Y(0),'#c4c4c4',.55)
            for prefix,ink,dash,*_ in series+[('field',black,())]:
                pts=[]
                for r in rows:
                    col=prefix+'_'+unit
                    if not r[col] or (prefix=='field' and r['time_s']=='90'):continue
                    v=float(r[col])/divisor
                    assert lim[0]<v<lim[1]
                    pts.append((X(int(r['time_s'])),Y(v)))
                if prefix=='field':
                    assert len(pts)==29
                    for x0,y0 in pts:g.mark(x0,y0,'o',black,1.97)
                else:path(pts,ink,1.38 if prefix=='flow' else 1.2,dash)
        txt(left+102,5,'Time (s)',11.2)
    g.c.save()

def load_replay():
    r=g.read('cycle')
    pred=[]
    errors=[]
    for prev,point,nxt in zip(r,r[1:],r[2:]):
        t=point['time_s']
        value=-.020*(nxt['chest_kPa']-prev['chest_kPa'])/(nxt['time_s']-prev['time_s'])
        pred.append((t,value))
        errors.append((point['same_stamp_minus_host_kPa']-value)**2)
    rms=(sum(errors)/len(errors))**.5
    assert len(errors)==99 and round(rms,3)==.075
    assert (round(dict(pred)[42.8],2),round(dict(pred)[47.8],2))==(9.38,-7.19)
    print(f'First-order estimate verified over {len(errors)} interior points. RMS discrepancy {rms:.6f} kPa.')
    begin('differences',203)
    X,Y=axes(52,34,438,135,(40,60),(-9.3,11.8),range(40,61,2),[-8,-4,0,4,8])
    vertical(11,101,'Pressure difference (kPa)',11.4)
    line(X(40),Y(0),X(60),Y(0),grey,.65)
    for name,dash,col in [('n2_minus_host_kPa',(4,2.2),black),('same_stamp_minus_host_kPa',(),blue)]:
        path([(X(p['time_s']),Y(p[name])) for p in r],col,1.36,dash)
    for t,v in pred[1::3]:
        g.mark(X(t),Y(v),'o',black,2.02)
    line(47,188,70,188,blue,1.36)
    txt(77,184.4,'Schedule − host',10.7,'l')
    g.mark(193,188,'o',black,2.1)
    txt(202,184.4,'One-cycle estimate',10.7,'l')
    line(327,188,350,188,black,1.35,(4,2.2))
    txt(357,184.4,'Two substeps − one',10.7,'l')
    txt(X(42.8)+9,Y(9.441)-1,'+9.44',10.6,'l')
    txt(X(47.8)+9,Y(-7.331)-3,'−7.33',10.6,'l')
    txt(271,5,'Time (s)',11.3)
    g.c.save()

if __name__=='__main__':
    previous=g.read
    def data(k):
        g.paper=p.paper if k=='cycle' else paper
        try:return previous(k)
        finally:g.paper=paper
    g.read=p.read=data
    g.paper=paper
    if '--steam' not in sys.argv:
        circulation()
    framework()
    p.timing()
    p.plant()
    p.response()
    periods()
    load_replay()
