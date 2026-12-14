"""Draw the paper's vector plots with the existing ReportLab primitives."""
import sys,json
from pathlib import Path
paper=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(paper.parent/'reproduction'))
import figures as g
from figures import (read,begin,txt,vertical,mark,axes,rect,step,line,path,arrow,
                     blue,black,white,grey,red,color)
g.paper=paper
thin='#777777'
def vessel(x,y,r):
    g.c.setStrokeColor(color(black))
    g.c.setLineWidth(1)
    g.c.setFillColor(color(white))
    g.c.circle(x,y,r,fill=1)
def plant():
    begin('plant',192)
    # Steam path and speed feedback
    rect(17,74,67,67)
    txt(50.5,111,'Steam',11);txt(50.5,97,'generator',11)
    arrow((84,123),(156,123),lw=1.2)
    path([(156,132),(185,114),(185,132),(156,114),(156,132)],lw=1.1)
    line(170.5,123,170.5,141)
    path([(162,141),(164,145),(170.5,147),(177,145),(179,141),(162,141)])
    txt(170,96,'Control valve',10.6)
    arrow((185,123),(252,123),lw=1.2)
    for x,name in [(112,'Header'),(216,'Chest')]:
        mark(x,123,'o',black,1.75,True)
        line(x,123,x,137)
        txt(x,142,name,11)
    path([(252,136),(310,150),(310,77),(252,93),(252,136)],lw=1.2)
    txt(281,111,'Turbine',11)
    line(310,115,435,115,black,1);line(310,111,435,111,black,1)
    vessel(349,113,15);vessel(430,113,20)
    txt(349,109,'T',12,f='i');txt(430,109,'G',12,f='i')
    txt(385,83,'Two-inertia shaft',10.8)
    arrow((430,164),(430,134),dash=(4,2))
    txt(429,172,'Load command',11)
    step(251,174,101,'Speed governor')
    arrow((349,128),(349,174),(302,174),dash=(4,2))
    arrow((200,174),(170.5,174),(170.5,147),dash=(4,2))
    txt(352,152,'Speed',10,'l',f='i')
    # Condensate return
    arrow((283,84),(283,55),lw=1.2)
    rect(238,17,90,38)
    txt(283,37,'Surface',11);txt(283,24,'condenser',11)
    arrow((238,36),(162,36),lw=1.2)
    vessel(146,36,15.5)
    path([(157,46),(131,36),(157,26)],lw=1.0)
    txt(146,8,'Feedwater pump',10.5)
    arrow((130,36),(49,36),(49,74),lw=1.2)
    txt(90,43,'Feedwater',10.4)
    arrow((74,74),(74,62),(211,62),(211,36),lw=.85)
    mark(211,36,'o',black,1.35,True)
    txt(145,69,'Blowdown return',10)
    arrow((370,21),(328,21),lw=.85)
    arrow((328,51),(370,51),lw=.85)
    txt(376,33,'Cooling water',10.5,'l')
    g.c.save()

def response():
    data=read('cycle')
    begin('response',386)
    v=[('Speed (rpm)','rpm',(2955,3055),[2960,3000,3040],1,'base_rpm'),
       ('Valve opening','valve',(.6,1.05),[.6,.7,.8,.9,1],1,None),
       ('Flow (kg/s)','flow_kg_s',(22,27.5),[22,24,26],1,'base_flow_kg_s'),
       ('Header (MPa)','header_kPa',(6.57,6.83),[6.6,6.7,6.8],.001,'base_header_kPa'),
       ('Chest (MPa)','chest_kPa',(5.25,6.65),[5.4,5.8,6.2,6.6],.001,'base_chest_kPa'),
       ('Liquid fraction (×10⁻⁴)','liquid',(-.3,5.5),[0,1,2,3,4,5],1e4,None)]
    for i,(title,key,lim,ticks,f,base) in enumerate(v):
        x=51+244*(i%2)
        y=255-110*(i//2)
        X,Y=axes(x,y,194,96,(40,60),lim,range(40,61,4),ticks,xnumbers=i>=4)
        vertical(x-(39 if i%2==0 else 32),y+48,title,10.7)
        if i>=4:txt(x+97,5,'Time (s)',11)
        for t in (40.2,46.2):line(X(t),y+.3,X(t),y+95.7,thin,.68,(1.7,2))
        if base:path([(X(r['time_s']),Y(r[base]*f)) for r in data],black,1.05,(5,2.8))
        path([(X(r['time_s']),Y(r[key]*f)) for r in data],blue,1.42)
        txt(x+179,y+80 if i not in (1,2,4) else y+9,'('+chr(97+i)+')',11,f='i')
    line(63,373,92,373,blue,1.42);txt(99,369.6,'Load change',11,'l')
    line(189,373,219,373,black,1.05,(5,2.8));txt(226,369.6,'Constant load',11,'l')
    line(327,373,353,373,thin,.8,(1.7,2));txt(360,369.6,'Command times',11,'l')
    g.c.save()

def timing():
    begin('timing',145)
    step(49,122,90,'Stage external','target')
    step(182,122,105,'Update pending','rate-limited inputs')
    step(319,122,101,'Read scheduled','events')
    step(455,122,84,'Update PI','controllers')
    arrow((94,122),(129,122))
    arrow((235,122),(268,122))
    arrow((370,122),(412,122))
    arrow((319,106),(319,83),(182,83),(182,106),dash=(4,2))
    txt(250,69,'New rate-limited target enters on the next cycle',10.3,f='i')
    arrow((455,106),(455,45))
    step(455,29,84,'Copy state','for trial')
    step(318,29,109,'Apply confirmed','phase changes')
    step(178,29,105,'Solve coupled','equations')
    step(49,29,90,'Commit at','cycle end')
    arrow((413,29),(373,29))
    arrow((263,29),(231,29))
    arrow((125,29),(94,29))
    arrow((178,45),(178,56),(318,56),(318,45))
    txt(247,46,'Next',9,f='i')
    txt(247,36,'substep',8.6,f='i')
    g.c.save()
