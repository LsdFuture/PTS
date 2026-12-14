"""Drawing helpers for the paper figures."""
from pathlib import Path
from math import cos, sin, atan2, pi
import csv
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor as color

paper=Path(__file__).resolve().parents[1]
for name,file in [('r','times'),('i','timesi'),('b','timesbd')]:
    fm.registerFont(TTFont(name,'C:/Windows/Fonts/'+file+'.ttf'))
black='#111111'; blue='#155895'; red='#AB3D12'; grey='#626262'; white='#FFFFFF'
def read(name):
    with (paper/'data'/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return [{k:float(v) if v and k!='failure' else v for k,v in r.items()} for r in csv.DictReader(f)]
FIGURES=paper.parents[2]/'out/development/figures'
def begin(name,h):
    FIGURES.mkdir(parents=True,exist_ok=True)
    global c,height
    height=h
    c=canvas.Canvas(str(FIGURES/(name+'.pdf')),pagesize=(500,h),invariant=1,
                    pageCompression=1,initialFontName='r')
    c.setAuthor('');c.setTitle(name.capitalize())
def txt(x,y,s,sz=11,align='c',f='r',ink=black):
    w=fm.stringWidth(s,f,sz)
    x-=w*{'c':.5,'l':0,'r':1}[align]
    assert x>=0 and x+w<=500.01 and y>=0 and y+sz*.68<height+.1,(s,x,y,x+w)
    c.setFillColor(color(ink));c.setFont(f,sz);c.drawString(x,y,s)
def vertical(x,y,s,sz=11):
    c.saveState();c.translate(x,y);c.rotate(90)
    c.setFillColor(color(black));c.setFont('r',sz)
    c.drawCentredString(0,0,s);c.restoreState()
def path(pts,col=black,lw=.85,dash=(),fill=None):
    p=c.beginPath();p.moveTo(*pts[0])
    for t in pts[1:]:p.lineTo(*t)
    if fill:
        p.close();c.setFillColor(color(fill))
    c.setDash(list(dash));c.setStrokeColor(color(col));c.setLineWidth(lw);c.setLineJoin(1)
    c.drawPath(p,stroke=1,fill=int(bool(fill)));c.setDash([])
def line(x,y,u,v,*args):
    path([(x,y),(u,v)],*args)
def arrow(*pts,col=black,lw=.85,dash=(),size=5):
    u,v=pts[-2];x,y=pts[-1];a=atan2(y-v,x-u)
    def tip(sign):
        return (x-size*cos(a+sign*.4),y-size*sin(a+sign*.4))
    path(pts[:-1]+((x-.5*cos(a),y-.5*sin(a)),),col,lw,dash)
    path([tip(-1),(x,y),tip(1)],col,.35,fill=col)
def rect(x,y,w,h,lw=.8):
    c.setLineWidth(lw);c.setStrokeColor(color(black));c.setFillColor(color(white))
    c.rect(x,y,w,h,stroke=1,fill=1)
def step(x,y,w,*strings):
    h=len(strings)*12+8
    rect(x-w/2,y-h/2,w,h)
    for j,t in enumerate(strings):txt(x,y-3.5+6*(len(strings)-1)-12*j,t,10.5)
def mark(x,y,shape='o',col=black,size=2.8,solid=False):
    fill=col if solid else white
    c.setFillColor(color(fill));c.setStrokeColor(color(col));c.setLineWidth(1.)
    if shape=='o':c.circle(x,y,size,fill=1,stroke=1)
    if shape=='s':c.rect(x-size,y-size,2*size,2*size,fill=1,stroke=1)
    if shape=='t':
        path([(x,y+1.22*size),(x-1.11*size,y-.92*size),(x+1.11*size,y-.92*size)],col,1,fill=fill)
    if shape in ('x','+'):
        if shape=='x':
            line(x-size,y-size,x+size,y+size,col,1);line(x-size,y+size,x+size,y-size,col,1)
        else:
            line(x-size,y,x+size,y,col,1);line(x,y-size,x,y+size,col,1)
def axes(x,y,w,h,xlim,ylim,xt,yt,xnumbers=True,ynumbers=True):
    X=lambda a:x+w*(a-xlim[0])/(xlim[1]-xlim[0])
    Y=lambda a:y+h*(a-ylim[0])/(ylim[1]-ylim[0])
    rect(x,y,w,h,.72)
    for t in xt:
        xx=X(t)
        for yy,s in [(y,1),(y+h,-1)]:line(xx,yy,xx,yy+s*3.5,black,.65)
        if xnumbers:txt(xx,y-12,str(t),10)
    for t in yt:
        yy=Y(t)
        for xx,s in [(x,1),(x+w,-1)]:line(xx,yy,xx+s*3.5,yy,black,.65)
        if ynumbers:txt(x-5,yy-3.3,str(t),10,'r')
    return X,Y
