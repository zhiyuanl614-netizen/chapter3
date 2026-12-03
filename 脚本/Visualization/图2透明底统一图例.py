#!/usr/bin/env python3
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import numpy as np, math
R=Path(__file__).resolve().parents[2]; source=R/'图片/Figure2_network_topology_comparison.png'; target=R/'图片/Figure2_协调配色_透明底统一图例.png'
if not source.exists():
 import subprocess, sys
 subprocess.run([sys.executable, str(R/'脚本/Visualization/Figure2.py')], check=True)
im=Image.open(source).convert('RGB'); w,h=im.size; assert (w,h)==(4586,2680)
s=w/1568; a=np.asarray(im).astype(float); lum=np.mean(a,axis=2); alpha=np.uint8(np.clip((255-lum)*1.28,0,255)); rgb=np.full((h,w,4),0,dtype=np.uint8);rgb[:,:,:3]=[55,81,99];rgb[:,:,3]=alpha
art=Image.fromarray(rgb,'RGBA'); d=ImageDraw.Draw(art)
def erase(box):d.rectangle(tuple(round(n*s) for n in box),fill=(0,0,0,0))
# Source panel borders and duplicated within-panel legends, not the actual network.
for b in [(19,43,678,46),(19,896,678,901),(19,43,22,901),(675,43,679,901),(710,43,1549,46),(710,896,1549,901),(710,43,714,901),(1545,43,1549,901), (423,856,655,894),(1292,856,1528,894)]:erase(b)
# Keep only artwork above the legends, then add one shared external legend.
art=art.crop((0,0,w,round(881*s))); extra=round(95*s);out=Image.new('RGBA',(w,art.height+extra),(0,0,0,0));out.alpha_composite(art);d=ImageDraw.Draw(out)
def circle(cx,cy,r,fill=None,outline=None,width=1):d.ellipse((int((cx-r)*s),int((cy-r)*s),int((cx+r)*s),int((cy+r)*s)),fill=fill,outline=outline,width=round(width*s))
red='#BF6544';ink='#375163'
for x,y in [(207,850),(1138,615)]:
 circle(x,y,19,outline=red,width=2.7)
 for start in range(0,360,45):d.arc(tuple(int(v*s) for v in (x-23,y-23,x+23,y+23)),start,start+25,fill='#6A6D6D',width=max(2,round(s)))
font=ImageFont.truetype(str(Path.home()/'.fonts/Times.TTF'),round(22*s)); small=ImageFont.truetype(str(Path.home()/'.fonts/Times.TTF'),round(19*s))
def txt(x,y,text,f=font):d.text((int(x*s),int(y*s)),text,font=f,fill=ink,anchor='lm')
y=928
# Generator example pair: circle w sine wave and star.
circle(115,y,9,outline=ink,width=1);txt(110,y-1,'~',small)
x=151; pts=[(int((x+math.cos(-math.pi/2+j*math.pi/5)*(11 if j%2==0 else 5))*s),int((y+math.sin(-math.pi/2+j*math.pi/5)*(11 if j%2==0 else 5))*s)) for j in range(10)];d.polygon(pts,fill=ink);txt(171,y,'Generator (a / b)')
# Bus symbol examples in both panels
d.line((int(455*s),int(y*s),int(483*s),int(y*s)),fill=ink,width=round(2*s));circle(505,y,5,fill=ink);txt(522,y,'Bus (a / b)')
circle(770,y,12,outline=red,width=2)
for start in range(0,360,45):d.arc(tuple(int(v*s) for v in (755,y-15,785,y+15)),start,start+25,fill='#6A6D6D',width=max(2,round(s)))
txt(794,y,'Water-constrained generator')
out.save(target,dpi=(300,300),optimize=True);print(target,out.size)
