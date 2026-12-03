#!/usr/bin/env python3
"""Restyle the existing source artwork without changing topology or case data."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; src=ROOT/'图片/Figure2_network_topology_comparison.png'; out=ROOT/'图片/Figure2_network_topology_协调配色_初稿.png'
im=Image.open(src).convert('RGB'); w,h=im.size
assert (w,h)==(4586,2680), 'Source artwork size has changed; validate overlay locations before reuse.'
a=np.asarray(im).astype(float); lum=np.mean(a,axis=2); strength=np.clip((248-lum)/215,0,1)
# Retain original greyscale geometry and antialiasing; recolor ink only.
base=np.array([65,91,108]); white=np.array([255,255,255]); recolored=(white[None,None,:]*(1-strength[:,:,None])+base[None,None,:]*strength[:,:,None]).clip(0,255).astype('uint8')
panel=Image.fromarray(recolored,'RGB'); strip=210
canvas=Image.new('RGB',(w,h+strip),'white');canvas.paste(panel,(0,0));draw=ImageDraw.Draw(canvas)
# Ring around the generator symbols, never the bus or connected branches. Pixel positions based on the source artwork.
s=w/1568
orange='#BF6544'
for x,y,r in [(207,850,19),(1138,615,19)]:
 cx,cy,rr=round(x*s),round(y*s),round(r*s)
 draw.ellipse((cx-rr,cy-rr,cx+rr,cy+rr),outline=orange,width=8)
# An extra neutral ring makes the highlighted symbol identifiable in grayscale.
# Dashed outer arc conveys category without altering generator/branch geometry.
for x,y,r in [(207,850,23),(1138,615,23)]:
 cx,cy,rr=round(x*s),round(y*s),round(r*s)
 for start in range(0,360,45): draw.arc((cx-rr,cy-rr,cx+rr,cy+rr),start,start+25,fill='#6A6D6D',width=4)
font=ImageFont.truetype(str(Path.home()/'.fonts/Times.TTF'),72)
# Shared supplemental legend below both panels; original panel legends remain intact.
y=h+75; draw.ellipse((180,y-33,246,y+33),outline=orange,width=8)
for start in range(0,360,45):draw.arc((168,y-45,258,y+45),start,start+25,fill='#6A6D6D',width=4)
draw.text((285,y-45),'Water-constrained generator',font=font,fill='#344e5d')
x=2140; draw.line((x,y-29,x,y-5),fill='#415b6c',width=7);draw.polygon([(x-18,y-5),(x+18,y-5),(x,y+25)],fill='#415b6c')
draw.text((x+55,y-45),'Load (panel a)',font=font,fill='#344e5d')
canvas.save(out,dpi=(300,300),optimize=True);print('Wrote',out,canvas.size)
