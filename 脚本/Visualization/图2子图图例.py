from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import math
R=Path(__file__).resolve().parents[2];s=4586/1568
src=R/'图片/Figure2_协调配色_透明底统一图例.png';dst=R/'图片/Figure2_协调配色_子图图例_黑色图序号.png'
if not src.exists():
 import subprocess, sys
 subprocess.run([sys.executable, str(R/'脚本/Visualization/图2透明底统一图例.py')], check=True)
im=Image.open(src).convert('RGBA'); d=ImageDraw.Draw(im)
def box(b):return tuple(round(v*s) for v in b)
# Remove original panel markers and global legend; retain all network artwork.
d.rectangle(box((15,8,80,45)),fill=(0,0,0,0));d.rectangle(box((705,8,775,45)),fill=(0,0,0,0))
art=im.crop((0,0,im.width,round(881*s))); out=Image.new('RGBA',(im.width,round(1000*s)),(0,0,0,0));out.alpha_composite(art,(0,round(55*s)));d=ImageDraw.Draw(out)
ink='#375163';red='#BF6544';fontdir=Path.home()/'.fonts';tag=ImageFont.truetype(str(fontdir/'Timesbd.TTF'),round(32*s));f=ImageFont.truetype(str(fontdir/'Times.TTF'),round(20*s));small=ImageFont.truetype(str(fontdir/'Times.TTF'),round(17*s))
def text(x,y,t,font=f):d.text((round(x*s),round(y*s)),t,font=font,fill=ink,anchor='lm')
def circ(x,y,r,color=ink,width=1):d.ellipse(box((x-r,y-r,x+r,y+r)),outline=color,width=max(2,round(width*s)))
def dashed(x,y,r):
 for t in range(0,360,45):d.arc(box((x-r,y-r,x+r,y+r)),t,t+25,fill='#6a6d6d',width=max(2,round(s)))
d.text((round(24*s),round(28*s)),'(a)',font=tag,fill='black',anchor='lm');d.text((round(715*s),round(28*s)),'(b)',font=tag,fill='black',anchor='lm')
# One legend for each panel; no load category.
for x,panel in [(34,'a'),(725,'b')]:
 y=970
 if panel=='a':
  circ(x+9,y,8);text(x+4,y-1,'~',small)
 else:
  cx=x+10;pts=[(round((cx+math.cos(-math.pi/2+j*math.pi/5)*(10 if j%2==0 else 4))*s),round((y+math.sin(-math.pi/2+j*math.pi/5)*(10 if j%2==0 else 4))*s)) for j in range(10)];d.polygon(pts,fill=ink)
 text(x+25,y,'Generator')
 if panel=='a':d.line(box((x+148,y,x+170,y)),fill=ink,width=max(2,round(2*s)))
 else:d.ellipse(box((x+154,y-5,x+164,y+5)),fill=ink)
 text(x+177,y,'Bus')
 circ(x+244,y,10,red,2);dashed(x+244,y,13);text(x+263,y,'Water-constrained generator')
out.save(dst,dpi=(300,300),optimize=True);print(dst)
