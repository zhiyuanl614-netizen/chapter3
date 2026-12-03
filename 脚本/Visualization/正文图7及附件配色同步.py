import sys
from pathlib import Path
R=Path('/home/user/EW_Research');sys.path.insert(0,str(R/'脚本/Visualization'))
import Visualization_Core as c
c.IEEE='#294A6C';c.SHELBY='#B78639';c.PA='#778995';c.SP='#C18A43';c.DP='#477F73';c.GOLD='#C18A43';c.RED='#B34F49';c.STRATEGIES=[('passive','PR',c.PA),('static','SPD',c.SP),('dynamic','DPD',c.DP)]
c.OUT=R/'图片';c.redraw_fig7(c.load_cases())
s=(R/'脚本/Visualization/补充材料图件.py').read_text()
s=s.replace("R=Path(__file__).resolve().parents[2]", "R=Path('/home/user/EW_Research')")
s=s.replace("'#687581'","'#778995'").replace("'#AD762F'","'#C18A43'").replace("'#203758'","'#477F73'").replace("'#B52C29'","'#B34F49'").replace("'#725C46'","'#294A6C'")
# The third S2 column is a PR lag, not a DPD quantity.
s=s.replace("else:ax.plot(x,[e['physical']['boundary_to_trip_s'] for e in r],'-o',color='#477F73')", "else:ax.plot(x,[e['physical']['boundary_to_trip_s'] for e in r],'-o',color='#778995')")
s=s.replace("R/'结果/水量缓冲_降载机制对照.png'","R/'图片/FigureS1_协调配色.png'")
s=s.replace("R/'结果/预警执行延迟敏感性.png'","R/'图片/FigureS3_协调配色.png'")
s=s.replace("R/'结果/冷端参数敏感性_27000秒/结果概览.png'","R/'图片/FigureS2_协调配色.png'")
exec(compile(s,'<recolor-supplement>','exec'),{'__file__':str(R/'脚本/Visualization/补充材料图件.py'),'__name__':'__main__'})
