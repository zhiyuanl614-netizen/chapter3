#!/usr/bin/env python3
"""Recreate the manuscript's Fig. 7 using saved runs and the coordinated palette."""
from pathlib import Path
import Visualization_Core as c
R=Path(__file__).resolve().parents[2]
c.IEEE='#294A6C';c.SHELBY='#B78639';c.PA='#778995';c.SP='#C18A43';c.DP='#477F73';c.GOLD='#C18A43';c.RED='#B34F49'
c.STRATEGIES=[('passive','PR',c.PA),('static','SPD',c.SP),('dynamic','DPD',c.DP)]
c.OUT=R/'图片';c.redraw_fig7(c.load_cases())
