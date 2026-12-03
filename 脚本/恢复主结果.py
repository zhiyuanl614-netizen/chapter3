#!/usr/bin/env python3
"""Restore the original selected-run JSON files from lossless XZ archives."""
import hashlib, lzma
from pathlib import Path
R = Path(__file__).resolve().parents[1]
items = {
 '结果/IEEE30_DCOPF/ieee30_selected_run.json': '6d71341ef197c45d4d896a18ef64d28d437b6227197d8c5362c3cfeef6e5d0de',
 '结果/Shelby_County_DCOPF/shelby_county_selected_run.json': '32459b6feb7f8d3c70f5464e4b18e5d5b5d915e48c69d51c734799c8994d75a8',
}
for name, expected in items.items():
 p=R/name; archive=p.with_name(p.name+'.xz')
 if p.exists():
  if hashlib.sha256(p.read_bytes()).hexdigest() != expected: raise RuntimeError(f'Existing file differs; not overwritten: {p}')
  print('Already restored:',p);continue
 raw=lzma.decompress(archive.read_bytes())
 if hashlib.sha256(raw).hexdigest()!=expected: raise RuntimeError(f'Archive checksum mismatch: {archive}')
 p.write_bytes(raw);print('Restored:',p)
