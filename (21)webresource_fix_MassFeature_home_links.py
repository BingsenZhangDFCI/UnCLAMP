# -*- coding: utf-8 -*-
"""
UnCLAMP - point the Home / About links on the mass-feature pages to the real pages.

The current MF template already links Home and About correctly, so on pages built
from it this reports 0 updated. It stays as a safety net for pages built from an
older template with "#" placeholders.

Usage:  python fix_mf_home_links.py
Safe to run more than once. The [cluster] links are not touched.
"""
from pathlib import Path

MF_DIR = Path(r"D:\UnCLAMP\MF")
REPLACE = [
    ('<a class="brand" href="#"', '<a class="brand" href="../index.html"'),
    ('<a href="#">Home</a>', '<a href="../index.html">Home</a>'),
    ('<a href="#">About</a>', '<a href="../about.html">About</a>'),
]

changed = 0
files = sorted(MF_DIR.glob("UnCLAMP_*.html"))
for i, f in enumerate(files, 1):
    text = f.read_text(encoding="utf-8")
    new = text
    for old, rep in REPLACE:
        new = new.replace(old, rep)
    if new != text:
        f.write_text(new, encoding="utf-8")
        changed += 1
    if i % 2000 == 0 or i == len(files):
        print(f"  checked {i:,}/{len(files):,}", end="\r")
print(f"\nDone: updated {changed:,} of {len(files):,} mass-feature pages.")
