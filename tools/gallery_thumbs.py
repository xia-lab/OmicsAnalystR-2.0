#!/usr/bin/env python3
# The Gallery page's thumbnails (docs/Gallery.xhtml): each resources/gallery/stack_*.png (e2e gallery-capture.spec.ts) as
# stack_*_t.jpg, 760 px wide (the cards are about 380 px: sharp on a 2x screen). The explorer's PNG exports (4x) are first
# brought down to 1800 px wide; the main card's page screenshot (stack_factors.png) is shown as it is, with no thumbnail.
#   python3 tools/gallery_thumbs.py ../../gallery      (from rscripts/OmicsAnalystR)
import sys, glob, os
from PIL import Image
d = sys.argv[1] if len(sys.argv) > 1 else '../../gallery'
for f in sorted(glob.glob(os.path.join(d, 'stack_*.png'))):
    if f.endswith('stack_factors.png'): continue
    im = Image.open(f).convert('RGB')
    if im.width > 1800: im = im.resize((1800, round(im.height * 1800 / im.width)), Image.LANCZOS); im.save(f, optimize=True)
    w = 760; im = im.resize((w, round(im.height * w / im.width)), Image.LANCZOS)
    out = f[:-4] + '_t.jpg'; im.save(out, quality=85, optimize=True); print(out)
