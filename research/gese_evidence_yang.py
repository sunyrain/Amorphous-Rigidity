"""Recheck original Yang et al. (2013) figure 2a error bars from the HAL PDF.

Use the author manuscript linked by GESE_EVIDENCE.md. No PDF is generated.
Requires PyMuPDF for this optional check. Input SHA pins the inspected version.
"""
from hashlib import sha256
from pathlib import Path
import argparse
if __package__:
    from .gese_evidence import YANG_SHA,YANG_PIXELS
else:
    from gese_evidence import YANG_SHA,YANG_PIXELS


def measure(src):
    import pymupdf
    if sha256(src.read_bytes()).hexdigest()!=YANG_SHA:
        raise ValueError("Expected hal-00860106v1, SHA-256 "+YANG_SHA)
    with pymupdf.open(src) as doc:
        refs=[e[0] for e in doc[24].get_images() if e[2:4]==(1491,569)]
        assert len(refs)==1
        image=pymupdf.Pixmap(doc,refs[0])
    assert image.n==3 and image.width==1491 and image.height==569
    data=image.samples
    def dark(x,y):
        start=3*(y*image.width+x)
        # A pure red fitted line on white has zero weight.
        return (255-max(data[start:start+3]))/255
    def centroid(items):
        return sum(x*w for x,w in items)/sum(w for x,w in items)
    # Check the tick positions. Ge fraction seeds are nominal compositions.
    y0=479
    spacing=456.5/28
    ticks=[]
    for i in range(0,29,4):
        y=round(y0-spacing*i)
        z=centroid([(j,sum(dark(x,j) for x in range(109,115))) for j in range(y-2,y+3)])
        assert abs(z-(y0-spacing*i))<1
        ticks.append(round(z,3))
    print("Y ticks, 0 .. 28 GPa:",ticks)
    # Search seeds specify only the centre to a few pixels. The error-bar
    # caps are the two darkest horizontal strokes excluding the central glyph.
    seeds=(419,406,390,381,366,358,347,326,307)
    for (t,x,a,b),y in zip(YANG_PIXELS,seeds):
        def score(r):
            return sum(dark(j,r) for j in range(x-7,x+8))
        def top(r0,r1):
            i=max(range(r0,r1+1),key=score)
            assert score(i)>5
            return i
        hi=top(y-19,y-7)
        lo=top(y+7,y+19)
        assert (hi,lo)==(a,b),(t,hi,lo)
        print("Ge, upper/lower cap rows:",t,hi,lo)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("pdf",type=Path)
    measure(ap.parse_args().pdf)
