"""Build the reader edition from DEFINITIONS.md. Requires matplotlib and reportlab."""
from pathlib import Path
from functools import lru_cache
import re
import os
import tempfile

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'output' / 'pdf'
OUT.mkdir(parents=True,exist_ok=True)
TARGET = OUT / '非晶网络-结构信息与弹性-研究定义.pdf'
TMP = ROOT / 'tmp' / 'pdfs'
TMP.mkdir(parents=True,exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR',str(TMP/'mpl-cache'))

import matplotlib as mpl
from matplotlib.textpath import TextPath
from matplotlib.font_manager import FontProperties
from matplotlib.path import Path as MP
from matplotlib.mathtext import MathTextParser
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.pagesizes import A4
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

mpl.rcParams['mathtext.fontset']='stix'
parser=MathTextParser('path')
mathfont=FontProperties(family='DejaVu Serif')
fonts=Path('/System/Library/Fonts')
for key,default,index in [
        ('body','STHeiti Light.ttc',1),('bold','STHeiti Medium.ttc',1),
        ('head','Supplemental/Songti.ttc',1),('serif','Supplemental/Songti.ttc',6)]:
    custom=os.environ.get('RIGIDITY_FONT_'+key.upper())
    path=Path(custom) if custom else fonts/default
    if not path.is_file():
        raise RuntimeError('Set RIGIDITY_FONT_'+key.upper()+' to a compatible CJK TrueType font.')
    pdfmetrics.registerFont(TTFont(key,str(path),subfontIndex=0 if custom else index))
W,H=A4
L=46
R=W-L
A=R-L
DARK='#14313A'
INK='#20363B'
MUTED='#486369'
TEAL='#00695B'
RUST='#9E4824'
BLUE='#295580'
PLUM='#73475B'
BG='#FCFBF8'
PALE='#C2E3D7'
RULE='#CFDAD6'
CHAPTERS=[('物理与材料',TEAL,'#E7F2EC'),('结构与加载',BLUE,'#EAF0F6'),
          ('弹性与辨识',PLUM,'#F3EBF0'),('问题与检验',RUST,'#F7EEE6')]
groups=[0,0,0,1,1,1,2,2,2,3,3,3]
BLACKLIST=set()

def weight(s,z,f='body'):
    return pdfmetrics.stringWidth(s,f,z)

def tx(x,y,s,z=11,f='body',col=INK,right=False):
    if f in ('body','bold','serif','head'):
        for ch in s:
            if not ch.isspace() and ord(ch) not in pdfmetrics.getFont(f).face.charToGlyph:
                BLACKLIST.add((ch,f))
    w=weight(s,z,f)
    if right: x-=w
    if x+w>R+3 or x<L-3: raise ValueError(('Horizontal overflow',x,w,s))
    c.setFillColor(HexColor(col))
    c.setFont(f,z)
    c.drawString(x,H-y,s)
    return w

def rect(x,y,w,h,color):
    c.setFillColor(HexColor(color))
    c.rect(x,H-y-h,w,h,fill=1,stroke=0)

def link(n,x,y,w,h):
    c.linkRect('', 'section'+str(n),(x,H-y-h,x+w,H-y),relative=0,thickness=0)

@lru_cache(maxsize=512)
def math_obj(raw,size):
    s='$'+raw.replace(r'\tfrac',r'\frac')+'$'
    fp=mathfont.copy()
    fp.set_size(size)
    try:
        layout=parser.parse(s,dpi=72,prop=fp)
        path=TextPath((0,0),s,size=size,prop=fp,usetex=False)
    except Exception:
        print('Failed formula',s)
        raise
    return layout.width,path,path.get_extents()

def formula(x,y,raw,z,col,scale=1):
    _,obj,_=math_obj(raw,z)
    c.saveState()
    c.translate(x,H-y)
    c.scale(scale,scale)
    c.setFillColor(HexColor(col))
    path=c.beginPath()
    for p,t in obj.iter_segments(curves=True,simplify=False):
        if t==MP.MOVETO:
            path.moveTo(*p)
            last=p
        elif t==MP.LINETO:
            path.lineTo(*p)
            last=p
        elif t==MP.CURVE3:
            a,b,u,v=p
            path.curveTo((last[0]+2*a)/3,(last[1]+2*b)/3,
                         (u+2*a)/3,(v+2*b)/3,u,v)
            last=(u,v)
        elif t==MP.CURVE4:
            path.curveTo(*p)
            last=p[-2:]
        elif t==MP.CLOSEPOLY:
            path.close()
    c.drawPath(path,stroke=0,fill=1,fillMode=1)
    c.restoreState()

def split(s,z,f,w):
    # All inline math is kept intact. Hard paragraph breaks come from Markdown.
    terms=re.findall(r'\$[^$]+\$|\*\*.+?\*\*|[A-Za-z0-9À-ž]+(?:[-.][A-Za-z0-9À-ž]+)*|.',s)
    atoms=[]
    for t in terms:
        if t.startswith('$'):
            text=t[1:-1]
            size=z*1.105
            md,_,bd=math_obj(text,size)
            atoms.append((text,'math',size,md+.55,max(0,bd.y1),max(0,-bd.y0)))
        else:
            face='bold' if t.startswith('**') else f
            text=t.strip('*')
            atoms.append((text,face,z,weight(text,z,face),z*.84,z*.20))
    result=[]
    line=[]
    def total():return sum(e[3] for e in line)
    while atoms:
        t=atoms.pop(0)
        if t[0]==' ' and not line: continue
        if total()+t[3]>w and line:
            while line and (t[0][0] in '。、！；）？】，》”’：,.!)]' or line[-1][0][-1] in '（【“《‘(['):
                atoms.insert(0,t)
                t=line.pop()
            if not line: raise ValueError(('Cannot wrap',t))
            result.append(line)
            line=[]
        if t[0]!=' ' or line:line.append(t)
    if line:result.append(line)
    if len(result)>1 and sum(t[3] for t in result[-1])<3.1*z:
        prev=result[-2]
        for _ in range(5):
            if len(prev)>4:result[-1].insert(0,prev.pop())
        while len(prev)>1 and (result[-1][0][0][0] in ' 、。；），】？”：' or prev[-1][0][-1] in '（【“'):
            result[-1].insert(0,prev.pop())
    return result

def paragraph(x,top,s,w,z,dy,f,col,draw):
    lines=split(s,z,f,w)
    y=top
    for row in lines:
        xx=x
        y+=max(z*.86,max(t[4] for t in row))
        for raw,face,size,dx,up,down in row:
            if draw:
                if face=='math':formula(xx,y,raw,size,col)
                else:tx(xx,y,raw,size,face,col)
            xx+=dx
        y+=max(z*.21,max(t[5] for t in row)) + dy-z*1.07
    return y-top

def layout(blocks,ac,wash,z,dy,space,draw=False):
    y=114
    for b in blocks:
        if b.startswith('> '):
            q=b[2:]
            need=paragraph(L+14,y+10,q,A-28,z+1,dy+1,'serif',DARK,False)
            if draw:
                rect(L,y,A,need+14,wash)
                rect(L,y,2.8,need+14,ac)
                paragraph(L+14,y+10,q,A-28,z+1,dy+1,'serif',DARK,True)
            y+=need+15+space
        elif b.startswith('### '):
            if draw:tx(L,y+19,b[4:],z+2,'bold',ac)
            y+=26+space*.57
        elif b.startswith('$$'):
            raw=' '.join(b.strip('$ \n').splitlines())
            _,_,bd=math_obj(raw,z+3.65)
            scale=min(1,(A-12)/bd.width)
            if scale<.78:raise ValueError(('Formula too long',raw))
            if draw:
                formula(W/2-scale*(bd.x0+bd.x1)/2,y+3+bd.y1*scale,
                        raw,z+3.65,DARK,scale)
            y+=bd.height*scale+6+space
        else:
            y+=paragraph(L,y,b,A,z,dy,'body',INK,draw)+space
    return y-space

def section(i,header,blocks):
    group,ac,wash=CHAPTERS[groups[i-1]]
    c.bookmarkPage('section'+str(i))
    c.addOutlineEntry(header,'section'+str(i),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,ac)
    tx(L,46,'非晶网络    /    研究定义',9.5,'bold',ac)
    tx(R,46,group+'     /     0.1',9,'body',MUTED,True)
    tx(L,91,'%02d'%i,20,'Times-Bold',ac)
    tx(L+39,91,header.split('  ',1)[1],23.7,'head',DARK)
    # Maximize type while leaving enough room for math and paragraph gaps.
    for step in range(20):
        z=11.45-step*.10
        dy=1.54*z
        space=5.6
        if layout(blocks,ac,wash,z,dy,space)<775:break
    if z<9.8:raise ValueError(('Text too long',i,z))
    while dy<1.72*z and layout(blocks,ac,wash,z,dy+.2,space)<775:dy+=.2
    while space<11 and layout(blocks,ac,wash,z,dy,space+.25)<775:space+=.25
    bottom=layout(blocks,ac,wash,z,dy,space,True)
    assert bottom<=776
    print('Section %02d | font %.2f | bottom %.1f'%(i,z,bottom))
    rect(L,792,A,.55,RULE)
    tx(L,810,'返回目录',9,'bold',ac)
    link(0,L,796,52,20)
    tx(L+93,810,'2026.12.19',9,'Times-Roman',MUTED)
    tx(R,810,'%02d    /    12'%i,10,'Times-Bold',MUTED,True)
    c.showPage()

def front(sections):
    c.bookmarkPage('section0')
    c.addOutlineEntry('研究定义与目录','section0',level=0)
    rect(0,0,W,H,DARK)
    tx(L,57,'非晶与玻璃     /     数学物理',10,'bold',PALE)
    tx(R,57,'0.1    /    2026.12.19',11,'Times-Roman',PALE,True)
    tx(L-1,135,'非晶网络中有限阶结构信息',32,'head','#FFF6E6')
    tx(L-1,184,'与弹性的可辨识性',32,'head','#FFF6E6')
    tx(L,229,'研究定义与选题边界',14,'body',PALE)
    rect(L,265,A,.65,'#5E827C')
    tx(L,304,'同样的局部结构，能否支撑完全不同的宏观刚度？',17,'head','#FFF6E6')
    paragraph(L,326,'固定微观力学规则，比较结构统计相同的三维无序网络。重点区分独立约束数量、承载方式和剪切模量。',A,12.2,20,'body',PALE,True)
    for group in range(4):
        y=408+group*87
        rect(L,y,A,.5,'#456669')
        tx(L,y+28,CHAPTERS[group][0],11.6,'bold','#F4BA8A')
        for j in range(3):
            n=group*3+j
            yy=y+21+j*23
            tx(L+131,yy,'%02d'%(n+1),11,'Times-Bold',PALE)
            tx(L+162,yy,sections[n][0].split('  ',1)[1],11.25,'body','#F5F7F2')
            link(n+1,L+124,yy-15,A-124,21)
    rect(L,763,A,.5,'#678C83')
    tx(L,792,'点击章节标题跳转    /    工作稿，主问题待判定',9.6,'body',PALE)
    tx(R,792,'文献与适用范围',9.6,'body',PALE,True)
    c.linkRect('', 'sources',(R-105,H-800,R,H-771),relative=0,thickness=0)
    c.showPage()

def bibliography():
    c.bookmarkPage('sources')
    c.addOutlineEntry('主要文献与适用范围','sources',level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,TEAL)
    tx(L,46,'非晶网络    /    研究定义',9.5,'bold',TEAL)
    tx(R,46,'附录     /     点击条目打开原文',9,'body',MUTED,True)
    tx(L,89,'主要文献与适用范围',23.7,'head',DARK)
    rows=re.split(r'(?m)^## ',(ROOT/'research'/'references.md').read_text(encoding='utf-8'))[1:]
    assert len(rows)==9
    for i,row in enumerate(rows):
        title,who,item,note=row.strip().split('\n\n')
        y=113+i*74.2
        rect(L,y,A,.55,RULE)
        tx(L,y+23,title[:2],12,'Times-Bold',RUST)
        tx(L+32,y+23,title[4:],12.3,'bold',TEAL)
        tx(L+32,y+41,who,9.25,'body',MUTED)
        tx(L+32,y+59,note,10.9,'body',INK)
        url=item.split('](',1)[1][:-1]
        assert url.startswith('https://')
        c.linkURL(url,(L,H-y-70,R,H-y),relative=0,thickness=0)
    rect(L,792,A,.55,RULE)
    tx(L,810,'返回目录',9,'bold',TEAL)
    link(0,L,796,52,20)
    tx(R,810,'完整题名见  research/references.md',9,'body',MUTED,True)
    c.showPage()

def main():
    global c
    raw=(ROOT/'DEFINITIONS.md').read_text(encoding='utf-8')
    title,*contents=re.split(r'(?m)^## ',raw)
    sections=[chunk.strip().split('\n\n') for chunk in contents]
    assert len(sections)==12
    with tempfile.TemporaryDirectory(dir=TMP) as temp:
        dest=Path(temp)/TARGET.name
        c=Canvas(str(dest),pagesize=A4,pageCompression=1,initialFontName='body',invariant=1)
        c.setTitle(title.strip('# \n'))
        c.setAuthor('非晶网络研究项目')
        c.showOutline()
        front(sections)
        for i,(header,*blocks) in enumerate(sections,1):section(i,header,blocks)
        bibliography()
        c.save()
        if BLACKLIST:raise ValueError(('Missing glyphs',BLACKLIST))
        dest.replace(TARGET)
    print(TARGET)

if __name__=='__main__':main()
