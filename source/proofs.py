"""Build the Chinese proof manuscript from PROOFS.md with the definition fonts.

Command: python3 source/proofs.py. Dependencies are listed in requirements.txt.
All figures are generated as vector geometry. Text and formulas live in the MD.
"""
import re
import tempfile
from pathlib import Path
from functools import lru_cache
import render as r
from render import (ROOT, OUT, TMP, A, L, W, R, H, A4, Canvas, HexColor,
                    tx, rect, link, weight, paragraph, layout,
                    TEAL, BLUE, PLUM, RUST, INK, DARK, BG, MUTED, RULE, PALE)
from matplotlib.transforms import Affine2D

TARGET=OUT/'非晶网络-有限阶统计与弹性分离-三层命题证明.pdf'
GROUPS=[('定理与模型',TEAL,'#E5F2ED'),('有限阶观测',BLUE,'#E6F0F8'),
        ('概率与衍射',PLUM,'#F4ECF2'),('刚性矩阵',RUST,'#F9EEE4'),
        ('无限体积弹性',TEAL,'#E5F2ED'),('结论与验证',BLUE,'#E6F0F8'),
        ('可辨识性界',PLUM,'#F4ECF2')]
INDEX=[0]*4+[1]*4+[2]*2+[3]*2+[4]*6+[5]*3+[6]*4+[5]*2
N=len(INDEX)
TAN='#F3BC8B'
OFF='#F8F8F2'
orig=r.math_obj


@lru_cache(maxsize=6000)
def scaled(raw,z):
    # Compare several typographic sizes without reparsing a formula each time.
    width,path,box=orig(raw,32.)
    transform=Affine2D().scale(z/32.)
    return width*z/32., transform.transform_path(path), box.transformed(transform)


r.math_obj=scaled


def line(x1,y1,x2,y2,color=RULE,w=.7):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(w)
    c.line(x1,H-y1,x2,H-y2)


def dot(x,y,color,rad=2.8,open_dot=False):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(1)
    c.setFillColor(HexColor('#FFFFFF' if open_dot else color))
    c.circle(x,H-y,rad,fill=1,stroke=1)


def center(x,y,text,size=9.6,font='bold',color=MUTED):
    tx(x-weight(text,size,font)/2,y,text,size,font,color)


def caption(y,text):
    center(W/2,y,text,9.5,'body',MUTED)


def table(top,heads,rows,widths):
    xpos=L
    cell=21
    rect(L,top,A,cell,'#E6EFEF')
    for j in range(len(rows)):
        if j%2==1:
            rect(L,top+cell*(j+1),A,cell,'#F1F3F1')
    for j,head in enumerate(heads):
        center(xpos+widths[j]/2,top+14,head,10,'bold',DARK)
        for i,data in enumerate(rows):
            center(xpos+widths[j]/2,top+14+cell*(1+i),data[j],11.2,
                   'Times-Roman' if j else 'bold',BLUE if not j else INK)
        xpos+=widths[j]
    line(L,top+cell*(1+len(rows)),R,top+cell*(1+len(rows)))


def grid(top):
    for panel in range(2):
        left=L+panel*A/2+32
        center(left+94,top+13,'完整层' if not panel else '含物种 0 列的层',10,'bold',TEAL)
        marks=[1]*10
        if panel:
            marks[3]=marks[7]=0
        for i,b in enumerate(marks):
            for j in range(3):
                x,y=left+21*i,top+30+j*21
                if i and j:
                    if marks[i-1] and b:
                        line(x,y,x-21,y-21,TEAL,1.2)
                        line(x-21,y,x,y-21,TEAL,1.2)
                if i:
                    line(x-21,y,x,y,'#9BAEAB',.7)
                if j:
                    line(x,y-21,x,y,'#9BAEAB',.7)
        for i,b in enumerate(marks):
            for j in range(3):
                dot(left+21*i,top+30+j*21,DARK if b else RUST,2.1 if b else 3,not b)
    caption(top+96,'水平截面示意。实心点为 1，空心点为 0。浅线是轴键，绿色交叉线是两条对角键。')


def switch(top):
    # Draw a labelled path from A, even when the unlabelled endpoint set resets.
    for s in range(5):
        x0=L+12.5+s*100.2
        y0=top+12
        for x in range(8):
            for z in range(5):
                color=TEAL if x==0 else '#D6DEDA'
                dot(x0+10.6*x,y0+10.6*(4-z),color,1.75 if x==0 else 1)
        ring=((4,1),(5,1),(6,1),(6,2),(6,3),(5,3),(4,3),(4,2))
        for number,color in ((s,BLUE),(s+4,RUST)):
            x,z=ring[number%8]
            dot(x0+10.6*x,y0+10.6*(4-z),color,3.4)
        dot(x0+10.6*2,y0+10.6*3,PLUM,3.4)
        center(x0+37,top+75,('起点' if s==0 else '第 '+str(s)+' 步'),9.5,'body',DARK)
    caption(top+98,'沿纵向依次看五个截面。蓝、橙两路在四步后换位。紫点是返回路，左侧绿点是常驻列。')
    caption(top+114,'各色大点都属物种 1。路径颜色只供追踪，计算成键时不读取。')


def paths(top):
    for panel in range(2):
        x=L+24+panel*A/2
        y=top+26
        center(x+100,top+9,'偶串   /   两个分量' if not panel else '奇串   /   一个分量',10,'bold',RUST)
        for down in (False,True):
            a,b=x+21,x+178
            ya=y+18*int(down)
            yb=y+18*(int(down)^panel)
            color=BLUE if not down else RUST
            line(a,ya,a+52,ya,color,1.65)
            line(a+52,ya,b-52,yb,color,1.65)
            line(b-52,yb,b,yb,color,1.65)
            dot(a,ya,color)
            dot(b,yb,color)
        line(x+21,y+40,x+178,y+40,PLUM,1.65)
        for x1,x2 in [(x,x+21),(x+199,x+178)]:
            line(x1,y+20,x2,y,DARK,1.35)
            line(x1,y+20,x2,y+40,DARK,1.35)
            dot(x2,y+40,PLUM)
            dot(x1,y+20,DARK)
    caption(top+91,'只画标量图的路径连通关系。右图交叉处没有顶点，两个端口沿第三条路相连。')


def rectangle(top):
    x=L+38
    y=top+16
    for dx in (0,108):
        line(x+dx,y,x+dx,y+60,MUTED,1.05)
    for dy in (0,60):
        line(x,y+dy,x+108,y+dy,MUTED,1.05)
    line(x,y+60,x+108,y,TEAL,1.7)
    line(x,y,x+108,y+60,RUST,1.7)
    for dx in (0,108):
        for dy in (0,60):
            dot(x+dx,y+dy,INK,2.3)
            center(x+dx+(-12 if not dx else 12),y+dy+3,
                   str(int(bool(dx)))+str(1-int(bool(dy))),10.2,'Times-Roman')
    center(x+54,y+75,'a',11,'Times-Italic')
    center(x-14,y+33,'b',11,'Times-Italic')
    x=L+203
    for j in range(3):
        for i in range(7):
            xx,yy=x+i*36,top+19+j*21
            line(xx,yy,xx+36,yy+21,'#B07757',.7)
            line(xx+36,yy,xx,yy+21,'#489183',.7)
    for j in range(4):
        line(x,top+19+21*j,x+252,top+19+21*j,DARK if not j%3 else '#B8C4C1',1.2 if not j%3 else .4)
    for i in range(8):
        line(x+36*i,top+19,x+36*i,top+82,DARK if not i%7 else '#B8C4C1',1.2 if not i%7 else .4)
    caption(top+110,'左图的两条对角键相减。右图将每格的剪切按面积相加，内部边上的位移逐项抵消。')


def ramp(top):
    a=L+37
    x=R-36
    b=top+72
    line(a,b,x,b,MUTED)
    line(a,b,a,b-49,MUTED)
    center(a-10,b+3,'0',10,'Times-Roman')
    center(a-10,b-44,'1',10,'Times-Roman')
    p=[(a,b),(a+87,b-47),(x-87,b-47),(x,b)]
    for u,v in zip(p,p[1:]):
        line(*u,*v,TEAL,1.9)
    for xx,yy in p:
        dot(xx,yy,TEAL,2.3)
    for xx,yy,txt in [(a+42,b-47,'缓升'),((x+a)/2,b-56,'区段内常值修正'),(x-42,b-47,'缓降')]:
        center(xx,yy,txt,9.2,'bold',DARK)
    center(a,b+15,'首层',9.3,'body')
    center(x,b+15,'末层',9.3,'body')
    center(W/2,b+15,'块内层号',9.3,'body')
    caption(top+107,'纵轴为修正幅度。过渡在块内完成，两端都回到仿射场。')


def masses(top):
    table(top,['参数分布','0','1 / 10','3 / 10','7 / 10','1'],
          [('硬侧','11 / 25','0','18 / 35','0','8 / 175'),('软侧','1 / 35','4 / 5','0','6 / 35','0')],
          [A/6]*6)
    caption(top+81,'列标题是缺陷概率，单元格为抽到该概率的权重。两行前三阶矩完全相同。')


def rank_table(top):
    table(top,['开关串','00','01','10','11'],
          [('零段数','39','47','47','55'),('两层底面秩','1969','1962','1962','1953'),
           ('单层底面秩','1671','1663','1663','1655')],
          [A/5]*5)


PLOTS={4:(104,grid),7:(122,switch),12:(100,paths),15:(118,rectangle),
       18:(115,ramp),20:(90,masses),21:(92,rank_table)}

def footer(i,ac):
    rect(L,792,A,.55,RULE)
    tx(L,810,'返回目录',9,'bold',ac)
    link(0,L,796,52,20)
    tx(L+81,810,'2026.12.19',9,'Times-Roman',MUTED)
    tx(R,810,('%02d    /    %02d'%(i,N) if i<=N else '参考文献'),10,
       'Times-Bold' if i<=N else 'bold',MUTED,True)
    c.showPage()


def page(i,header,blocks):
    group,ac,wash=GROUPS[INDEX[i-1]]
    c.bookmarkPage('section'+str(i))
    c.addOutlineEntry(header,'section'+str(i),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,ac)
    tx(L,46,'非晶网络    /    三层命题证明',9.5,'bold',ac)
    tx(R,46,group+'     /     1.0',9,'body',MUTED,True)
    tx(L,91,'%02d'%i,20,'Times-Bold',ac)
    tx(L+39,91,header.split('  ',1)[1],23.7,'head',DARK)
    fig,fn=PLOTS.get(i,(0,None))
    limit=772-fig-(14 if fig else 0)
    for step in range(24):
        z=11.9-step*.1
        dy=1.54*z
        space=6.5
        if layout(blocks,ac,wash,z,dy,space)<limit:
            break
    if z<9.8:
        raise ValueError(('Text too long',i,z))
    while dy<1.73*z and layout(blocks,ac,wash,z,dy+.2,space)<limit:
        dy+=.2
    while space<11 and layout(blocks,ac,wash,z,dy,space+.25)<limit:
        space+=.25
    bottom=layout(blocks,ac,wash,z,dy,space,True)
    assert bottom<=limit+1
    print('Section %02d | font %.2f | bottom %.1f | fig %d'%(i,z,bottom,fig))
    if fig:
        top=(bottom+772-fig+14)/2
        line(L,top-7,R,top-7)
        fn(top)
    footer(i,ac)


def front(sections):
    c.bookmarkPage('section0')
    c.addOutlineEntry('定理与目录','section0',level=0)
    rect(0,0,W,H,DARK)
    tx(L,52,'非晶网络     /     数学物理',10,'bold',PALE)
    tx(R,52,'1.0    /    2026.12.19',11,'Times-Roman',PALE,True)
    tx(L-1,116,'有限阶结构统计能否',31,'head','#FFF6E6')
    tx(L-1,161,'决定三维弹性？',31,'head','#FFF6E6')
    tx(L,203,'等秩网络的剪切分离与独立约束数的变化',14,'bold',PALE)
    rect(L,230,A,.65,'#61817D')
    lines=[
      ('01','相同观测允许独立约束数在一个区间内变化。'),
      ('02','即使两侧秩密度均为 3，正剪切模量之比也可任意大。'),
      ('03','固定全方向弹性下界后，归一化模量差仍可大于 13 / 32。')]
    for i,(num,label) in enumerate(lines):
        y=261+28*i
        tx(L,y,num,13,'Times-Bold',TAN)
        tx(L+32,y,label,12.5,'body',OFF)
    rect(L,345,A,.6,'#61817D')
    tx(L,375,'证明目录',13,'bold',TAN)
    tx(R,375,'点击标题跳转',9.3,'body',PALE,True)
    for j,(header,*_) in enumerate(sections):
        x=L+(j//14)*260
        y=402+(j%14)*23.4
        tx(x,y,'%02d'%(j+1),11,'Times-Bold',PALE)
        tx(x+26,y,header.split('  ',1)[1],10.9,'body',OFF)
        link(j+1,x,y-16,241,22)
    rect(L,727,A,.6,'#61817D')
    tx(L,757,'研究定义 0.1 范围内的构造性证明稿',10.4,'bold',PALE)
    tx(R,757,'文献与方法出处',10.4,'body',PALE,True)
    link(N+1,R-100,741,101,22)
    tx(L,785,'各向异性、无预应力的两物种中心力网络。未经独立同行评审。',10.25,'body',PALE)
    c.showPage()


def bibliography():
    c.bookmarkPage('section'+str(N+1))
    c.addOutlineEntry('文献与方法出处','section'+str(N+1),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,TEAL)
    tx(L,46,'非晶网络    /    三层命题证明',9.5,'bold',TEAL)
    tx(R,46,'附录     /     点击条目打开原文',9,'body',MUTED,True)
    tx(L,89,'文献与方法出处',23.7,'head',DARK)
    rows=re.split(r'(?m)^## ',(ROOT/'research'/'proof-references.md').read_text(encoding='utf-8'))[1:]
    assert len(rows)==10
    for i,row in enumerate(rows):
        title,who,item,note=row.strip().split('\n\n')
        y=108+i*67.25
        rect(L,y,A,.55,RULE)
        tx(L,y+23,title[:2],12,'Times-Bold',RUST)
        tx(L+32,y+23,title[4:],12.3,'bold',TEAL)
        tx(L+32,y+41,who,9.25,'body',MUTED)
        tx(L+32,y+59,note,10.5,'body',INK)
        url=item.split('](',1)[1][:-1]
        assert url.startswith('https://')
        c.linkURL(url,(L,H-y-65,R,H-y),relative=0,thickness=0)
    footer(N+1,TEAL)


def main():
    global c
    raw=(ROOT/'PROOFS.md').read_text(encoding='utf-8')
    title,*contents=re.split(r'(?m)^## ',raw)
    sections=[chunk.strip().split('\n\n') for chunk in contents]
    assert len(sections)==N
    with tempfile.TemporaryDirectory(dir=TMP) as temp:
        dest=Path(temp)/TARGET.name
        c=r.c=Canvas(str(dest),pagesize=A4,pageCompression=1,initialFontName='body',invariant=0)
        c.setTitle(title.strip('# \n'))
        c.setAuthor('非晶网络研究项目')
        c.setCreator('Amorphous Rigidity | source/proofs.py')
        c.setSubject('三层命题构造性证明及可辨识性界，2026年12月19日')
        c.setKeywords('Shear modulus, rigidity, spectral moments, finite-order correlations')
        c.showOutline()
        front(sections)
        for i,(header,*blocks) in enumerate(sections,1):
            assert header.startswith('%02d  '%i)
            page(i,header,blocks)
        bibliography()
        c.save()
        if r.BLACKLIST:
            raise ValueError(('Missing glyphs',r.BLACKLIST))
        dest.replace(TARGET)
    print(TARGET)


if __name__=='__main__':
    main()
