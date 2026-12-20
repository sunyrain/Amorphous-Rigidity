"""Build COMMON_POTENTIAL.md using the shared proof typography.

Run python3 source/potential.py. Requires the same fonts as source/proofs.py.
"""
from math import sqrt, pi, cos, sin
import re
import tempfile
from pathlib import Path
import proofs as p
import render as r
import isotropic as book
from isotropic import arrow, patch, poly
from proofs import (ROOT, OUT, TMP, A, L, W, R, H, A4, Canvas, HexColor,
                    tx, rect, link, weight, paragraph, layout,
                    TEAL, BLUE, PLUM, RUST, INK, DARK, BG, MUTED, RULE, PALE,
                    line, dot, center, caption, table, TAN, OFF)


TARGET=OUT/'非晶网络-共用光滑对势的各向同性基态-补篇.pdf'
GROUPS=[('固定对势',RUST,'#F9EEE4'),('棱柱铺砌',TEAL,'#E5F2ED'),
        ('几何与强度',BLUE,'#E8F1F9'),('承载与平衡',PLUM,'#F3EBF0'),
        ('推论与核验',TEAL,'#E5F2ED')]
INDEX=[0]*4+[1]*5+[2]*4+[3]*4+[4]*5
N=len(INDEX)
DEEP='#142B39'
SKY='#BFD8EA'
GOLD='#F3C99D'


def wells(x,y,width,height,edge,accent,rule):
    # Schematic compact wells, drawn with prescribed zero slopes at the marked minima.
    line(x,y,x+width,y,rule,.7)
    c.saveState()
    c.setStrokeColor(HexColor(edge))
    c.setLineWidth(1.7)
    path=c.beginPath()
    ctrl=[(.00,1.0),(.17,0),(.27,.50),(.365,0),(.475,.76),(.595,0),
          (.688,.39),(.775,0),(.854,.26),(.96,0),(1,0)]
    path.moveTo(x,H-y+height)
    for (a,b),(d,e) in zip(ctrl,ctrl[1:]):
        path.curveTo(x+width*(a+.43*(d-a)),H-y+b*height,
                     x+width*(d-.43*(d-a)),H-y+e*height,
                     x+width*d,H-y+e*height)
    c.drawPath(path,stroke=1,fill=0)
    c.restoreState()
    for j in (1,3,5,7):
        dot(x+width*ctrl[j][0],y,accent,2.9)


def front(sections):
    c.bookmarkPage('section0')
    c.addOutlineEntry('定理与目录','section0',level=0)
    rect(0,0,W,H,DEEP)
    tx(L,49,'非晶网络    /    固定对势补篇',10.7,'bold',SKY)
    tx(R,49,'2.0     /     '+book.DATE,11,'Times-Roman',GOLD,True)
    tx(L-1,108,'共用一个光滑对势的',30,'head','#FFF6E6')
    tx(L-1,152,'各向同性基态',30,'head','#FFF6E6')
    tx(L,196,'单一物种    /    精确力平衡    /    允许有限个势阱',12.8,'bold',SKY)
    wells(L+3,305,A-6,73,GOLD,OFF,'#6E878F')
    tx(L,334,'势阱位置示意。每个作用点对的势值和一阶导数为零，二阶导数为一。',10.3,'body',SKY)
    rect(L,359,A,.7,'#5A7C88')
    tx(L,393,'补篇目录',13.2,'bold',GOLD)
    tx(R,392,'点击标题跳转',9.8,'body',SKY,True)
    for j,(title,*_) in enumerate(sections):
        x=L+259*(j//11)
        y=425+25*(j%11)
        tx(x,y,'%02d'%(j+1),11.7,'Times-Bold',GOLD)
        tx(x+25,y,title.split('  ',1)[1],11.25,'body',OFF)
        link(j+1,x,y-17,241,23)
    rect(L,712,A,.6,'#5A7C88')
    tx(L,747,'与各向同性主稿合读    /    构造性证明',10.6,'bold',SKY)
    tx(R,747,'文献与方法出处',10.6,'bold',GOLD,True)
    link(N+1,R-110,728,110,27)
    tx(L,780,'人工多势阱模型。没有指定真实化学组成或制备过程。未经独立同行评审。',10.2,'body',SKY)
    c.showPage()


def wellplot(t):
    x=L+55
    y=t+90
    arrow(x-12,y,R-32,y,DARK,1)
    arrow(x,y+6,x,t+7,DARK,1)
    wells(x+3,y,A-101,68,TEAL,RUST,'#8AA9A2')
    tx(R-25,y+4,'r',11,'Times-Italic',INK)
    tx(L+8,t+20,'势能',10.6,'bold',DARK)
    caption(t+118,'示意曲线。实际势由所有作用距离一次插值确定，图示未给出实际井数或高度。')


def prism(t):
    # True aspect ratio in the orthogonal projection. Rotations occur in the interior.
    x=L+31;y=t+117;u=8.4;v=u*sqrt(3)
    center(x+80,t+7,'沿第三轴看母棱柱',10.6,'bold',TEAL)
    for i in range(13):
        line(x+i*v,y,x+i*v,y-u*(12-i),'#A8C3BE',.55)
        line(x,y-u*i,x+(12-i)*v,y-u*i,'#A8C3BE',.55)
    patch([(x+2*v,y-2*u),(x+3*v,y-2*u),(x+3*v,y-3*u),(x+2*v,y-3*u)],RUST)
    patch([(x+5*v,y-3*u),(x+5*v,y-5*u),(x+6*v,y-4*u)],BLUE)
    poly([(x,y),(x+12*v,y),(x,y-12*u),(x,y)],TEAL,1)
    a=L+270
    for i,(col,h1,h2) in enumerate([(RUST,'直角旋转','在长方盒内交换两条等长轴。'),
                                   (BLUE,'三分之一圈','两棱柱合成等边三角形底面。')]):
        y=t+23+55*i
        rect(a,y-8,9,9,col)
        tx(a+20,y,h1,10.5,'bold',col)
        tx(a+20,y+21,h2,10.1,'body',INK)
    caption(t+139,'两处旋转分布在不同高度。母棱柱外表面的分割保持标准网格。')


def pair(t):
    x=L+40;y=t+52
    for j,(lab,col) in enumerate((('直通排',TEAL),('交换排',RUST))):
        a=x+237*j
        center(a+90,t+14,lab,11,'bold',col)
        for i in range(4):
            u=a+52*i
            v=y+4*(-1)**i
            dot(u,v,col,3)
            dot(u+13,v,col,3)
            line(u,v,u+13,v,col,1.4)
            if i!=3:
                if not j or i!=1:
                    line(u+13,v,u+52,y+4*(-1)**(i+1),DARK,1)
                else:
                    poly([(u+13,v),(u+13,y+23),(u+52,y+23),(u+52,y-4)],RUST,1.4)
    caption(t+100,'连接方式示意。含长绕路的区域可以保持连通，同时把相对平移转为弯曲。')


def dimension(t):
    x=L+54;y=t+49
    for i in range(7):
        for j in range(6):
            dot(x+14*i,y+14*j-35,BLUE,1.55)
    a=L+320
    pts=[(a+5.3*i,t+47+26*sin(i*pi/27)) for i in range(31)]
    poly(pts,RUST,1.5)
    for q in pts[1::4]:
        dot(*q,RUST,2.8)
    arrow(L+185,y,L+295,y,TEAL,1.2,6)
    center(L+240,y-11,'精确力平衡',10.5,'bold',TEAL)
    caption(t+113,'坐标空间示意。有非零雅可比的平衡方程把允许位置限制在低维集合内。')


def lagrangian(t):
    x=L+83;y=t+94
    arrow(x-29,y,R-51,y,INK,.9)
    for j,(u,name) in enumerate(((.15,'第一种局部距离'),(.50,'第二种局部距离'),(.81,'截断以外'))):
        a=x+(A-147)*u
        if j<2:
            pts=[(a+z*1.6,y-.052*z*z) for z in range(-33,34)]
            poly(pts,TEAL if j==0 else BLUE,1.45)
        else:
            line(a-34,y,a+34,y,RUST,1.7)
        dot(a,y,DARK,2.8)
        center(a,t+16,name,10.1,'bold',DARK)
    caption(t+123,'两处作用距离有相同的二阶曲率。截断外的点对在小扰动下仍无相互作用。')


def bands(t):
    x=L+25
    for q,(name,size,pad,col) in enumerate((('微小扰动',.25,0,TEAL),('跨越势垒',.8,24,RUST))):
        ox=x+q*242
        center(ox+88,t+9,name,11,'bold',col)
        y=t+76
        pts=[(ox+1.7*j,y-48*(sin(j*pi/95))**2) for j in range(96)]
        poly(pts,'#526F72',1.4)
        dot(ox,y,INK,3.2)
        dot(ox+1.7*95,y,INK,3.2)
        if not q:
            arrow(ox+5,y-2,ox+21,y-11,col,1.3,5)
        else:
            arrow(ox+10,t+22,ox+155,t+22,col,1.3,5)
    caption(t+102,'同一作用键若保持零能量，小于统一阈值的位移不能使它从一个势阱跳到另一个。')


def scaling(t):
    x=L+12;y=t+29
    for i,(title,col,cap) in enumerate((('完整窗口',TEAL,'边长可取正比于 m'),('给定阶数',BLUE,'保证边长正比于 m 的立方根'))):
        a=x+249*i
        v=(68,43)[i]
        y=t+82
        rect(a,y-v,v,v,'#E3EFEE' if not i else '#E6EFF7')
        for j in range(5 if not i else 3):
            for k in range(5 if not i else 3):
                dot(a+8+12*j,y-8-k*12,col,1.8)
        tx(a+77,t+34,title,11,'bold',col)
        tx(a+77,t+59,cap,10.2,'body',INK)
    caption(t+112,'两种观测预算的差别。将大窗切成完整同律的小窗，剩余误差来自分界面。')


PLOTS={1:(130,lagrangian),3:(121,dimension),4:(126,wellplot),5:(146,prism),
       17:(112,bands),21:(120,scaling)}


def bibliography():
    c.bookmarkPage('section'+str(N+1))
    c.addOutlineEntry('文献与方法出处','section'+str(N+1),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,RUST)
    tx(L,46,'非晶网络    /    固定对势补篇',9.5,'bold',RUST)
    tx(R,46,'附录     /     点击条目打开原文',9,'body',MUTED,True)
    tx(L,89,'文献与方法出处',23.7,'head',DARK)
    rows=re.split(r'(?m)^## ',(ROOT/'research'/'potential-references.md').read_text(encoding='utf-8'))[1:]
    assert len(rows)==8
    for i,row in enumerate(rows):
        title,who,item,note=row.strip().split('\n\n')
        y=108+i*78
        rect(L,y,A,.55,RULE)
        tx(L,y+24,title[:2],12,'Times-Bold',RUST)
        tx(L+32,y+24,title[4:],12.4,'bold',TEAL)
        tx(L+32,y+44,who,9.8,'body',MUTED)
        tx(L+32,y+64,note,10.7,'body',INK)
        url=item.split('](',1)[1][:-1]
        assert url.startswith('https://')
        c.linkURL(url,(L,H-y-73,R,H-y),relative=0,thickness=0)
    rect(L,741,A,.6,RULE)
    tx(L,765,'主稿与本补篇的完整公式及复算代码一同保存在项目目录中。',10.5,'body',MUTED)
    book.footer(N+1,RUST)


def main():
    global c
    raw=(ROOT/'COMMON_POTENTIAL.md').read_text(encoding='utf-8')
    title,*contents=re.split(r'(?m)^## ',raw)
    sections=[chunk.strip().split('\n\n') for chunk in contents]
    assert len(sections)==N
    book.RUN_TITLE='非晶网络    /    固定对势补篇'
    book.VOLUME='2.0'
    book.TOC=0
    book.GROUPS=GROUPS
    book.INDEX=INDEX
    book.N=N
    book.PLOTS=PLOTS
    with tempfile.TemporaryDirectory(dir=TMP) as temp:
        dest=Path(temp)/TARGET.name
        c=p.c=r.c=book.c=Canvas(str(dest),pagesize=A4,pageCompression=1,initialFontName='body',invariant=0)
        c.setTitle(title.strip('# \n'))
        c.setAuthor('非晶网络研究项目')
        c.setCreator('Amorphous Rigidity | source/potential.py')
        c.setSubject('同一有限程光滑对势的力平衡与弹性不可辨识性')
        c.setKeywords('Isotropic ground states, multiwell potential, rigidity, force balance')
        c.showOutline()
        front(sections)
        for i,(header,*blocks) in enumerate(sections,1):
            assert header.startswith('%02d  '%i)
            book.page(i,header,blocks)
        bibliography()
        c.save()
        if r.BLACKLIST:
            raise ValueError(('Missing glyphs',r.BLACKLIST))
        dest.replace(TARGET)
    print(TARGET)


if __name__=='__main__':
    main()
