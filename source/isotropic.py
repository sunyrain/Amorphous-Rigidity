"""Build the second proof manuscript, including its vector line drawings.

Run python3 source/isotropic.py. Body, formulas and references come from the
matching Markdown files. No mathematical constants are inferred from artwork.
"""
import re
import tempfile
from math import cos, sin, atan2
from pathlib import Path

import proofs as p
import render as r
from proofs import (ROOT, OUT, TMP, A, L, W, R, H, A4, Canvas, HexColor,
                    tx, rect, link, weight, paragraph, layout,
                    TEAL, BLUE, PLUM, RUST, INK, DARK, BG, MUTED, RULE, PALE,
                    line, dot, center, caption, table, TAN, OFF)


TARGET=OUT/'非晶网络-各向同性下的弹性与秩-深入证明.pdf'
GROUPS=[('主定理与模型',TEAL,'#E5F2ED'),('三维连接',BLUE,'#E8F1F9'),
        ('随机材料',PLUM,'#F3EBF0'),('能量与零模',RUST,'#F9EEE4'),
        ('承载下界',TEAL,'#E5F2ED'),('试验上界',BLUE,'#E8F1F9'),
        ('同时实现',PLUM,'#F3EBF0'),('识别与尺度',TEAL,'#E5F2ED'),
        ('核验与边界',RUST,'#F9EEE4')]
INDEX=[0]*4+[1]*6+[2]*5+[3]*5+[4]*4+[5]*5+[6]*5+[7]*8+[8]*2
N=len(INDEX)
DATE='2026.12.19'
RUN_TITLE='非晶网络    /    各向同性加强版'
VOLUME='2.0'
TOC=-1


def arrow(x,y,u,v,col,wd=1.15,sz=5):
    line(x,y,u,v,col,wd)
    t=atan2(v-y,u-x)
    for j in (-1,1):
        line(u,v,u-sz*cos(t+.55*j),v-sz*sin(t+.55*j),col,wd)


def poly(points, col, wd=1.15):
    for (x,y),(u,v) in zip(points,points[1:]):
        line(x,y,u,v,col,wd)


def patch(points,fill,edge=None):
    p=c.beginPath()
    p.moveTo(points[0][0],H-points[0][1])
    for x,y in points[1:]:
        p.lineTo(x,H-y)
    p.close()
    c.setFillColor(HexColor(fill))
    if edge is not None:
        c.setLineWidth(.65)
        c.setStrokeColor(HexColor(edge))
    c.drawPath(p,stroke=int(edge is not None),fill=1)


def block(x,y,w,h,d,hue,shade,edge,dx=None):
    a=d*1.4 if dx is None else dx
    patch([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],hue,edge)
    patch([(x,y),(x+a,y-d),(x+w+a,y-d),(x+w,y)],shade,edge)
    patch([(x+w,y),(x+w+a,y-d),(x+w+a,y+h-d),(x+w,y+h)],shade,edge)


def cover():
    c.bookmarkPage('section0')
    c.addOutlineEntry('结论与阅读入口','section0',level=0)
    rect(0,0,W,H,DARK)
    tx(L,54,'非晶网络      /      数学物理',10.3,'bold',PALE)
    tx(R,54,'2.0     /     '+DATE,11,'Times-Roman',PALE,True)
    tx(L-1,127,'已知压缩性质，',34,'head','#FFF6E6')
    tx(L-1,181,'剪切还能差多少？',34,'head','#FFF6E6')
    tx(L,226,'相同有限阶结构数据下的各向同性弹性与刚性秩',14,'bold',PALE)
    rect(L,259,A,.6,'#507573')
    # Two diagrams of the same end contacts. Colour follows the load path.
    for k in range(2):
        x=L+15+259*k
        y=350
        center(x+103,y-55,'主路直通' if k==0 else '绕路传力',12,'bold',OFF)
        for end in (x,x+204):
            rect(end-2,y-15,4,66,'#97B5B2')
        X=x+29
        poly([(X,y),(X-12,y+12),(X-12,y+77),(X+70,y+77),
              (X+70,y+55),(X,y+55),(X,y+36)],'#658A8A' if k==0 else TAN,2.5)
        for j in range(5):
            xx=X+j*33
            for yi in (0,36):
                dot(xx,y+yi,OFF,3)
            if j<4:
                swapped=j in ((1,2) if not k else (1,))
                for t in (0,1):
                    active=((sum(a<j for a in ((1,2) if not k else (1,)))+k)%2==t)
                    line(xx+2,y+36*t,xx+32,y+36*(t^swapped),
                         TAN if active else '#709898',2.3)
        line(x,y,X,y,TAN,2.3)
        line(X+132,y,x+204,y,TAN,2.3)
        center(x+102,464,'偶数次交换' if not k else '奇数次交换',10,'body',PALE)
    rect(L,497,A,.6,'#507573')
    items=[
       (1,'相同的结构数据允许体积模量、剪切模量和秩分别变化。'),
       (36,'单一物种和单一距离截断也能实现这种分离。'),
       (39,'小窗内完全同分布，大窗中的剪切响应可以区分。')]
    for j,(i,label) in enumerate(items):
        y=539+j*39
        tx(L,y,'%02d'%i,13.6,'Times-Bold',TAN)
        tx(L+34,y,label,12.3,'body',OFF)
        link(i,L,y-22,A,31)
    rect(L,657,A,.7,'#507573')
    tx(L,700,'阅读目录',14,'bold',TAN)
    arrow(L+70,696,L+92,696,TAN,1.3,6)
    link(-1,L,677,116,36)
    tx(R,700,'文献与方法出处',11,'bold',PALE,True)
    link(N+1,R-106,681,106,27)
    tx(L,753,'研究定义 0.1   /   各向同性加强版   /   数学证明稿',10.7,'bold',PALE)
    tx(L,780,'无预应力、单位刚度的中心力网络。尚未经独立同行评审。',10.5,'body',PALE)
    c.showPage()


def index(sections):
    c.bookmarkPage('section-1')
    c.addOutlineEntry('全书目录','section-1',level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,TEAL)
    tx(L,47,'非晶网络    /    各向同性加强版',9.5,'bold',TEAL)
    tx(R,47,'点击标题跳转',9.6,'body',MUTED,True)
    tx(L,96,'阅读目录',25,'head',DARK)
    tx(L+133,95,'每节一页。页脚编号为节号。',10.6,'body',MUTED)
    for j,(header,*_) in enumerate(sections):
        group,ac,wash=GROUPS[INDEX[j]]
        x=L+(j//22)*260
        y=139+(j%22)*27.3
        if (j%22==0) or INDEX[j]!=INDEX[j-1]:
            rect(x,y-18,240,.6,ac)
        tx(x,y,'%02d'%(j+1),12,'Times-Bold',ac)
        tx(x+25,y,header.split('  ',1)[1],11.2,'body',INK)
        link(j+1,x,y-16,242,24)
    rect(L,755,A,.6,RULE)
    tx(L,783,'回到封面',10.5,'bold',TEAL)
    link(0,L,763,100,30)
    tx(R,783,'文献与方法出处',10.5,'bold',TEAL,True)
    link(N+1,R-105,763,105,30)
    c.showPage()


def box_diagram(top):
    x=L+82
    y=top+45
    block(x,y,129,53,29,'#CBE5DF','#E0EFEC','#53978D')
    for a,b,u,v,label in [(x-6,y+60,x+150,y+60,'K'),(x-6,y+60,x-6,y-28,'G'),
                            (x+130,y+52,x+186,y+12,'r')]:
        arrow(a,b,u,v,INK,1)
        tx(u+(4 if label!='G' else -14),v+3,label,13,'Times-Italic',INK)
    dot(x+80,y+34,TEAL,3.3)
    dot(x+80,y+11,RUST,3.3)
    line(x+80,y+11,x+80,y+34,DARK,1.4)
    tx(L+297,top+37,'取值范围示意',11.5,'bold',TEAL)
    tx(L+297,top+62,'保持 K 和 r 不变，沿竖线取值。',10.8,'body',INK)
    tx(L+297,top+84,'纵向两端给出不同的剪切模量。',10.8,'body',INK)
    caption(top+133,'同一个长方体内，三个量的任意组合均可实现。图中比例不代表测量数值。')


def gates(top):
    for i,(label,length,state) in enumerate([('常规连接',.62,1),('00 接口',1.10,0),('11 接口',1.10,1)]):
        x=L+(i+.5)*A/3
        center(x,top+11,label,10.5,'bold',BLUE if state else RUST)
        left=x-37*length; right=x+37*length; y=top+47
        P=[(-9,5),(1,-11),(9,7),(0,1)]
        if state:
            for a,b in P:
                for u,v in P:
                    line(left+a,y+b,right+u,y+v,'#ABCCCA',.45)
        for base in (left,right):
            for a,b in P:
                for u,v in P:
                    line(base+a,y+b,base+u,y+v,INK,.55)
                dot(base+a,y+b,TEAL if state else RUST,2.2)
        center(x,top+79,'%.2f'%length,11.5,'Times-Bold',INK)
    caption(top+103,'同一接口间距 1.10，在 00 与 11 两种物种安排下分别断开和接通。')


def route(top):
    for panel in range(2):
        x=L+16+panel*255
        y=top+28
        center(x+105,top+11,'偶串，主路连通' if not panel else '奇串，绕路连通',10.8,'bold',TEAL if not panel else RUST)
        u=x+44
        poly([(u,y),(x+14,y),(x+14,y+78),(x+114,y+78),(x+114,y+56),
              (u,y+56),(u,y+32)],RUST if panel else '#93ADAF',1.9)
        arr=(1,0,1,0) if not panel else (1,0,0,0)
        for i in range(5):
            for pos in (0,1):
                a=u+36*i
                b=y+pos*32
                if i<4:
                    k=(sum(arr[:i])+panel)%2
                    line(a,b,a+36,y+32*(pos^arr[i]),TEAL if k==pos else '#9BA9B1',1.9)
                dot(a,b,DARK,2.6)
        for xx,yy,label in [(u-18,y-3,'A'),(u-18,y+37,'B'),(u+151,y+4,"A'"),(u+151,y+36,"B'")]:
            tx(xx,yy,label,11,'Times-Italic',INK)
    caption(top+128,'线条表示连接关系。橙色绕路在奇串时接入承载路径，灰色支路仍固接。')


def ranks(top):
    for i in range(2):
        x=L+23+i*A/2
        y=top+37
        center(x+96,top+11,'偶串，留一个转动' if not i else '奇串，两支均有固接',10.6,'bold',TEAL)
        for xx in (x,x+192):
            rect(xx-3,y-8,6,52,'#C9D7D6')
            rect(xx-4,y-4,8,8,DARK)
        line(x,y,x+192,y+35*i,BLUE,2)
        line(x,y+35,x+192,y+35*(1-i),RUST,2)
        for xx in (x,x+192):
            dot(xx,y+35,RUST,4,True)
        if not i:
            for z in (0,12,24,36,48,60):
                line(x+69+z,y+43,x+74+z,y+43,RUST,1)
    caption(top+109,'方块表示与主路固接，空心圆表示单点铰。交叉的两条线在空间中互不接触。')


def mirror(top):
    labels=[True,True,False,False,False,False,False,False]
    for j,seq in enumerate((labels+labels[::-1],labels+labels[::-1])):
        for i,active in enumerate(seq):
            x=L+53+12*(16*j+i)
            rect(x,top+32,10,30,TEAL if active else '#D7E5E4')
        for x in (L+52+96*(2*j+1),):
            line(x,top+23,x,top+71,PLUM,1)
            center(x,top+14,'反射中心',9.6,'body',PLUM)
    caption(top+93,'每 16 排中有 4 排直通。深色排关于周期中线对称。')


def anchor(top):
    x=L+96
    y=top+86
    patch([(L+10,y),(L+207,y),(L+207,y+19),(L+10,y+19)],'#D1E4DD')
    line(L+10,y,L+207,y,DARK,1.2)
    dot(x,y,DARK,2.6)
    tx(x+8,y+13,'x',11,'Times-Italic',INK)
    tri=[(x,y-20),(x+77,y-20),(x+31,y-39),(x,y-80)]
    for i,pt in enumerate(tri):
        for qt in tri[i+1:]:
            line(*pt,*qt,BLUE,.8)
    for i,(a,b) in enumerate(tri):
        dot(a,b,BLUE,4,True)
        dot(a+(-1)**i,b-1,BLUE,2)
    arrow(x-21,y-3,x-21,y-54,TEAL)
    tx(x-33,y-34,'n',11,'Times-Italic',TEAL)
    tx(L+245,top+22,'外部四点',11.7,'bold',TEAL)
    tx(L+245,top+48,'四个点离目标各不到 0.0021。',10.7,'body',INK)
    tx(L+245,top+70,'它们构成非退化四面体。',10.7,'body',INK)
    tx(L+245,top+92,'邻近原子的位移可与其刚体运动比较。',10.7,'body',INK)
    caption(top+130,'局部示意。绿色区域是块内，四个锚点都在外部。')


def tube(top):
    y=top+48
    line(L+21,y,R-21,y,'#8FADAC',.7)
    offsets=(0,-3,7,8,-3,5,-12,-7,4,-2,11,4,8,-6,7,6,0)
    X=[L+24+j*(A-48)/16 for j in range(17)]
    for i,x in enumerate(X):
        yy=y+offsets[i]
        if i:
            line(X[i-1],y+offsets[i-1],x,yy,TEAL,1.65)
        line(x,y,x,yy,'#B9C8C8',.8)
        dot(x,y,'#879999',1.5)
        dot(x,yy,TEAL,2.8)
    for x in [X[0],X[-1]]:
        line(x,top+14,x,top+84,BLUE,1.4)
    arrow(X[5],top+15,X[9],top+15,INK)
    tx(X[9]+8,top+18,'v',12,'Times-Italic',INK)
    caption(top+108,'实际站位可以偏离参考直线。沿参考方向投影时，各站自身的刚体转动项严格消去。')


def quadrature(top):
    for k in range(2):
        x=L+42+242*k
        y=top+6
        w=164
        ht=92
        patch([(x,y),(x+w,y),(x+w,y+ht),(x,y+ht)],'#E1EDE8',TEAL)
        rect(x+w/4,y+ht/4,w/2,ht/2,'#FFFFFF')
        for i in range(8):
            for j in range(8):
                a=x+w/4+(i+.5)*w/16
                b=y+ht/4+(j+.5)*ht/16
                if j in [0,3,4,7]:
                    dot(a,b,TEAL if not k else BLUE,1.85)
                elif not k:
                    dot(a,b,'#A1B4B0',1.2)
        line(x+w/2,y,x+w/2,y+ht,'#779994',.4)
        line(x,y+ht/2,x+w,y+ht/2,'#779994',.4)
        dot(x+w/2,y+ht/2,RUST,2.8)
    caption(top+119,'每片选中央一半边长的区域。右图保留直通路，橙点为加权中心，恰在片心。')


def bend(top):
    for i in range(2):
        x=L+15+i*253
        center(x+111,top+10,'只有横向平移' if not i else '横向平移加局部转动',10.7,'bold',TEAL)
        P0=P1=None
        for j in range(13):
            t=j/12
            q=x+10+205*t
            w=top+87-48*t*t*(3-2*t)
            dx=6*t*(1-t)*48/205*10*i
            p0=(q-dx,w-10)
            p1=(q+dx,w+10)
            if j!=0:
                line(*P0,*p0,'#85B1A7',1.3)
                line(*P1,*p1,'#85B1A7',1.3)
            line(*p0,*p1,TEAL if i else RUST,1.35)
            P0,P1=p0,p1
    caption(top+121,'弯曲试验示意。右图把横截面的一阶转动也赋给实际原子。')


def rect_map(top):
    x=L+78
    y=top+26
    w,h=142,79
    patch([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],'#F0E6F0',PLUM)
    line(x,y,x+w,y,TEAL,1.7)
    line(x,y+h,x+w,y+h,TEAL,1.7)
    center(x+w/2,y-10,'剪切高于目标',10.2,'bold',TEAL)
    center(x+w/2,y+h+17,'剪切低于目标',10.2,'bold',TEAL)
    center(x-40,y+h/2+4,'压缩低',10.3,'bold',PLUM)
    center(x+w+40,y+h/2+4,'压缩高',10.3,'bold',PLUM)
    dot(x+77,y+32,DARK,3.4)
    tx(L+305,top+37,'二维介值条件',11.5,'bold',PLUM)
    tx(L+305,top+63,'任给区间内的模量对，',10.9,'body',INK)
    tx(L+305,top+86,'内部至少有一个参数点实现。',10.9,'body',INK)
    tx(L+305,top+109,'不需要严格单调或一一对应。',10.9,'body',INK)


def scale(top):
    x=L+20; y=top+40
    widths=[122,163,A-351]
    for i,(title,col) in enumerate([('完整构型同分布',TEAL),('界之间的范围',MUTED),('剪切可区分',RUST)]):
        w=widths[i]
        center(x+w/2,y-14,title,10.5,'bold',col)
        rect(x,y,w,5,col if i!=1 else '#CBDAD8')
        if i<2:
            line(x+w,y-3,x+w,y+9,INK,.8)
            center(x+w,y+25,'c m' if not i else 'C m',11.3,'Times-Italic',INK)
        x+=w
    arrow(x,y+2.5,x+22,y+2.5,INK,1)
    tx(x+26,y+6,'T',12,'Times-Italic',INK)
    caption(top+94,'示意轴不按比例绘制。两个阈值之间没有假定单一的临界尺寸。')


def ranks_table(top):
    table(top,['交换次数','开关串数','原子数','键数','自由列数','秩'],
          [('偶数','8','746','5681','2214','2213'),('奇数','8','746','5681','2214','2214')],
          [A/6]*6)
    caption(top+83,'固定两端各四个原子。所有 16 个样件均由整数消元复核。')


PLOTS={1:(140,box_diagram),4:(111,gates),6:(136,route),8:(118,ranks),
       9:(103,mirror),18:(136,anchor),21:(119,tube),22:(129,quadrature),
       25:(134,bend),32:(136,rect_map),39:(101,scale),43:(94,ranks_table)}


def footer(i,ac):
    rect(L,792,A,.55,RULE)
    tx(L,810,'返回目录',9.1,'bold',ac)
    link(TOC,L,796,52,20)
    tx(L+82,810,DATE,9.3,'Times-Roman',MUTED)
    tx(R,810,('第 %02d 节     /     共 %02d 节'%(i,N) if i<=N else '文献与方法出处'),9.3,
       'body',MUTED,True)
    c.showPage()


def page(i,header,blocks):
    group,ac,wash=GROUPS[INDEX[i-1]]
    c.bookmarkPage('section'+str(i))
    c.addOutlineEntry(header,'section'+str(i),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,ac)
    tx(L,46,RUN_TITLE,9.5,'bold',ac)
    tx(R,46,group+'     /     '+VOLUME,9,'body',MUTED,True)
    tx(L,91,'%02d'%i,20,'Times-Bold',ac)
    title=header.split('  ',1)[1]
    tx(L+39,91,title,min(23.7,(A-41)/len(title)),'head',DARK)
    fig,fn=PLOTS.get(i,(0,None))
    limit=772-fig-(14 if fig else 0)
    for step in range(33):
        z=13.2-step*.1
        dy=1.55*z
        space=6.75
        if layout(blocks,ac,wash,z,dy,space)<limit:
            break
    if z<10.1:
        raise ValueError(('Text too long',i,z))
    while dy<1.78*z and layout(blocks,ac,wash,z,dy+.2,space)<limit:
        dy+=.2
    while space<12 and layout(blocks,ac,wash,z,dy,space+.25)<limit:
        space+=.25
    bottom=layout(blocks,ac,wash,z,dy,space,True)
    assert bottom<=limit+1
    print('Section %02d | font %.2f | bottom %.1f | fig %d'%(i,z,bottom,fig))
    if fig:
        top=(bottom+772-fig+14)/2
        line(L,top-7,R,top-7)
        fn(top)
    footer(i,ac)


def bibliography():
    c.bookmarkPage('section'+str(N+1))
    c.addOutlineEntry('文献与方法出处','section'+str(N+1),level=0)
    rect(0,0,W,H,BG)
    rect(L,26,A,1.35,TEAL)
    tx(L,46,RUN_TITLE,9.5,'bold',TEAL)
    tx(R,46,'附录     /     点击条目打开原文',9,'body',MUTED,True)
    tx(L,89,'文献与方法出处',23.7,'head',DARK)
    rows=re.split(r'(?m)^## ',(ROOT/'research'/'isotropic-references.md').read_text(encoding='utf-8'))[1:]
    assert len(rows)==10
    for i,row in enumerate(rows):
        title,who,item,note=row.strip().split('\n\n')
        y=108+i*67.25
        rect(L,y,A,.55,RULE)
        tx(L,y+23,title[:2],12,'Times-Bold',RUST)
        tx(L+32,y+23,title[4:],12.1,'bold',TEAL)
        tx(L+32,y+41,who,9.3,'body',MUTED)
        tx(L+32,y+59,note,10.4,'body',INK)
        url=item.split('](',1)[1][:-1]
        assert url.startswith('https://')
        c.linkURL(url,(L,H-y-65,R,H-y),relative=0,thickness=0)
    footer(N+1,TEAL)


def main():
    global c
    raw=(ROOT/'ISOTROPIC.md').read_text(encoding='utf-8')
    title,*contents=re.split(r'(?m)^## ',raw)
    sections=[chunk.strip().split('\n\n') for chunk in contents]
    assert len(sections)==N
    with tempfile.TemporaryDirectory(dir=TMP) as temp:
        dest=Path(temp)/TARGET.name
        c=p.c=r.c=Canvas(str(dest),pagesize=A4,pageCompression=1,initialFontName='body',invariant=0)
        c.setTitle(title.strip('# \n'))
        c.setAuthor('非晶网络研究项目')
        c.setCreator('Amorphous Rigidity | source/isotropic.py')
        c.setSubject('有限阶关联与各向同性弹性、秩密度的联合可辨识性')
        c.setKeywords('Isotropy, elasticity, generic rigidity, finite correlations, inverse problems')
        c.showOutline()
        cover()
        index(sections)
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
