"""Rebuild three self-contained SVG animations for the README.

Run python animations.py using Python 3.10+, NumPy and SciPy. No JS,
web fonts, external images or sampled video. Curves are in physical units
or in the explicitly named angular clock. Unsupported animation leaves
the final state, and prefers-reduced-motion selects a static copy.
"""
from copy import deepcopy
from math import cos, pi, sin, sqrt
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import solve_ivp

OUT = Path(__file__).resolve().parent / 'figures'
OUT.mkdir(exist_ok=True)
PAPER, INK, MID, GRID = '#f6f9fa', '#122e44', '#4b6475', '#d6e1e6'
TEAL, RUST, WHITE = '#007a72', '#c54d1e', '#ffffff'
NAVY, MINT, GOLD, PALE, STEEL = '#102b40', '#50e3ca', '#ffc16a', '#d1e3ec', '#345268'


def num(x):
    if isinstance(x, str):
        return x
    return format(round(float(x), 3) or 0, 'g')


def tag(parent, kind, **attrs):
    return ET.SubElement(parent, kind, {k.replace('_','-'):num(v) for k,v in attrs.items()})


def text(g, x, y, value, size=19, color=INK, align='middle', bold=False, mono=False):
    family = 'DejaVu Sans Mono,monospace' if mono else 'DejaVu Sans,Arial,sans-serif'
    tag(g, 'text', x=x, y=y+size*.34, font_size=size, font_family=family, fill=color,
        text_anchor=align, font_weight=700 if bold else 400).text = value


def rect(g,x,y,w,h,c,r=0,**a):
    return tag(g,'rect',x=x,y=y,width=w,height=h,fill=c,rx=r,**a)


def line(g,x,y,u,v,c,w=1,dash='none',**a):
    return tag(g,'line',x1=x,y1=y,x2=u,y2=v,stroke=c,stroke_width=w,
               stroke_dasharray=dash,**a)


def dot(g,x,y,r,c,edge='none',w=0):
    return tag(g,'circle',cx=x,cy=y,r=r,fill=c,stroke=edge,stroke_width=w)


def path(g,pts,c,w=4,**a):
    d = 'M'+' '.join(num(x)+','+num(y) for x,y in pts)
    return tag(g,'path',d=d,fill='none',stroke=c,stroke_width=w,
               stroke_linecap='round',stroke_linejoin='round',**a)


def xy(x,y):
    return num(x)+' '+num(y)


class Scene:
    # Two holds make the reset unambiguous. All tracks share one clock.
    def __init__(self,title,desc,h,bg,seconds):
        self.seconds=seconds
        self.root=ET.Element('svg',xmlns='http://www.w3.org/2000/svg',
                             width='960',height=str(h),viewBox=f'0 0 960 {h}',
                             role='img')
        tag(self.root,'title').text=title
        tag(self.root,'desc').text=desc
        tag(self.root,'style').text=(
            '.still{display:none}@media (prefers-reduced-motion:reduce)'
            '{.motion{display:none}.still{display:inline}}')
        self.defs=tag(self.root,'defs')
        self.base=tag(self.root,'g')
        rect(self.base,0,0,960,h,bg,16)
        self.live=ET.SubElement(self.root,'g',{'class':'motion'})

    def clip(self,name,x,y,w,h):
        return rect(tag(self.defs,'clipPath',id=name),x,y,w,h,WHITE)

    def animate(self,target,attr,values,transform=None,discrete=False,ts=None):
        vals=[num(v) for v in values]
        if ts is None:
            ts=np.linspace(0,1,len(vals))
        # The clip/transform base values describe the final still.
        times=[0]+[.035+.84*t for t in ts]+[1]
        assert np.all(np.diff(times)>0)
        opts=dict(attributeName=attr,dur=f'{self.seconds}s',repeatCount='indefinite',
                  calcMode='discrete' if discrete else 'linear',
                  keyTimes=';'.join(f'{v:.7f}' for v in times),
                  values=';'.join([vals[0]]+vals+[vals[-1]]))
        if transform:
            opts['type']=transform
        tag(target,'animateTransform' if transform else 'animate',**opts)

    def move(self,g,pts):
        coords=[xy(x,y) for x,y in pts]
        group=tag(g,'g',transform='translate('+coords[-1]+')')
        self.animate(group,'transform',coords,'translate')
        return group

    def sweep(self,name,x0,x1,y,h):
        window=self.clip(name,x0-1,y,x1-x0+2,h)
        self.animate(window,'width',[1,x1-x0+2])
        return tag(self.live,'g',clip_path=f'url(#{name})')

    def save(self,name):
        # Static groups contain no SMIL nodes. Animated clipping paths become
        # unnecessary when displaying a fully traced graph.
        still=deepcopy(self.live)
        still.set('class','still')
        for node in still.iter():
            if node.get('clip-path','').startswith('url(#sweep'):
                node.attrib.pop('clip-path')
            for ch in list(node):
                if ch.tag in ('animate','animateTransform'):
                    node.remove(ch)
        self.root.append(still)
        ET.indent(self.root)
        p=OUT/(name+'.svg')
        ET.ElementTree(self.root).write(p,encoding='utf-8',xml_declaration=True)
        check = ET.parse(p)
        ids = [n.get('id') for n in check.iter() if 'id' in n.attrib]
        assert len(ids)==len(set(ids))
        for n in check.iter():
            if 'keyTimes' in n.attrib:
                times = [float(a) for a in n.get('keyTimes').split(';')]
                assert len(times)==len(n.get('values').split(';'))
                assert times[0]==0 and times[-1]==1 and min(np.diff(times))>0
        print(f'{p.name}: {p.stat().st_size:,} bytes')


def mass(scene,x,ys,color,name):
    # Orthographic helix with nine turns. Its endpoints track the weight.
    g=scene.live
    shading=tag(scene.defs,'radialGradient',id=name,cx='.31',cy='.23',r='.8')
    colors=(('#d9fff9','#35dbc2',TEAL,'#013940') if color==TEAL else
            ('#fff1c3','#ff9753',RUST,'#642111'))
    for offset,c in zip((0,.23,.66,1),colors):
        tag(shading,'stop',offset=offset,stop_color=c)
    line(g,x,85,x,97,INK,3)
    line(g,x,97,x+21,97,INK,3)
    anchor=tag(g,'g',transform=f'translate({x} 97)')
    scale=[xy(1,(y-130)/180) for y in ys]
    helix=tag(anchor,'g',transform=f'scale({scale[-1]})')
    scene.animate(helix,'transform',scale,'scale')
    for u,c in [(21,'#96adba'),(-21,'#27455a')]:
        d=' '.join(f'M {u} {y} C {u} {y+3} {-u} {y+7} {-u} {y+10}'
                   for y in range(0 if u>0 else 10,180,20))
        tag(helix,'path',d=d,fill='none',stroke=c,stroke_width=3.2,
            vector_effect='non-scaling-stroke',stroke_linecap='round')
    block=scene.move(g,[(x,y) for y in ys])
    path(block,[(21,-33),(0,-33),(0,-16)],INK,3)
    rect(block,-7,-28,14,9,INK,3)
    dot(block,0,0,24,f'url(#{name})')


Z=(6.9,11.5)


def pos(t,z):
    return (1+t/z)*np.sin(t/(1+t/z))


def last(z):
    m=int(z/pi)
    return m*pi*z/(z-m*pi)


def springs():
    s=Scene('Which spring crosses last?',
            'The faster-aging mass crosses zero twice, last at 70.29. '
            'The slower-aging mass crosses three times, last at 52.23.',480,PAPER,14)
    g=s.base
    X=lambda t:330+7.45*t
    Y=lambda a:264-30*a
    text(g,330,42,'Displacement',26,INK,'start',True)
    text(g,330,90,'Time →',18,MID,'start')
    rect(g,767,19,162,46,INK,12)
    text(g,800,42,'t =',22,WHITE,'start',mono=True)
    s.clip('clock',848,21,74,41)
    strip=tag(s.live,'g',clip_path='url(#clock)')
    ticks=np.arange(81)
    # Display the integer part of the shared time.
    clock=tag(strip,'g',transform='translate(0 -3840)')
    s.animate(clock,'transform',[xy(0,-48*t) for t in ticks],'translate',True)
    for t in ticks:
        text(clock,902,42+48*t,str(t),23,WHITE,'end',True,True)
    for a in (4,2,0,-2,-4):
        y=Y(a)
        line(g,X(0),y,X(80),y,MID if a==0 else GRID,1.6 if a==0 else 1)
        text(g,312,y,str(a).replace('-','−'),18,MID,'end')
    for v in range(0,81,20):
        line(g,X(v),116,X(v),422,GRID)
        text(g,X(v),447,str(v),18,MID)
    line(g,X(0),422,X(80),422,GRID,1.5)
    line(g,28,264,267,264,MID,1.6,'6 5')
    text(g,148,447,'Equilibrium at 0',17,MID)
    text(g,776,94,'Last crossings',18,MID,bold=True)
    guide=s.move(s.live,[(X(0),0),(X(80),0)])
    line(guide,0,115,0,422,'#9db0bb',1.5)
    traces=s.sweep('sweep1',X(0),X(80),110,316)
    t=np.linspace(0,80,401)
    for x,label,z,color in zip((85,209),('Faster','Slower'),Z,(TEAL,RUST)):
        text(g,x,32,label,23,color,bold=True)
        text(g,x,59,f'Z = {z:g}',17,MID)
        rect(g,x-46,79,92,11,INK,5)
        for dx in (-35,35):
            dot(g,x+dx,84.5,2.5,'#9bb1bb')
        y=Y(pos(t,z))
        assert y.min()>155 and y.max()<422
        mass(s,x,y,color,label)
        points=list(zip(X(t),y))
        path(g,points,color,3,opacity=.25)
        path(traces,points,color,4)
        u=X(last(z))
        line(g,u,160,u,264,color,1.6,'5 5',opacity=.7)
        rect(g,u-48,121,96,37,WHITE,9,stroke=color,stroke_width=2)
        text(g,u,140,f'{last(z):.2f}',21,color,bold=True)
        dot(g,u,264,6,WHITE,color,2)
        filled=tag(s.live,'g',opacity=1)
        s.animate(filled,'opacity',[0,1,1],discrete=True,ts=[0,last(z)/80,1])
        rect(filled,u-49,120,98,39,color,10)
        text(filled,u,140,f'{last(z):.2f}',21,WHITE,bold=True)
        dot(filled,u,264,6,color)
        dot(s.move(s.live,points),0,0,8,color,WHITE,2)
    s.save('last-crossings')


# Speed and direction, Theorem 2. Parameterizing by theta avoids forming
# t = exp(exp(exp(theta))). Terms in q are negligible once L exceeds 700.
def velocity(turns):
    theta = 2+2*pi*np.asarray(turns)
    L = np.exp(theta)
    q = np.exp(-L)
    a, b = 2*q/L**2, q/L
    return np.exp(2/L+1j*theta)*(1-a+1j*b)


def turning():
    s=Scene('A speed that settles, a direction that keeps turning',
            'The velocity vector draws closer to the unit circle. Its horizontal '
            'component changes sign four times over two turns of the angle.',434,NAVY,12)
    g=s.base
    text(g,181,39,'Velocity vector',23,WHITE,bold=True)
    for x,color,label in ((424,MINT,'Speed'),(606,GOLD,'Horizontal component')):
        dot(g,x,39,6,color)
        text(g,x+16,39,label,21,color,'start',True)
    cx,cy,r=182,216,108
    for deg in range(0,360,10):
        phi=deg*pi/180
        u,v=cos(phi),sin(phi)
        p=10 if deg%30==0 else 5
        line(g,cx+(r+2)*u,cy+(r+2)*v,cx+(r+p)*u,cy+(r+p)*v,STEEL,2)
    line(g,29,cy,335,cy,STEEL,1.5)
    line(g,cx,69,cx,363,STEEL,1.5)
    dot(g,cx,cy,r,'none','#698297',1.5).set('stroke-dasharray','5 5')
    text(g,181,395,'Dashed circle = unit speed',17,PALE)
    t=np.linspace(0,2,481)
    v=velocity(t)
    endx,endy=cx+r*v.real,cy-r*v.imag
    path(g,list(zip(endx,endy)),MINT,2.5,opacity=.36)
    # The projection joins the tip to the horizontal component.
    join=line(s.live,endx[-1],endy[-1],endx[-1],cy,GOLD,1.7,'4 5')
    for key,values in [('x1',endx),('y1',endy),('x2',endx)]:
        s.animate(join,key,values)
    bar=line(s.live,cx,cy,endx[-1],cy,GOLD,5)
    s.animate(bar,'x2',endx)
    dot(s.move(s.live,zip(endx,[cy]*len(t))),0,0,7,GOLD,NAVY,2)
    center=tag(s.live,'g',transform=f'translate({cx} {cy})')
    angle=-np.unwrap(np.angle(v))*180/pi
    arrow=tag(center,'g',transform=f'rotate({num(angle[-1])})')
    s.animate(arrow,'transform',angle,'rotate')
    length=r*abs(v)
    shaft=line(arrow,0,0,length[-1]-13,0,MINT,5)
    s.animate(shaft,'x2',length-13)
    head=s.move(arrow,zip(length,[0]*len(t)))
    tag(head,'path',d='M 0,0 L -21,-9 -16,0 -21,9 Z',fill=MINT)
    dot(s.live,cx,cy,6,WHITE,NAVY,1.5)
    X=lambda a:411+254*a
    Y=lambda a:cy-89*a
    for a in (1,0,-1):
        line(g,X(0),Y(a),X(2),Y(a),'#829aaa' if a==0 else STEEL,1.5)
        text(g,394,Y(a),str(a).replace('-','−'),18,PALE,'end')
    for z,tx in zip((0,.5,1,1.5,2),('0','½','1','1½','2')):
        line(g,X(z),84,X(z),341,STEEL)
        text(g,X(z),362,tx,18,PALE)
    text(g,665,401,'Turns of θ',19,PALE)
    line(s.move(s.live,[(X(0),0),(X(2),0)]),0,84,0,341,'#a7bdc9',1.5)
    trace=s.sweep('sweep2',X(0),X(2),73,281)
    for value,color in ((abs(v),MINT),(v.real,GOLD)):
        data=list(zip(X(t),Y(value)))
        path(g,data,color,3,opacity=.23)
        path(trace,data,color,4)
        dot(s.move(s.live,data),0,0,7.5,color,NAVY,2)
    s.save('turning-velocity')


def error_paths(turns):
    # Rotate coordinates by -1 radian to start with F=(1,0). Set u=theta-1.
    # dt/du=2(1+u). Both initial errors equal the same unit tangent.
    u=2*pi*turns
    def rhs(a,v):
        axis=np.array([cos(a),sin(a)])
        return -2*(1+a)*axis*(axis @ v)
    sol=solve_ivp(rhs,(0,u[-1]),[0,1],t_eval=u,method='DOP853',
                  rtol=1.e-11,atol=1.e-13)
    assert sol.success
    return sol.y[0]+1j*sol.y[1],1j*np.exp(1j*u),.5/(1+u)


def meter(s,x,y,label,value,color,name):
    # The readouts round to hundredths. Only change glyphs when necessary.
    text(s.base,x,y,label,19,MID,'start',True)
    rect(s.base,x+83,y-6,221,12,'#dfe8ec',6)
    if np.max(value)>0:
        bar=rect(s.live,x+83,y-6,221*value[-1],12,color,6)
        if np.ptp(value)>1.e-9:
            s.animate(bar,'width',221*value)
    levels=np.rint(100*value).astype(int)
    if levels.min()==levels.max():
        text(s.base,x+389,y,f'{levels[0]/100:.2f}',21,color,'end',True,True)
        return
    idx=np.unique(np.r_[0,np.flatnonzero(np.diff(levels))+1,len(value)-1])
    s.clip(name,x+310,y-15,90,30)
    viewport=tag(s.live,'g',clip_path=f'url(#{name})')
    strip=tag(viewport,'g',transform=f'translate(0 {-36*levels[-1]})')
    s.animate(strip,'transform',[xy(0,-36*levels[i]) for i in idx],
              'translate',True,idx/(len(value)-1))
    for j in np.unique(levels):
        text(strip,x+389,y+36*j,f'{j/100:.2f}',21,color,'end',True,True)


def noise():
    s=Scene('A vanishing input can sustain a unit error',
            'Two equal initial errors with the same rotating measurement direction. '
            'The unforced error shrinks. With noise of magnitude one over twice '
            'the square root of one plus time, the other error stays at unit length.',
            476,PAPER,13)
    g=s.base
    line(g,480,25,480,451,GRID,1.6)
    turns=np.linspace(0,2,601)
    clean,noisy,w=error_paths(turns)
    cy,r=204,128
    for cx,z,noise_level,title,color,key in (
            (240,clean,0*w,'Clean measurement',TEAL,'clean'),
            (720,noisy,w,'Fading noise',RUST,'noisy')):
        text(g,cx,35,title,25,INK,bold=True)
        line(g,cx-r-16,cy,cx+r+16,cy,GRID)
        line(g,cx,cy-r-16,cx,cy+r+16,GRID)
        dot(g,cx,cy,r/2,'none',GRID,1.5)
        dot(g,cx,cy,r,'none','#bcced7',2)
        # Dashed observation direction, solid error arrow. The path
        # is revealed by the actual cumulative distance of the sampled data.
        pts=list(zip(cx+r*z.real,cy-r*z.imag))
        base=tag(s.live,'g',transform=f'translate({cx} {cy})')
        axis=tag(base,'g',transform='rotate(-720)')
        s.animate(axis,'transform',[0,-720],'rotate')
        line(axis,-159,0,159,0,'#8297a6',2.3,'7 6')
        dot(axis,159,0,4.5,'#8297a6')
        length=np.r_[0,np.cumsum(abs(np.diff(z)))*r]
        track=path(s.live,pts,color,4,stroke_dasharray=f'{num(length[-1]+2)} {num(length[-1]+2)}',
                   stroke_dashoffset=0,opacity=.74)
        s.animate(track,'stroke-dashoffset',np.maximum(0,length[-1]+2-length))
        # A small padding covers path-length rounding at the closed endpoint.
        ray=line(s.live,cx,cy,pts[-1][0],pts[-1][1],color,3)
        s.animate(ray,'x2',cx+r*z.real)
        s.animate(ray,'y2',cy-r*z.imag)
        dot(s.live,cx,cy,5,INK,WHITE,1.5)
        dot(s.move(s.live,pts),0,0,10,color,WHITE,2.5)
        meter(s,cx-192,387,'Noise',noise_level,MID,'w'+key)
        meter(s,cx-192,432,'Error',abs(z),color,'x'+key)
    s.save('fading-noise')


def check():
    # Compare the closed forms with independent integration in physical time.
    for z in Z:
        grid=np.linspace(0,80,501)
        sol=solve_ivp(lambda t,y:(y[1],-y[0]/(1+t/z)**4),(0,80),(0,1),
                      method='DOP853',t_eval=grid,rtol=1.e-11,atol=1.e-13)
        assert sol.success and max(abs(sol.y[0]-pos(grid,z)))<1.e-8
        assert abs(pos(last(z),z))<1.e-11
        assert (int(z/pi)+1)*pi>z
    assert last(Z[0])>last(Z[1]) and Z[0]<Z[1]
    v=velocity(np.linspace(0,2,481))
    assert np.count_nonzero(np.diff(np.sign(v.real)))==4
    assert 1<abs(v[-1])<1.00001
    # Independent complex-step check of x'(t)=f+df/du with u=log(t).
    # Differentiate each real component before combining into a complex vector.
    for theta in (2., 2.2, 2.6, 3.0, 4.1):
        u=np.exp(np.exp(theta))
        def f(a):
            L=np.log(a)
            return np.exp(2/L)*np.array([np.cos(np.log(L)),np.sin(np.log(L))])
        vel=f(u)+f(u+1.e-20j*u).imag/(1.e-20*u)
        assert abs(velocity((theta-2)/(2*pi))-complex(*vel))<1.e-12
    turns=np.linspace(0,2,601)
    clean,noisy,w=error_paths(turns)
    assert np.max(np.diff(abs(clean)))<1.e-11 and abs(clean[-1])<.3
    assert max(abs(abs(noisy)-1))<1.e-12 and w[-1]<.04
    def noisy_rhs(t,y):
        theta=sqrt(1+t)
        axis=np.array([cos(theta-1),sin(theta-1)])
        return axis*(-axis@y-.5/theta)
    grid=(1+2*pi*turns)**2-1
    sol=solve_ivp(noisy_rhs,(0,grid[-1]),(0,1),t_eval=grid,method='DOP853',
                  rtol=1.e-11,atol=1.e-13)
    assert sol.success and np.max(abs(sol.y[0]+1j*sol.y[1]-noisy))<1.e-8
    print('Physical-time, last-crossing and projection checks passed.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so that assertions are active.')
    check()
    springs()
    turning()
    noise()
