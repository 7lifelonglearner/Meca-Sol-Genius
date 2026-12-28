import os
import numpy as np, cairocffi as cairo, math
from scipy.spatial import Voronoi
from PIL import Image
S=512
ICI=os.path.dirname(os.path.abspath(__file__))+'/'
def hexc(h): h=h.lstrip('#'); return tuple(int(h[i:i+2],16)/255 for i in(0,2,4))
def mix(a,b,t): return tuple(x*(1-t)+y*t for x,y in zip(a,b))
def poisson(r,rng,tries=30,S=S,existing=None):
    pts=[] if existing is None else list(existing)
    n=int(S*S/(r*r)*1.6)*tries//10
    cell=r; G={}
    def key(p): return (int(p[0]//cell)%int(math.ceil(S/cell)),int(p[1]//cell)%int(math.ceil(S/cell)))
    N=int(math.ceil(S/cell))
    out=[]
    for _ in range(n):
        p=rng.random(2)*S; k=key(p); ok=True
        for i in(-2,-1,0,1,2):
            for j in(-2,-1,0,1,2):
                for q in G.get(((k[0]+i)%N,(k[1]+j)%N),()):
                    d=np.abs(p-q); d=np.minimum(d,S-d)
                    if d[0]*d[0]+d[1]*d[1]<r*r: ok=False;break
                if not ok:break
            if not ok:break
        if ok: G.setdefault(k,[]).append(p); out.append(p)
    return np.array(out)
def cells(pts,stretch=(1,1)):
    al=np.concatenate([pts+np.array([i,j])*S for i in(-1,0,1) for j in(-1,0,1)])
    v=Voronoi(al*np.array(stretch)); n=len(pts); off=4*n
    for k in range(off,off+n):
        reg=v.regions[v.point_region[k]]
        yield v.vertices[reg]/np.array(stretch), al[k]
def chaikin(P,n=2):
    for _ in range(n):
        Q=np.roll(P,-1,0); P=np.stack([P*.75+Q*.25,P*.25+Q*.75],1).reshape(-1,2)
    return P
def new(bg):
    s=cairo.ImageSurface(cairo.FORMAT_ARGB32,S,S); c=cairo.Context(s); c.set_source_rgb(*hexc(bg)); c.paint(); return s,c
def poly(c,P):
    c.move_to(*P[0]); [c.line_to(*p) for p in P[1:]]; c.close_path()
def wrap(c,f,P,pad=0):
    mn=P.min(0)-pad; mx=P.max(0)+pad
    for i in(-1,0,1):
        for j in(-1,0,1):
            d=np.array([i*S,j*S])
            if mx[0]+d[0]>=0 and mn[0]+d[0]<=S and mx[1]+d[1]>=0 and mn[1]+d[1]<=S: c.save(); c.translate(*d); f(); c.restore()
def grains(c,pts,cols,rng,shrink=.86,rnd=2,shade=True,jit=.10,edge=None,spec=True):
    for P,ce in cells(pts):
        cen=P.mean(0); k=shrink*(1+rng.uniform(-.09,.05)); Q=cen+(P-cen)*k
        if jit: Q=Q+rng.normal(0,1,Q.shape)*jit*np.linalg.norm(P-cen,axis=1).mean()*.35
        Q=chaikin(Q,rnd); col=hexc(cols[rng.integers(len(cols))]); t=rng.uniform(-.12,.12)
        col=mix(col,(1,1,1) if t>0 else (0,0,0),abs(t)); r=np.linalg.norm(Q-cen,axis=1).mean()
        def f():
            poly(c,Q)
            if shade:
                g=cairo.RadialGradient(cen[0]-r*.35,cen[1]-r*.4,r*.1,cen[0],cen[1],r*1.25)
                g.add_color_stop_rgb(0,*mix(col,(1,1,1),.16)); g.add_color_stop_rgb(1,*mix(col,(0,0,0),.20)); c.set_source(g)
            else: c.set_source_rgb(*col)
            c.fill_preserve() if edge else c.fill()
            if edge: c.set_source_rgba(*hexc(edge),.55); c.set_line_width(1.2); c.stroke()
        wrap(c,f,Q)
def save(s,name):
    a=np.frombuffer(s.get_data(),np.uint8).reshape(S,S,4)[:,:,[2,1,0]].copy(); im=Image.fromarray(a); im.save(ICI+f'{name}.png'); im.save(ICI+f'{name}.webp',quality=58,method=6)
R=np.random.default_rng
# 0 terre végétale : mottes sombres, racines
def humus():
    r=R(1); s,c=new('#1f150e'); grains(c,poisson(17,r),['#4b3322','#3d291b','#573c28','#46301f','#5f4630'],r,.88,2,jit=.25)
    for _ in range(26):
        x,y=r.random(2)*S; a=r.uniform(1.0,2.2); P=[(x,y)]
        for _ in range(r.integers(14,40)): a+=r.normal(0,.28); a=a*.97+1.57*.03; x+=math.cos(a)*7; y+=math.sin(a)*7; P.append((x,y))
        P=np.array(P); w=r.uniform(1,3.2)
        def f(P=P,w=w):
            c.set_line_cap(1); c.move_to(*P[0]); [c.line_to(*p) for p in P[1:]]; c.set_source_rgba(*hexc('#a58a62'),.8); c.set_line_width(w); c.stroke()
        wrap(c,f,P,4)
    save(s,'t0')
# 1 sable sec : grains arrondis, vides d'air
def sable():
    r=R(2); s,c=new('#5d4218'); grains(c,poisson(27,r),['#d9a441','#e3b65a','#c98f2c','#e8c477','#d29a3a','#b97f25','#efd9a4'],r,.90,3,jit=.08); save(s,'t1')
# 2 remblai latéritique compacté : granulométrie étalée
def laterite():
    r=R(3); s,c=new('#4a190b')
    big=poisson(62,r); al=[]
    fine=poisson(13,r)
    d=np.abs(fine[:,None]-big[None]); d=np.minimum(d,S-d); keep=(np.hypot(d[...,0],d[...,1]).min(1)>26)
    pts=np.concatenate([big,fine[keep]])
    grains(c,pts,['#a23c1c','#b54a26','#8c2f14','#c0592f','#9a3719','#7b2811','#c97a45'],r,.93,1,jit=.12); save(s,'t2')
# 3 sable saturé : grains clairs, vides pleins d'eau
def sature():
    r=R(4); s,c=new('#1d6f94'); g=cairo.LinearGradient(0,0,S,S)
    grains(c,poisson(34,r),['#d8cfae','#cbbf98','#e2dac0','#bfb189','#d2c49a'],r,.80,3,jit=.08); save(s,'t3')
# 4 limon : grains fins et chaînes de forces
def limon():
    r=R(5); s,c=new('#3f3120'); pts=poisson(21,r); grains(c,pts,['#97764a','#876840','#a58455','#8f6f45','#7b5d38'],r,.92,3,jit=.05)
    # chaînes de contact : cheminement surtout vertical, de grain en grain, refermé sur la tuile
    c.set_line_cap(1); c.set_line_join(1)
    for x0 in np.arange(24,S-20,82):
        P=[]; n=22
        for i in range(n):
            tgt=np.array([x0+22*math.sin(2*math.pi*i/n*1)+9*math.sin(2*math.pi*(3*i/n+x0)),i*S/n]); d=(pts-tgt+S/2)%S-S/2; j=np.hypot(d[:,0],d[:,1]).argmin(); P.append(tgt+d[j])
        P.append(P[0]+np.array([0,S])); P=np.array(P); w=r.uniform(2.5,5.5)
        def f(P=P,w=w):
            c.move_to(*P[0]); [c.line_to(*p) for p in P[1:]]; c.set_source_rgba(*hexc('#f4d58a'),.6); c.set_line_width(w); c.stroke()
        wrap(c,f,P,6)
    save(s,'t4')
# 5 argile : feuillets empilés, eau entre feuillets
def argile():
    r=R(6); s,c=new('#3a4a4a')
    for k in range(2600):
        x,y=r.random(2)*S; L=r.uniform(40,120); u=math.sin(2*math.pi*y/S*2+math.sin(2*math.pi*x/S)*.8); a=r.normal(0,.035)+.05*math.sin(2*math.pi*x/S); h=r.uniform(1.6,4.2)
        lo=['#5f7470','#6b817b','#54685f','#768c84']; hi=['#8b9f95','#7d938b','#99aca1','#a7b7ac']
        col=hexc((hi if u>.35 else lo)[r.integers(4)])
        dx,dy=math.cos(a)*L/2,math.sin(a)*L/2; P=np.array([(x-dx,y-dy),(x+dx,y+dy)])
        def f(P=P,h=h,col=col):
            c.set_line_cap(0); c.move_to(*P[0]); c.line_to(*P[1]); c.set_source_rgba(*hexc('#2b3836'),.55); c.set_line_width(h+1.4); c.stroke()
            c.move_to(*P[0]); c.line_to(*P[1]); c.set_source_rgb(*col); c.set_line_width(h); c.stroke()
        wrap(c,f,P,10)
    save(s,'t5')
# 6 marne fissurée : blocs anguleux coupés par des plans de glissement
def marne():
    r=R(7); s,c=new('#2f2838'); pts=poisson(46,r); 
    sh=pts.copy(); grains(c,sh,['#8d829c','#7c718c','#9c92aa','#6d627d','#a89fb3'],r,.93,0,jit=.0)
    for x0 in(60,316):
        for w,a,col in((9,.95,'#2f2838'),(2.2,.8,'#d8cfe2')):
            P=np.array([(x0,0),(x0+S/2,S)]); 
            def f(P=P,w=w,a=a,col=col):
                c.move_to(*P[0]); c.line_to(*P[1]); c.set_source_rgba(*hexc(col),a); c.set_line_width(w); c.stroke()
            wrap(c,f,P,10)
            Q=P+np.array([S/2,0])*0
    save(s,'t6')
for f in(humus,sable,laterite,sature,limon,argile,marne): f()
