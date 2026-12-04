"""Exact rational post-check for a nominal rational instance of the R4 endpoint model.

The numerical search and LP multipliers merely propose points and multipliers.
All envelope integrations, box corrections, lower witnesses and bound signs below
are evaluated with fractions.Fraction before decimal reporting.
"""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from common import FROZEN,read_json
BASE=read_json(FROZEN/'assumptions.json')['scalar']
def frac(x):return F(str(x))
V,A,B,TAU,T,T0=(frac(BASE[k]) for k in ('V','a','b','tau','T','t0'))
D=tuple(map(frac,read_json(FROZEN/'assumptions.json')['release_times']))
N=len(D)
WEIGHTS={'early':tuple(map(frac,[.55,.25,.15,.05])),'equal':(F(1,4),)*4,'late':tuple(map(frac,[.05,.15,.25,.55]))}
def near(x,decimals=9):
    return F(int(round(float(x)*10**decimals)),10**decimals)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def clip(x,l,h):return min(h,max(l,x))
def area(v,w,d,upper):
    lines=[(F(0),V),(A,v),(-B,w+B*d)] if upper else [(F(0),F(0)),(-B,v),(A,w-A*d)]
    cuts={F(0),d}
    for i,(s,y) in enumerate(lines):
        for l,k in lines[:i]:
            cross=(k-y)/(s-l)
            if 0<cross<d:cuts.add(cross)
    cuts=sorted(cuts); value=F(0); grad=[F(0),F(0)]
    for l,r in zip(cuts,cuts[1:]):
        mid=(l+r)/2
        vals=[s*mid+y for s,y in lines]
        i=vals.index(min(vals) if upper else max(vals))
        value+=vals[i]*(r-l)
        if i:grad[i-1]+=r-l
    return value,grad
def post(v,r):
    t=min(r,(V-v)/A)
    return v*t+A*t*t/2+V*(r-t)
def speed_interval(v,x,d,H):
    lower=max(F(0),v-B*d)
    upper=min(V,v+A*d)
    def valid(w):return x+area(v,w,d,False)[0]+w*w/(2*B)<=H
    assert valid(lower)
    if valid(upper):return lower,upper,upper
    a,b=lower,upper
    for _ in range(43):
        mid=(a+b)/2
        if valid(mid):a=mid
        else:b=mid
    return lower,a,b
def pi_bounds(H):
    """Nominal v0=V: the unconstrained final speed is max(switch,w_stationary)."""
    low=[];high=[];solution=[]
    for d in D:
        if H==V*TAU+V*V/(2*B):
            w=max(F(0),V-B*(d-TAU))
            x=H-w*w/(2*B)
            j=(V*T0+x+post(w,T-T0-d))/(V*T)
            low.append(j);high.append(j);solution.append((x,w))
            continue
        l,feasible,beyond=speed_interval(V,V*TAU,d-TAU,H)
        switch=V/2+B*(H-V*d)/V
        stationary=min(B*(T-T0-d),B*V/(A+B))
        want=max(switch,stationary)
        w=clip(want,l,feasible)
        x=min(V*d-(V-w)**2/(2*B),H-w*w/(2*B))
        L=area(V,w,d-TAU,False)[0]
        assert x>=V*TAU+L
        j=(V*T0+x+post(w,T-T0-d))/(V*T)
        uncertainty=max(F(0),min(want,beyond)-feasible) if want>feasible else F(0)
        low.append(j);high.append(j+(V/B+T-T0-d)*uncertainty/(V*T));solution.append((x,w))
    return low,high,solution
def feasible_witness(H,x_guess,w_guess):
    x,w=V*TAU,V
    xs=[];ws=[]
    for j,Dj in enumerate(D):
        d=Dj-(D[j-1] if j else TAU)
        l,u,_=speed_interval(w,x,d,H)
        wn=clip(w_guess[j],l,u)
        qmin=x+area(w,wn,d,False)[0]
        qmax=min(x+area(w,wn,d,True)[0],H-wn**2/(2*B))
        assert qmin<=qmax
        x=clip(x_guess[j],qmin,qmax);w=wn
        xs.append(x);ws.append(w)
    return xs,ws
def mesh(H,xs,ws,p):
    z=[x/V for x in xs]+[w/V for w in ws]
    rows=[];rhs=[];ming=None
    for j in range(N):
        d=D[j]-(D[j-1] if j else TAU)
        oldx,oldw=(xs[j-1],ws[j-1]) if j else (V*TAU,V)
        x,w=xs[j],ws[j]
        l,gl=area(oldw,w,d,False);u,gu=area(oldw,w,d,True)
        gs=[(x-oldx-l)/V,(u-x+oldx)/V,(H-x-w*w/(2*B))/V,(A*d-w+oldw)/V,(B*d+w-oldw)/V]
        ming=min(gs+[ming] if ming is not None else gs)
        for k,(g,dr) in enumerate(zip(gs,[(1,-gl[1],-1,-gl[0]),(-1,gu[1],1,gu[0]),(-1,-w/B,0,0),(0,-1,0,1),(0,1,0,-1)])):
            grad=[F(0)]*(2*N);grad[j],grad[N+j]=dr[:2]
            if j:grad[j-1],grad[N+j-1]=dr[2:]
            rows.append([-v for v in grad]);rhs.append(g-dot(grad,z))
    f=sum(pr*(V*T0+x+post(w,T-T0-d)) for pr,x,w,d in zip(p,xs,ws,D))/(V*T)
    df=[pr/T for pr in p]+[pr*min(T-T0-d,(V-w)/A)/T for pr,w,d in zip(p,ws,D)]
    return rows,rhs,f,df,z,ming
def pack(s):return ','.join(str(v) for v in s)
def unpack(s):return [F(q) for q in s.split(',')]
def certified_upper(H,p,xs,ws,multipliers=None):
    mat,rhs,f,df,z,ming=mesh(H,xs,ws,p)
    bounds=[(TAU,H/V)]*N+[(F(0),F(1))]*N
    if multipliers is None:
        lp=linprog(-np.array(df,float),A_ub=np.array(mat,float),b_ub=np.array(rhs,float)+1e-11,
                   bounds=[tuple(map(float,b)) for b in bounds],method='highs')
        if lp.success:multipliers=[max(F(0),near(-u,11)) for u in lp.ineqlin.marginals]
        else:multipliers=[F(0)]*len(mat)
    assert len(multipliers)==len(mat) and all(y>=0 for y in multipliers)
    r=[a-dot(col,multipliers) for a,col in zip(df,zip(*mat))]
    sup=sum(v*(h if v>=0 else l) for v,(l,h) in zip(r,bounds))
    bound=f-dot(df,z)+dot(rhs,multipliers)+sup
    return bound,multipliers,max(map(abs,r)),sup
def policy(H):
    switch=max(TAU,(H-V*V/(2*B))/V)
    out=[]
    for d in D:
        coast=min(d,switch); brake=min(d-coast,V/B);w=V-B*brake
        x=V*coast+V*brake-B*brake*brake/2
        assert x+w*w/(2*B)<=H
        out.append((V*T0+x+post(w,T-T0-d))/(V*T))
    return out
