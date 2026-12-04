"""Independent Python check of R4 numerical model, not MATLAB execution."""
import argparse,csv,itertools,json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar,brentq

def areas(v,w,d,a,b,V):
    t=np.clip((w+b*d-v)/(a+b),0,d); peak=v+a*t
    U=np.where(peak<=V,.5*(v+peak)*t+.5*(w+peak)*(d-t),V*d-(V-v)**2/(2*a)-(V-w)**2/(2*b))
    t=np.clip((v-w+a*d)/(a+b),0,d); valley=v-b*t
    L=np.where(valley>=0,.5*(v+valley)*t+.5*(w+valley)*(d-t),v*v/(2*b)+w*w/(2*a))
    return L,U

def post(w,R,a,V):
    q=np.minimum(R,np.maximum(0,(V-w)/a));return w*q+.5*a*q*q+V*(R-q)

def oracle(c):
    H,V,D,tau,b,a,T,t0,v=[c[k] for k in ['H','V','D','tau','b','a','T','t0','v0']];d=D-tau;R=T-t0-D;h=H-v*tau
    if h<v*v/(2*b)-1e-9:return dict(P=np.nan,late=np.nan,immediate=np.nan)
    lo=max(0,v-b*d);hi=min(V,v+a*d)
    f=lambda w:float(areas(v,w,d,a,b,V)[0]+w*w/(2*b)-h)
    if f(hi)>1e-10:hi=brentq(f,lo,hi) if f(lo)<0 else lo
    fn=lambda w:float(v*tau+min(areas(v,w,d,a,b,V)[1],h-w*w/(2*b))+post(w,R,a,V))
    w=max([lo,hi]+([minimize_scalar(lambda w:-fn(w),bounds=(lo,hi),method='bounded',options={'xatol':1e-11}).x] if hi-lo>1e-10 else []),key=fn)
    x=v*tau+min(areas(v,w,d,a,b,V)[1],h-w*w/(2*b));L,U=areas(v,w,d,a,b,V);alpha=float(np.clip((x-v*tau-L)/(U-L),0,1)) if U-L>1e-10 else 0.
    def pol(ts):
        t=min(D,ts);z=min(max(0,D-ts),v/b);ww=v-b*z;xx=v*t+v*z-.5*b*z*z;return (V*t0+xx+post(ww,R,a,V))/(V*T)
    return dict(P=(V*t0+fn(w))/(V*T),late=pol(max(tau,(H-v*v/(2*b))/v)),immediate=pol(tau),w=float(w),x=float(x),alpha=alpha)

def witness(c,z,t):
    v,V,a,b,D,tau=[c[k] for k in ['v0','V','a','b','D','tau']];w=z['w'];d=D-tau;q=np.maximum(t-tau,0)
    up=np.minimum(np.minimum(V,v+a*q),w+b*(d-q));low=np.maximum(np.maximum(0,v-b*q),w-a*(d-q));return np.where(t<=tau,v,z['alpha']*up+(1-z['alpha'])*low)

def dp(c,ds,p,dt,keep):
    V,a,b,tau,T,t0,H=[c[k] for k in ['V','a','b','tau','T','t0','H']];ds=np.asarray(ds);p=np.asarray(p);J=np.rint((ds-tau)/dt).astype(int);M=max(J);dv=a*dt;dx=dt*dv/2;nv=round(V/dv);x0=V*tau;nx=int(np.floor((H-x0)/dx+1e-9));x=np.arange(nx+1)*dx;v=np.arange(nv+1)*dv;r=round(b*dt/dv);rem=np.arange(nv+1)%r;stop=v*v/(2*b)+.5*dv*dt*rem*(1-rem/r);feasible=x[:,None]+stop<=H-x0+1e-9
    F=np.full(feasible.shape,-np.inf);offsets=range(-r,2);pol=[]
    for k in range(M,0,-1):
        d=tau+k*dt;hazard=p[J==k].sum()/p[J>=k].sum();reward=(V*t0+x0+x[:,None]+post(v,T-t0-d,a,V))/(V*T) if hazard>0 else None
        G=reward if hazard>=1-1e-12 else F.copy() if hazard<=1e-12 else hazard*reward+(1-hazard)*F
        G[~feasible]=-np.inf;Z=np.full(feasible.shape,-np.inf);P=np.full(feasible.shape,127,dtype=np.int8)
        for j in range(nv+1):
            for off in offsets:
                w=j+off
                if not 0<=w<=nv:continue
                shift=j+w;n=nx+1-shift
                if n<=0:continue
                y=G[shift:,w];old=Z[:n,j];ok=y>old+1e-14;old[ok]=y[ok];P[:n,j][ok]=off
        Z[~feasible]=-np.inf;P[~feasible]=127;F=Z
        if keep:pol.append(P)
    assert np.isfinite(F[0,nv]);result={'value':float(F[0,nv])}
    if not keep:return result
    pol=pol[::-1]
    for mode in ['causal','greedy','immediate']:
        i=0;j=nv;xs=[0,x0];vs=[V,V];times=[0,tau]
        for k in range(M):
            if mode=='causal':w=j+int(pol[k][i,j]);assert 0<=w<=nv
            else:
                ws=[w for w in range(max(0,j-r),min(nv,j+1)+1) if i+j+w<=nx and feasible[i+j+w,w]];assert ws;w=max(ws) if mode=='greedy' else min(ws)
            i+=j+w;j=w;assert feasible[i,j];xs.append(x0+i*dx);vs.append(j*dv);times.append(tau+(k+1)*dt)
        ps=np.array([(V*t0+xs[k+1]+post(vs[k+1],T-t0-D,a,V))/(V*T) for k,D in zip(J,ds)])
        result[mode]=ps
        if mode=='causal':result.update(time=times,x=xs,v=vs)
    assert abs(np.dot(p,result['causal'])-result['value'])<1e-9
    return result

def write(path,rows):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
    c=dict(V=12,v0=12,a=1.5,b=3,tau=.2,T=18,t0=4,H=30.7,D=4,goal=.9);ds=[2,4,6,8];prior=np.ones(4)/4;rows=[];paths=[];by=[];checks=[]
    def check(name,x,tol):
        checks.append(dict(check=name,error=float(x),tolerance=tol,passed=int(np.isfinite(x) and x<=tol)));assert x<=tol,(name,x,tol)
    for H in [30.7,45,60]:
        q=dict(c,H=H);exact=np.array([oracle(dict(q,D=D))['P'] for D in ds]);old=None
        for dt in [.2,.1]:
            g=dp(q,ds,prior,dt,True);off=np.array([dp(q,[D],[1],dt,False)['value'] for D in ds]);E=exact@prior;O=off@prior;C=g['causal']@prior;G=g['greedy']@prior;I=g['immediate']@prior
            check(f'nesting H={H} dt={dt}',max(0,max(off-exact),max(g['causal']-off),G-C,I-C),1e-8)
            if old:check(f'refinement H={H}',max(0,old[0]-O,old[1]-C),1e-8)
            old=(O,C);rows.append(dict(H_m=H,dt_s=dt,E_continuous_offline=E,E_grid_offline=O,E_grid_causal=C,E_grid_greedy=G,E_grid_immediate=I,constraint_loss_grid=1-O,information_gap_grid=O-C,policy_gap_grid=C-G,offline_grid_discretization_gap=E-O,continuous_information_gap_upper=E-C));print(rows[-1],flush=True)
            for j,D in enumerate(ds):by.append(dict(H_m=H,dt_s=dt,D_s=D,P_offline_continuous=exact[j],P_offline_grid=off[j],P_causal_grid=g['causal'][j],P_greedy_grid=g['greedy'][j]))
            if dt==.1:paths.append(dict(H=H,time=g['time'],v=g['v']))
    write(out/'causal_loss_decomposition.csv',rows);write(out/'causal_by_release.csv',by)
    margin=[]
    for m in [0,.5,1,2,4]:
        z=oracle(dict(c,H=c['H']-m));margin.append(dict(extra_margin_m=m,P_offline=z['P'],P_late=z['late'],P_immediate=z['immediate']))
    write(out/'reserve_margin.csv',margin)
    counts=np.zeros(4,dtype=int);phase=[]
    for H,D in itertools.product(np.arange(15,70.01,.5),np.arange(1,8.01,.125)):
        z=oracle(dict(c,H=H,D=D));cat=0 if not np.isfinite(z['P']) else 1+int(z['P']>=.9-1e-9)+int(z['late']>=.9-1e-9);counts[cat]+=1;phase.append(dict(H_m=H,D_s=D,P_offline=z['P'],P_late=z['late'],category=cat))
    write(out/'phase_four_regions.csv',phase);print('phase',counts,flush=True)
    maxerr=0;mismatches=0
    for hh,dd,V,b in itertools.product(np.arange(.55,1.651,.1),np.arange(.5,2.01,.25),[8,12,16,20],[2,3,4]):
        r=dict(c,H=hh*48,D=dd*4);z=oracle(r)['P'];ts=V/b/4;xs=(V**2/b)/48;q=dict(r,V=V,v0=V,b=b,a=.5*b,H=r['H']*xs,D=r['D']*ts,tau=.2*ts,T=18*ts,t0=4*ts);zz=oracle(q)['P'];mismatches+=int(np.isfinite(z)!=np.isfinite(zz))
        if np.isfinite(z):maxerr=max(maxerr,abs(z-zz))
    check('dimensionless progress',maxerr,1e-7);check('dimensionless viability',mismatches,0)
    sc=[]
    for name,level,road,leader,params in [('L1_straight',1,'straight','none',[(30.7,4,4)]),('L2_curve',2,'recovery','none',[(30.7,4,4)]),('L3_two',3,'straight','brake_pulse',[(45,4,4)]),('L4_async_A',4,'recovery','cruise',[(30.7,4,4),(45,2,4.5),(60,6,5),(45,4,5.5)]),('L4_async_B',4,'lane_change','cruise',[(60,6,4),(30.7,4,4.5),(45,8,5),(30.7,2,5.5)]),('L3_sustained_lead',3,'straight','sustained_slow',[(45,4,4)])]:
        vs=[]
        for H,D,t0 in params:
            q=dict(c,H=H,D=D,t0=t0);z=oracle(q);t=np.arange(round(D/.1)+1)*.1;vs.append(dict(H=H,D=D,t0=t0,ceiling=z['P'],offline_t=t.tolist(),offline_v=witness(q,z,t).tolist()))
        sc.append(dict(name=name,level=level,road=road,leader=leader,vehicles=vs))
    (out/'bridge_plans.json').write_text(json.dumps(dict(base=c,common_paths=paths,scenarios=sc,step=.1,substep=.02,gap=24,mu=.8)),encoding='utf-8');write(out/'python_reference_checks.csv',checks);print('Independent reference completed',flush=True)
if __name__=='__main__':main()
