"""Independent continuous nonanticipative endpoint optimization and tangent-LP upper.
Requires SciPy. All release times have a common pre-release trajectory. Exact
endpoint constraints in the scalar model, numerical primal/outer-LP check.
"""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, linprog
from SMPT_R4_reference import oracle

def area_grad(v,w,d,a,b,V,upper):
    # Integrate the min/max of three affine functions over exact breakpoints.
    # Derivatives are active durations of the two endpoint-speed affine terms.
    if upper: slopes=np.array([0.,a,-b]); intercept=np.array([V,v,w+b*d])
    else: slopes=np.array([0.,-b,a]); intercept=np.array([0.,v,w-a*d])
    cuts=[0.,d]
    for i in range(3):
        for j in range(i):
            t=(intercept[j]-intercept[i])/(slopes[i]-slopes[j]);
            if 0<t<d:cuts.append(float(t))
    cuts=sorted(set(cuts)); integral=0.; grad=np.zeros(2)
    for l,r in zip(cuts[:-1],cuts[1:]):
        m=(l+r)/2; z=intercept+slopes*m; i=int(np.argmin(z) if upper else np.argmax(z));integral+=z[i]*(r-l)
        if i:grad[i-1]+=r-l
    return integral,grad

def solve(c,H,ds,p,plan):
    V,a,b,tau,T,t0=[c[k] for k in ['V','a','b','tau','T','t0']]; n=len(ds);d=np.diff(np.r_[tau,ds]); x0=V*tau; norm=V*T
    # Variable scaling: distance/V, speed/V. Both are order unity.
    # x_j measured since outage onset; common history to all release times.
    def unpack(z):return np.r_[x0,z[:n]*V],np.r_[V,z[n:]*V]
    def fun(z):
        x,w=unpack(z);r=T-t0-ds; q=np.minimum(r,(V-w[1:])/a);post=w[1:]*q+.5*a*q*q+V*(r-q)
        f=np.dot(p,V*t0+x[1:]+post)/norm; grad=np.r_[p,p*q]*V/norm
        return float(f),grad
    def con(z):
        x,w=unpack(z);g=[];J=[]
        for j in range(n):
            L,gl=area_grad(w[j],w[j+1],d[j],a,b,V,False);U,gu=area_grad(w[j],w[j+1],d[j],a,b,V,True)
            # g>=0, g concave. Scale distance conditions by V.
            for kind in range(5):
                row=np.zeros(2*n)
                if kind==0:
                    val=(x[j+1]-x[j]-L)/V;row[j]=1;row[n+j]=-gl[1]
                    if j:row[j-1]=-1;row[n+j-1]=-gl[0]
                elif kind==1:
                    val=(U-x[j+1]+x[j])/V;row[j]=-1;row[n+j]=gu[1]
                    if j:row[j-1]=1;row[n+j-1]=gu[0]
                elif kind==2:
                    val=(H-x[j+1]-w[j+1]**2/(2*b))/V;row[j]=-1;row[n+j]=-w[j+1]/b
                elif kind==3:
                    val=(a*d[j]-w[j+1]+w[j])/V;row[n+j]=-1
                    if j:row[n+j-1]=1
                else:
                    val=(b*d[j]+w[j+1]-w[j])/V;row[n+j]=1
                    if j:row[n+j-1]=-1
                g.append(val);J.append(row)
        return np.asarray(g),np.asarray(J)
    t=np.array(plan['time']);v=np.array(plan['v']);x=np.r_[0,np.cumsum(np.diff(t)*(v[:-1]+v[1:])/2)];z0=np.r_[np.interp(ds,t,x)/V,np.interp(ds,t,v)/V]; assert np.min(con(z0)[0])>=-1e-8
    bounds=[(x0/V,H/V)]*n+[(0,1)]*n
    res=minimize(lambda z:-fun(z)[0],z0,jac=lambda z:-fun(z)[1],bounds=bounds,constraints=[{'type':'ineq','fun':lambda z:con(z)[0],'jac':lambda z:con(z)[1]}],method='SLSQP',options={'ftol':1e-12,'maxiter':500})
    z=res.x;g,J=con(z);F,df=fun(z);grid=fun(z0)[0]; primal_violation=max(0.,-float(g.min()))
    # Every feasible point satisfies the linearized concave inequalities;
    # concave objective tangent is an upper bound. LP relaxation is numerical.
    # Include tangents at both the optimized and grid feasible candidates.
    g0,J0=con(z0); AA=np.vstack([-J,-J0]); bb=np.r_[g-J@z,g0-J0@z0]
    lp=linprog(-df,A_ub=AA,b_ub=bb+1e-11,bounds=bounds,method='highs');
    if not lp.success: raise RuntimeError(lp.message)
    # A nonnegative dual multiplier yields an upper bound even if the
    # numerical LP dual has a stationarity residual: maximize that residual
    # over the explicit box. No reliance on the primal LP objective alone.
    y=np.maximum(0.,-np.asarray(lp.ineqlin.marginals)); residual=df-AA.T@y
    box=np.asarray(bounds); boxmax=np.sum(np.where(residual>=0,box[:,1],box[:,0])*residual)
    upper=F-df@z+y@(bb+1e-11)+boxmax+1e-9
    if upper<grid-1e-8 or (primal_violation<1e-8 and upper<F-1e-8):raise RuntimeError('Outer bound violated')
    # A numerically feasible approximate optimum, not a symbolic certificate.
    vals=[oracle(dict(c,H=H,D=float(D))) for D in ds]; Eoff=float(np.dot(p,[q['P'] for q in vals])); Elate=float(np.dot(p,[q['late'] for q in vals]));
    assert F>=Elate-1e-8 and upper<=Eoff+1e-7
    report=dict(H_m=H,E_offline=Eoff,E_late=Elate,prior_id='equal' if abs(p[0]-.25)<1e-9 else ('early' if p[0]>.25 else 'late'),equal_prior_grid_schedule_value=float(grid),continuous_candidate=float(F),outer_LP_upper=float(upper),candidate_upper_gap=float(upper-F),equal_prior_schedule_upper_gap=float(upper-grid),max_scaled_constraint_violation=primal_violation,LP_dual_stationarity_residual=float(max(abs(residual))),solver_success=int(res.success),candidate_pass=int(primal_violation<=1e-8 and upper-F<=1e-6))
    xx,ww=unpack(z); states=[dict(H_m=H,prior_id=report['prior_id'],release_s=float(D),weight=float(pr),distance_m=float(x),speed_mps=float(w)) for D,pr,x,w in zip(ds,p,xx[1:],ww[1:])]
        # Construct a common pre-release trajectory, including exact envelope
    # intersection times, so trapezoidal integration is exact on each segment.
    trace=[]; tleft=tau; xp=x0; verr=0.; minreserve=H-x0-V**2/(2*b); maxaccel=0.; minaccel=0.
    for j in range(n):
        v0,v1=ww[j],ww[j+1]; dur=d[j]; L,_=area_grad(v0,v1,dur,a,b,V,False); U,_=area_grad(v0,v1,dur,a,b,V,True)
        alpha=float(np.clip((xx[j+1]-xx[j]-L)/(U-L),0,1)) if U-L>1e-12 else 0.
        cuts=list(np.linspace(0,dur,101))
        for slopes,intercepts in [(np.array([0.,a,-b]),np.array([V,v0,v1+b*dur])),(np.array([0.,-b,a]),np.array([0.,v0,v1-a*dur]))]:
            for ii in range(3):
                for kk in range(ii):
                    ct=(intercepts[kk]-intercepts[ii])/(slopes[ii]-slopes[kk]);
                    if 0<ct<dur:cuts.append(float(ct))
        t=np.array(sorted(set(cuts))); lo=np.maximum(np.maximum(0,v0-b*t),v1-a*(dur-t)); hi=np.minimum(np.minimum(V,v0+a*t),v1+b*(dur-t)); v=(1-alpha)*lo+alpha*hi
        q=xp+np.r_[0,np.cumsum(np.diff(t)*(v[:-1]+v[1:])/2)]; reserve=H-q-v*v/(2*b); minreserve=min(minreserve,float(min(reserve))); verr=max(verr,abs(q[-1]-xx[j+1]),abs(v[-1]-v1)); dt=np.diff(t); sel=dt>1e-9; acc=np.diff(v)[sel]/dt[sel]; maxaccel=max(maxaccel,float(max(acc))); minaccel=min(minaccel,float(min(acc)))
        trace.extend(dict(H_m=H,prior_id=report['prior_id'],time_s=float(tt+tleft),distance_m=float(qq),speed_mps=float(vv),reserve_m=float(rr)) for tt,qq,vv,rr in zip(t,q,v,reserve));xp=q[-1];tleft+=dur
    report['witness_max_endpoint_error_m_or_mps']=float(verr);report['witness_min_reserve_m']=float(minreserve);report['witness_max_acceleration']=maxaccel;report['witness_min_acceleration']=minaccel
    report['candidate_pass']=int(report['candidate_pass'] and verr<1e-7 and minreserve>=-1e-7 and maxaccel<=a+1e-7 and minaccel>=-b-1e-7)
    return report,states,trace

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--plans',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args();d=json.loads(args.plans.read_text(encoding='utf-8')); ds=np.array([2.,4.,6.,8.]);rows=[];states=[];traces=[]
    for plan in d['common_paths']:
        for p in [np.array([.25]*4),np.array([.55,.25,.15,.05]),np.array([.05,.15,.25,.55])]:
            r,s,t=solve(d['base'],float(plan['H']),ds,p,plan);rows.append(r);states.extend(s);traces.extend(t);print(r)
    for fn,a in [('continuous_causal_certificate.csv',rows),('continuous_causal_endpoints.csv',states),('continuous_causal_witness.csv',traces)]:
        with open(args.out/fn,'w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
if __name__=='__main__':main()
