"""Four preregistered curvature–adhesion cases. Two physical models retain separate bounds."""
import math
from types import FunctionType,SimpleNamespace
import numpy as np
from scipy.integrate import solve_ivp
from analytic_checks import terminal_cap
from common import *
from SMPT_R4_bridge import load_archive,load_functions
from SMPT_R4_reference import areas,post,oracle,witness

CFG=read_json(ROOT/'Reproduction'/'configs'/'lateral_cases.json')
V,a,b,tau,T,t0,D,H,G=(CFG[k] for k in ('speed_mps','accel_mps2','brake_mps2','delay_s','horizon_s','t0_s','duration_s','support_m','g'))
dt,h=CFG['control_s'],CFG['substep_s']
class Road:
    """Alternating circular arcs form a C1 graph with bounded slope and |curvature|=k."""
    def __init__(self,k):
        self.k=k; xs=[CFG['initial_straight_arc_m']]; ys=[0.]; heads=[0.]; signs=[]
        for j in range(30):
            kk=k*(1 if j%2==0 else -1)
            length=CFG['alternating_arc_m']*(.5 if j==0 else 1.)
            th=heads[-1];next_th=th+kk*length
            xs.append(xs[-1]+(math.sin(next_th)-math.sin(th))/kk)
            ys.append(ys[-1]+(math.cos(th)-math.cos(next_th))/kk)
            heads.append(next_th);signs.append(kk)
        self.x=np.array(xs);self.y=np.array(ys);self.th=np.array(heads);self.sign=np.array(signs)
    def __call__(self,x,kind):
        v=np.asarray(x,dtype=float);i=np.clip(np.searchsorted(self.x,v,side='right')-1,0,len(self.sign)-1)
        s=np.sin(self.th[i])+self.sign[i]*(v-self.x[i])
        angle=np.arcsin(np.clip(s,-1,1))
        y=self.y[i]+(np.cos(self.th[i])-np.cos(angle))/self.sign[i]
        return np.where(v<=self.x[0],0.,y)
def with_road(engine,road):
    funcs=dict(vars(engine)); ns=dict(engine.geom.__globals__,road=road)
    for name in ('geom','observe_lane','margin'):
        fn=funcs[name];funcs[name]=FunctionType(fn.__code__,ns,fn.__name__,fn.__defaults__)
    funcs['road']=road
    return SimpleNamespace(**funcs)
def stop(v,k,gamma):
    """Integrated emergency stop distance for exact tracking with |curvature| constant."""
    val=np.asarray(v,dtype=float)
    vc=(max(0.,gamma**2-b**2)**.25)/math.sqrt(k)
    cut=np.minimum(val,vc)
    return cut**2/(2*b)+(np.arcsin(np.clip(k*val**2/gamma,-1,1))-np.arcsin(np.clip(k*cut**2/gamma,-1,1)))/(2*k)
def outer(k,mu,domain):
    # The signed gradients of L,U,post in terminal speed are nonnegative.
    # An entire bin is discarded only when its left endpoint violates a necessary condition.
    gamma=mu*G*(1.0001 if domain=='axle' else 1.)
    be=min(b,gamma);ae=min(a,gamma);d=D-tau
    if domain=='track' and k*V*V>gamma:return np.nan,np.nan
    lo=max(0,V-be*d);hi=V
    stopfn=(lambda v:v*v/(2*b)) if domain=='axle' else (lambda v:stop(v,k,gamma))
    grid=np.linspace(lo,hi,65537)
    L,U=areas(V,grid,d,ae,be,V);ss=stopfn(grid)
    valid=(V*tau+L[:-1]+ss[:-1]<=H+2e-12)
    if not np.any(valid):return np.nan,np.nan
    ub=np.minimum(V*tau+U[1:],H-ss[:-1])+post(grid[1:],T-t0-D,ae,V)
    point=(V*tau+L+ss<=H)
    val=np.minimum(V*tau+U,H-ss)+post(grid,T-t0-D,ae,V)
    return float((V*t0+max(ub[valid])+2e-10)/(V*T)),float((V*t0+max(val[point]))/(V*T))
def mass_profile(k,mu):
    gamma=mu*G*CFG['plan_traction_fraction']
    def cap(v,limit):
        return min(limit,math.sqrt(max(0.,gamma**2-(k*v*v)**2)))
    t_switch=t0+(H-float(stop(V,k,gamma)))/V
    assert t_switch>=t0+tau-1e-12 and gamma>k*V*V
    pieces=[]
    def coast(l,r,q,v):
        if r>l:pieces.append((l,r,lambda t:np.array([q+(t-l)*v,v]),lambda v:0.))
        return q+(r-l)*v,v
    def change(l,r,q,v,direction):
        if r<=l:return q,v
        bound=0. if direction<0 else V
        if abs(v-bound)<1e-13:return coast(l,r,q,v)
        def acc(v):return direction*cap(max(0.,min(V,v)),b if direction<0 else a)
        def event(t,z):return z[1]-bound
        event.terminal=True;event.direction=direction
        so=solve_ivp(lambda t,z:[z[1],acc(z[1])],(l,r),[q,v],events=event,dense_output=True,rtol=2e-12,atol=1e-12,max_step=.035)
        assert so.success
        end=so.t[-1];pieces.append((l,end,so.sol,acc))
        q,v=so.y[:,-1]
        if end<r:return coast(end,r,q,bound)
        return q,v
    rel=t0+D;sw=min(t_switch,rel)
    q,v=coast(0.,sw,0.,V);q,v=change(sw,rel,q,v,-1);q,v=change(rel,T,q,v,1)
    def sample(t):
        piece=next(pp for pp in pieces if pp[0]-1e-12<=t<=pp[1]+1e-12)
        q,v=piece[2](t);return float(q),float(v),float(piece[3](v))
    return sample
def run_plant(e,k,mu,plant,policy,path_speed,summary_tag):
    n=2; gap=CFG['leader_gap_m']
    params=[e.vehicle(i,True,mu,True) for i in range(n)]
    z=[np.array([gap,0.,0.,V,0.,0.,0.]),np.array([0.,0.,0.,V,0.,0.,0.])]
    q=np.zeros(n); start=V*t0
    rng=[np.random.RandomState(1400+i) for i in range(n)];cached=[None,None]
    minclear=e.clearance(z[0],params[0],z[1],params[1]);minroad=min(e.margin(s,p,'r5') for s,p in zip(z,params))
    maxutil=maxrate=maxsteer=0.;minres=H-V*V/(2*b); data=[]
    maxay=maxyaw=maxerr=0.;prefix_error=0.;maxlong=0.
    for j in range(round(T/dt)):
        t=j*dt;outage=t0-1e-8<=t<t0+D-1e-8
        cmds=[];acc=[0.,0.]
        for i in range(n):
            if i==0 or not outage or abs(t-t0)<1e-8 or cached[i] is None:
                reach=H+params[i]['length']/2+2 if i and t<=t0+1e-9 else 35.
                cached[i]=e.observe_lane(z[i],'r5',0.,rng[i],reach)[0]
            cmds.append(np.clip(e.track(z[i],params[i],cached[i],'pp',lookahead=12.),-.45,.45))
        if abs(t-t0)<1e-8:prefix_error=max(abs(q[1]-V*t0),abs(z[1][3]-V))
        if t>=t0+tau-1e-8:
            v=z[1][3];raw=(path_speed(t+dt)-v)/dt
            radar=.45*(z[0][0]-z[1][0]-5.-(gap-5.)*v/V)+.8*(z[0][3]-v)
            acc[1]=float(np.clip(min(raw,radar),-b,a))
        for jh in range(round(dt/h)):
            time=t+(jh+1)*h; samples=[]
            for i in range(n):
                old=z[i].copy();ax=float(np.clip(acc[i],-old[3]/h,(V-old[3])/h))
                fn=e.kinematic_step if plant=='kinematic' else e.step
                z[i],_=fn(old,float(cmds[i]),ax,h,params[i]);new=z[i]
                q[i]+=(old[3]+new[3])*h/2
                tire=e.axle_utilization(old,new,ax,h,params[i]);road=e.margin(new,params[i],'r5')
                rate=(new[6]-old[6])/h
                maxutil=max(maxutil,tire);minroad=min(minroad,road);maxsteer=max(maxsteer,abs(new[6]));maxrate=max(maxrate,abs(rate))
                maxlong=max(maxlong,ax-a,-b-ax,new[3]-V,-new[3])
                err=float(new[1]-e.road(new[0],'r5'));ay=(new[4]-old[4])/h+.25*(old[3]+new[3])*(old[5]+new[5])
                maxay=max(maxay,abs(ay));maxyaw=max(maxyaw,abs(new[5]));maxerr=max(maxerr,abs(err))
                res=H-(q[i]-start)-new[3]**2/(2*b) if i and outage else np.nan
                if i and outage:minres=min(minres,res)
                samples.append(dict(case_id=summary_tag,domain='two_bicycles',plant=plant,policy=policy,vehicle=i,time_s=time,x_m=new[0],y_m=new[1],
                  body_q_m=q[i],speed_mps=new[3],lat_speed_mps=new[4],yaw_rate_rads=new[5],steer_rad=new[6],steer_rate_rads=rate,
                  lateral_error_m=err,road_margin_m=road,ax_mps2=ax,ay_mps2=ay,tire_demand=tire,stopping_reserve_m=res))
            cl=e.clearance(z[0],params[0],z[1],params[1]);minclear=min(minclear,cl)
            for sample in samples:sample['separation_m']=cl
            data.extend(samples)
    feasible=(minroad>=0 and minclear>0 and maxsteer<=.450001 and maxrate<=.350001 and maxutil<=1.0001 and minres>=-1e-7 and maxlong<1e-8 and prefix_error<1e-7)
    result=dict(case_id=summary_tag,plant=plant,policy=policy,P_body=q[1]/(V*T),P_world=z[1][0]/(V*T),max_tire_util=maxutil,
        peak_steer_rad=maxsteer,peak_steer_rate_rads=maxrate,peak_yaw_rate_rads=maxyaw,peak_lateral_error_m=maxerr,peak_ay_mps2=maxay,min_road_margin_m=minroad,
        min_separation_m=minclear,min_nominal_reserve_m=minres,max_prefix_error=prefix_error,longitudinal_excess=maxlong,physical_and_scalar_pass=int(feasible),
        initial_tire_demand=0.,initial_road_margin_m=min(e.margin(np.array([x,0.,0.,V,0.,0.,0.]),pa,'r5') for x,pa in zip([gap,0.],params)))
    return result,data
def run():
    cases=[];bounds=[];checks=[];traces=[];pmtr=[]
    outerzip,inner=load_archive(ROOT/'Reproduction'/'inputs'/'R4_BRIDGE_INPUT.zip')
    eng,_=load_functions(inner);inner.close();outerzip.close()
    c=dict(V=V,a=a,b=b,tau=tau,T=T,t0=t0,D=D,H=H,v0=V)
    z=oracle(c);ind=z['P']
    def scalar(t):
        if t<=t0:return V
        if t<=t0+D:return float(witness(c,z,np.array([t-t0]))[0])
        return min(V,z['w']+a*(t-t0-D))
    for label,k,mu in [('gentle_high',CFG['weak_curvature_per_m'],CFG['high_mu']),('strong_high',CFG['strong_curvature_per_m'],CFG['high_mu']),
                       ('gentle_low',CFG['weak_curvature_per_m'],CFG['low_mu']),('strong_low',CFG['strong_curvature_per_m'],CFG['low_mu'])]:
        e=with_road(eng,Road(k))
        mass=mass_profile(k,mu)
        trackub,trackmesh=outer(k,mu,'track');axleub,axlemesh=outer(k,mu,'axle')
        cap=terminal_cap(k,mu)
        ax=min(ind,axleub);pathub=cap['upper_decimal']
        assert pathub<=min(ind,trackub)+1e-8
        endpoint=mass(T)[0]/(V*T);minstop=math.inf;dem=0.
        for tt in np.linspace(0,T,901):
            s,v,u=mass(tt);kk=k if s>=CFG['initial_straight_arc_m'] else 0.
            util=math.hypot(u,kk*v*v)/(mu*G);dem=max(dem,util)
            rr=H-(s-V*t0)-float(stop(v,k,mu*G)) if t0<=tt<=t0+D else np.nan
            if math.isfinite(rr):minstop=min(minstop,rr)
            pmtr.append(dict(case_id=label,time_s=tt,arc_m=s,speed_mps=v,ax_mps2=u,abs_curvature=kk,demand=util,physical_stop_reserve_m=rr))
        assert endpoint<=pathub+1e-8 and dem<=1+1e-8 and minstop>=-1e-7
        summary=dict(case_id=label,curvature_per_m=k,mu=mu,H_m=H,D_s=D,separation_geometry_bound='not_applicable_on_arcs',
          independent_scalar_upper=ind,free_bicycle_axle_upper=ax,raw_axle_mesh_upper=axleub,raw_axle_mesh_candidate=axlemesh,matched_path_upper=pathub,
          path_exact_upper_fraction=cap['upper_exact'],raw_path_mesh_upper=trackub,raw_path_mesh_candidate=trackmesh,path_witness=endpoint,path_gap_pp=100*(pathub-endpoint),
          path_tightening_pp=100*(ind-pathub),path_witness_peak_util=dem,path_witness_min_reserve_m=minstop,true_stop_at_V_m=float(stop(V,k,mu*G)),
          initial_nominal_viable=int(H>=V*tau+V*V/(2*b)),path_viable_at_onset=int(H>=V*tau+float(stop(V,k,mu*G))))
        for plant in CFG['plants']:
            pp=[]
            for pol in CFG['policies']:
                speed=scalar if pol=='scalar_PI' else lambda t:mass(t)[1]
                rec,raw=run_plant(e,k,mu,plant,pol,speed,label);traces.extend(raw);cases.append(rec)
                if rec['physical_and_scalar_pass']:pp.append(rec['P_body'])
                checks.append(dict(case_id=label,plant=plant,policy=pol,feasible=rec['physical_and_scalar_pass'],tire_pass=int(rec['max_tire_util']<=1.0001),road_pass=int(rec['min_road_margin_m']>=0),separation_pass=int(rec['min_separation_m']>0),stopping_pass=int(rec['min_nominal_reserve_m']>=-1e-7),steering_pass=int(rec['peak_steer_rad']<=.450001 and rec['peak_steer_rate_rads']<=.350001),excess_if_feasible=max(0.,rec['P_body']-ax) if rec['physical_and_scalar_pass'] else ''))
            summary[plant+'_witness']=max(pp) if pp else ''
            summary[plant+'_gap_pp']=100*(ax-max(pp)) if pp else ''
            assert not pp or max(pp)<=ax+1e-7
        bounds.append(summary);print(label,summary,flush=True)
    for name,data in [('cases',cases),('bounds',bounds),('checks',checks),('traces',traces),('point_mass_traces',pmtr)]:
        write_csv(LAT/('R5_lateral_constraint_'+name+'.csv'),data)
if __name__=='__main__':run()
