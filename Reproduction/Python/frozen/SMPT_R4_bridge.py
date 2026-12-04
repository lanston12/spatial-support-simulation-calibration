#!/usr/bin/env python3
"""R4 companion: matched numerical plant experiments + frozen R2 diagnostics.
No controller is trained or tuned. Uses audited, unchanged R2 plant/geometry/
PP functions extracted by AST (not the MPC/OSQP path); logs source hashes.
All numerical experiments impose a NEW explicit body-travel reserve. They do
not certify the original world-x/camera-support model, nor measured vehicles.
"""
import argparse, ast, csv, hashlib, io, json, math, types, zipfile, os
from concurrent.futures import ProcessPoolExecutor
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
from pathlib import Path
import numpy as np

REQUIRED={'vehicle','road','geom','R','observe_lane','footprint','margin','corners','clearance','kinematic_step','track','faults'}

def write_csv(path, rows):
    if not rows: return
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def load_archive(path):
    outer=zipfile.ZipFile(path)
    # R4.2: verify the exact frozen subset, not a newly synthesized data archive.
    if Path(path).name == 'R4_BRIDGE_INPUT.zip':
        manifest_path=Path(path).with_name('R4_BRIDGE_INPUT_MANIFEST.json')
        manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
        for name,meta in manifest['members'].items():
            data=outer.read(name)
            if len(data)!=meta['bytes'] or hashlib.sha256(data).hexdigest()!=meta['sha256']:
                raise ValueError('R4 bundled source checksum mismatch: '+name)
    if 'repro/engine.py' in outer.namelist(): inner=outer
    else:
        hits=[n for n in outer.namelist() if n.endswith('/reproduction/R2_REPRO_LIGHT.zip')]
        if len(hits)!=1: raise ValueError('Expected exactly one SMPT R2 archive')
        inner=zipfile.ZipFile(io.BytesIO(outer.read(hits[0])))
    return outer,inner

def load_functions(z):
    """Execute only named original function definitions, not the original entrypoint."""
    en=z.read('repro/engine.py'); dyn=z.read('repro/dynamics.py'); phy=z.read('repro/physical_metrics.py')
    ns={'math':math,'np':np,'GRID':np.arange(-300.,700.01,.5)}
    nodes=[n for n in ast.parse(en.decode('utf-8')).body if isinstance(n,ast.FunctionDef) and n.name in REQUIRED]
    assert {n.name for n in nodes}==REQUIRED
    exec(compile(ast.Module(body=nodes,type_ignores=[]),'frozen_R2/engine.py','exec'),ns)
    dd=types.ModuleType('frozen_dynamics'); exec(compile(dyn,'frozen_R2/dynamics.py','exec'),dd.__dict__)
    ph=types.ModuleType('frozen_metrics'); exec(compile(phy,'frozen_R2/physical_metrics.py','exec'),ph.__dict__)
    return types.SimpleNamespace(**{k:ns[k] for k in REQUIRED},step=dd.step,axle_utilization=ph.axle_utilization),{k:hashlib.sha256(v).hexdigest() for k,v in [('engine.py',en),('dynamics.py',dyn),('physical_metrics.py',phy)]}

def seq(x): return x if isinstance(x,list) else [x]

def post_distance(v,R,a,V):
    t=min(R,max(0,(V-v)/a)); return v*t+.5*a*t*t+V*(R-t)

def cap_next(v,q,H,b,dt,V,a):
    """Exact end-step stop reserve, with constant acceleration over step.
    q+dt*(v+w)/2+w^2/(2b)<=H. Continuous-time reserve is monotone.
    A non-grid stop within a step is handled separately at w=0.
    """
    if q+v*v/(2*b)>H+1e-7: return max(0.,v-b*dt),False
    disc=(b*dt/2)**2+2*b*(H-q-dt*v/2)
    wmax=-b*dt/2+math.sqrt(max(0,disc))
    lo=max(0.,v-b*dt); hi=min(V,v+a*dt)
    # If stopping inside this step is necessary, use a full-brake-to-stop segment.
    if wmax<lo-1e-8: return lo, bool(lo<=1e-9 and q+v*v/(2*b)<=H+1e-8)
    return max(lo,min(hi,wmax)),True

def step_dist(v,w,dt,b,force_brake=False):
    if force_brake and w<=1e-12 and v/b<dt: return v*v/(2*b)
    return .5*(v+w)*dt

def initial_state(e,x,road,p,V):
    y,psi,k=e.geom(x,road); beta=math.atan(p['lr']*k)
    return np.array([x,y,psi-beta,V,V*math.sin(beta),V*k,math.atan(p['L']*k)])

def run_case(e,base,sc,plant,policy,paths,dt,h,gap,mu):
    V,a,b,tau,T=map(float,[base['V'],base['a'],base['b'],base['tau'],base['T']]);
    vs=seq(sc['vehicles']); ext=sc['leader']!='none'; n=len(vs)+int(ext); road=sc['road']; j0=int(ext)
    pp=[e.vehicle(i,True,mu,True) for i in range(n)]; zz=[initial_state(e,-gap*i,road,pp[i],V) for i in range(n)]
    initial=np.array(zz)[:,0].copy(); qs=np.zeros(n); start=np.full(n,np.nan); cache=[None]*n; rng=[np.random.RandomState(1400+i) for i in range(n)]
    minreserve=np.full(n,np.inf); minroad=np.full(n,np.inf); tire=np.zeros(n); maxrate=np.zeros(n); maxsteer=np.zeros(n); minclear=np.inf
    scalar=np.ones(n,dtype=bool); prefix_error=np.zeros(n); max_ax=np.zeros(n); min_ax=np.zeros(n); min_speed=np.full(n,V); max_speed=np.full(n,V); records=[]; infeasible_steps=0
    sub=round(dt/h); assert abs(sub*h-dt)<1e-10
    for k in range(round(T/dt)):
        t=k*dt; wwant=np.array([z[3] for z in zz]); stopmid=np.zeros(n,dtype=bool); braking=np.zeros(n,dtype=bool); cmd=np.zeros(n); support=np.full(n,np.nan); stages=['leader']*n; active=np.zeros(n,dtype=bool)
        if ext:
            # Exogenous leader, no lookahead given to follower.
            u=(-1.5 if 4<=t<6 else (1.5 if 8<=t<10 else 0.)) if sc['leader']=='brake_pulse' else (-1.5 if sc['leader']=='sustained_slow' and 4<=t<8 else 0.)
            wwant[0]=np.clip(zz[0][3]+u*dt,0,V)
            cache[0]=e.observe_lane(zz[0],road,0.,rng[0],35.)[0]
            cmd[0]=e.track(zz[0],pp[0],cache[0],'pp',lookahead=12.)
        for i in range(j0,n):
            z=zz[i]; spec=vs[i-j0]; H,D,t0=map(float,[spec['H'],spec['D'],spec['t0']]); v=float(z[3]); end=t0+D; pre=t<t0-1e-9; outage=(not pre and t<end-1e-9); active[i]=outage
            if not pre and not np.isfinite(start[i]):
                start[i]=qs[i]; prefix_error[i]=max(abs(qs[i]-V*t0),abs(v-V)); scalar[i]&=prefix_error[i]<1e-7
            local=t-t0; delay=outage and local<tau-1e-9; stages[i]='prefix' if pre else ('delay' if delay else ('outage' if outage else 'recovery'))
            # Matched lateral sensing: noiseless R2 local samples, cached during loss.
            # R2 actual selected support is different; here q-budget is imposed
            # independently. Camera endpoint is logged for coordinate diagnosis.
            onset=abs(t-t0)<1e-9
            reach=H+pp[i]['length']/2+2 if pre or onset else 35.
            if pre or onset or cache[i] is None or not outage:
                cache[i]=e.observe_lane(z,road,0.,rng[i],reach)
            path,ep=cache[i][:2]; support[i]=ep-z[0]-pp[i]['length']/2-2
            cmd[i]=e.track(z,pp[i],path,'pp',lookahead=12.)
            if pre or delay: wwant[i]=V; continue
            lo=max(0.,v-b*dt); hi=min(V,v+a*dt)
            if outage:
                avail,ok=cap_next(v,qs[i]-start[i],H,b,dt,V,a)
                if not ok: scalar[i]=False; infeasible_steps+=1
                if policy=='immediate': target=lo; braking[i]=True
                elif policy=='greedy': target=avail
                elif policy=='offline_witness': target=float(np.interp(local+dt,spec['offline_t'],spec['offline_v']))
                elif policy=='causal_replay':
                    cc=paths[round(H,6)]; target=float(np.interp(local+dt,cc['time'],cc['v']))
                else: raise ValueError(policy)
                wwant[i]=max(lo,min(hi,target,avail))
                # If constant-rate step would breach reserve but maximum brake
                # stops before the step ends, implement that exact switch.
                q=qs[i]-start[i]; w=wwant[i];
                if w<1e-10 and v/b<dt and q+.5*v*dt>H+1e-9: stopmid[i]=True
            else: wwant[i]=hi
            # Common radar ACC restriction for all policies; no anticipation of
            # predecessor command, and no coupling during prescribed prefix/delay.
            if i>0:
                gapx=zz[i-1][0]-z[0]; desired=5.+(gap-5.)/V*v
                ac=.45*(gapx-desired)+.8*(zz[i-1][3]-v)
                wwant[i]=max(lo,min(wwant[i],v+ac*dt))
            if wwant[i]<1e-10 and (braking[i] or stopmid[i]) and v/b<dt: stopmid[i]=True
        oldv=np.array([z[3] for z in zz]); u=(wwant-oldv)/dt
        # If stopmid is set, integrate an exact split at the stop time.
        # Common substep partition also allows continuous scalar check at split.
        cuts=list(np.linspace(0,dt,sub+1))
        cuts+= [oldv[i]/b for i in range(n) if stopmid[i] and 1e-12<oldv[i]/b<dt-1e-12]
        cuts=sorted(set(round(float(q),12) for q in cuts))
        for left,right in zip(cuts[:-1],cuts[1:]):
            hh=right-left
            if hh<1e-10: continue
            for i in range(n):
                old=zz[i].copy(); ax=(-b if left<oldv[i]/b-1e-10 else 0.) if stopmid[i] else float(u[i]);
                ax=float(np.clip(ax,-b,a)); ax=max(ax,-old[3]/hh); ax=min(ax,(V-old[3])/hh)
                fn=e.kinematic_step if plant=='kinematic' else e.step
                zz[i],_=fn(old,float(np.clip(cmd[i],-pp[i]['delta_max'],pp[i]['delta_max'])),ax,hh,pp[i]); new=zz[i]
                qs[i]+=.5*(old[3]+new[3])*hh
                max_ax[i]=max(max_ax[i],ax); min_ax[i]=min(min_ax[i],ax); min_speed[i]=min(min_speed[i],new[3]); max_speed[i]=max(max_speed[i],new[3]);
                minroad[i]=min(minroad[i],e.margin(new,pp[i],road)); tire[i]=max(tire[i],e.axle_utilization(old,new,ax,hh,pp[i])); maxrate[i]=max(maxrate[i],abs(new[6]-old[6])/hh); maxsteer[i]=max(maxsteer[i],abs(new[6]));
                if i>=j0 and active[i]:
                    spec=vs[i-j0]; reserve=spec['H']-(qs[i]-start[i])-new[3]**2/(2*b); minreserve[i]=min(minreserve[i],reserve); scalar[i]&=reserve>=-1e-7
            for i in range(1,n): minclear=min(minclear,e.clearance(zz[i-1],pp[i-1],zz[i],pp[i]))
        for i in range(j0,n):
            spec=vs[i-j0]; reserve=spec['H']-(qs[i]-start[i])-zz[i][3]**2/(2*b) if active[i] else np.nan
            records.append(dict(scenario=sc['name'],level=sc['level'],plant=plant,policy=policy,vehicle=i,time_s=t+dt,stage=stages[i],q_m=qs[i],world_x_m=zz[i][0]-initial[i],speed_mps=zz[i][3],reserve_m=reserve,camera_effective_ahead_m=support[i],road_margin_m=e.margin(zz[i],pp[i],road)))
    body=qs/(V*T); world=(np.array(zz)[:,0]-initial)/(V*T); ceil=np.array([x['ceiling'] for x in vs]); ix=slice(j0,n)
    scalar[ix]&=(max_speed[ix]<=V+1e-8)&(min_speed[ix]>=-1e-8)&(max_ax[ix]<=a+1e-8)&(min_ax[ix]>=-b-1e-8)
    phy=bool(np.min(minroad)>=0 and np.max(tire)<=1.0001 and np.max(maxrate)<=.350001 and np.max(maxsteer)<=.450001 and minclear>0)
    # For straight aligned two-car cases, final collision-free geometry adds
    # an exact necessary bound: q_f <= q_l + initial_gap - half lengths.
    coupling=float('nan')
    if ext and n==2 and road=='straight':
        assert max(abs(zz[i][1])+abs(zz[i][2])+abs(zz[i][4])+abs(zz[i][5]) for i in range(n))<1e-8
        coupling=min(float(ceil[0]),(qs[0]+gap-(pp[0]['length']+pp[1]['length'])/2)/(V*T))
    summary=dict(scenario=sc['name'],level=sc['level'],road=road,plant=plant,policy=policy,n_vehicles=n,n_affected=len(vs),P_body=float(np.min(body[ix])),P_world=float(np.min(world[ix])),independent_ceiling=float(np.min(ceil)),coupled_geometry_ceiling=coupling,scalar_admissible=int(np.all(scalar[ix])),physical_pass=int(phy),min_scalar_reserve_m=float(np.min(minreserve[ix])),min_road_margin_m=float(np.min(minroad)),min_clearance_m=float(minclear) if n>1 else float('nan'),max_tire_util=float(np.max(tire)),max_steer_rate=float(np.max(maxrate)),max_prefix_error=float(np.max(prefix_error[ix])),infeasible_step_count=infeasible_steps)
    per=[]
    for j,i in enumerate(range(j0,n)):
        per.append(dict(scenario=sc['name'],level=sc['level'],plant=plant,policy=policy,vehicle=i,H_m=vs[j]['H'],D_s=vs[j]['D'],t0_s=vs[j]['t0'],P_body=body[i],P_world=world[i],ceiling=ceil[j],scalar_admissible=int(scalar[i]),min_reserve_m=minreserve[i],prefix_error=prefix_error[i]))
    return summary,per,records

def archive_audit(outer,inner,e,out):
    # Actual frozen R2 archive, not replaced by matched experiments.
    summaries=[]; thresholds=[]; pairs=[]
    tables={}
    for name,expected in [('locked',320),('independent',80),('historical_fixed',752)]:
        a=list(csv.DictReader(io.StringIO(inner.read('repro/results/'+name+'.csv').decode())))
        assert len(a)==expected and len({(x['case'],x['method'],x['model'],x['seed']) for x in a})==expected
        tables[name]=a
        def physical(x): return float(x['road_margin'])>=0 and float(x['clearance'])>0 and float(x['max_tire_util'])<=1.0001 and float(x['max_steer'])<=.450001 and float(x['max_rate'])<=.350001 and int(x['longitudinal_violation'])==0
        for x in a: assert int(x['completed'])==int(physical(x) and float(x['progress'])>=.9)
        for m in sorted({x['method'] for x in a}):
            r=[x for x in a if x['method']==m]; p=np.array([float(x['progress']) for x in r]); ph=np.array([physical(x) for x in r]); res=np.array([float(x['min_stop_reserve']) for x in r]); summaries.append(dict(dataset=name,method=m,n=len(r),physical_pass=sum(ph),complete_90=sum(ph&(p>=.9)),physical_pass_negative_reserve=sum(ph&(res<0)),mean_progress=p.mean()))
            for th in np.linspace(.5,.995,100): thresholds.append(dict(dataset=name,method=m,threshold=th,completion_fraction=np.mean(ph&(p>=th))))
    L=tables['locked']; x={(r['case'],r['model'],r['seed']):r for r in L if r['method']=='B2_MPC'}; y={(r['case'],r['model'],r['seed']):r for r in L if r['method']=='B5_COVERAGE'}; assert x.keys()==y.keys() and len(x)==40
    for k in x:
        a,b=x[k],y[k]; pairs.append(dict(case=k[0],model=k[1],seed=k[2],delta_progress=float(b['progress'])-float(a['progress']),delta_margin=float(b['road_margin'])-float(a['road_margin']),delta_rmse=float(b['rmse'])-float(a['rmse']),delta_team_seconds=float(b['team_seconds'])-float(a['team_seconds'])))
    write_csv(out/'R2_frozen_summary.csv',summaries);write_csv(out/'R2_threshold_sweep.csv',thresholds);write_csv(out/'R2_motion_service_pairs.csv',pairs)
    # Compare actual saved control-step states with scalar assumptions. Exact
    # v-integral for nonnegative, piecewise constant original ax, including stop.
    # Do not claim a valid ceiling if fixed support or delay model fails.
    cfg=json.loads(inner.read('repro/results/locked_config.json')); diag=[]
    for name in inner.namelist():
        if not name.startswith('repro/results/traces/') or not name.endswith('.npz'): continue
        stem=Path(name).stem
        j=next((j for j in cfg if f"{j[0]['id']}_{j[1]}_{j[2]}"==stem),None)
        if j is None: continue
        c,m,plant,_,_=j; a=np.load(io.BytesIO(inner.read(name)),allow_pickle=False)['states']; V=c.get('speed',12.); T=c.get('duration',18.); gap=c.get('gap',18.)
        for i in sorted(set(a[:,1].astype(int))):
            r=a[a[:,1]==i]; prev=V; body=0.; errs=[]
            for s in r:
                ax=s[10]; dt=.1; end=max(0,prev+ax*dt); errs.append(abs(end-s[5])); d=prev*dt+.5*ax*dt*dt if end>0 or ax>=0 else prev**2/(-2*ax); body+=d; prev=s[5]
            world=(r[-1,2]+gap*i)/(V*T)
            diag.append(dict(case=c['id'],method=m,plant=plant,seed=c['seed'],vehicle=i,body_progress_from_commands=body/(V*T),world_progress=world,body_minus_world_pp=100*(body/(V*T)-world),max_speed_cap_excess=max(0,float(max(r[:,5])-V)),max_endpoint_velocity_error=max(errs),fixed_body_budget_confirmed=0,scalar_ceiling_applicable=0,reason='R2 selected world support and repeated governor delay are not matched to R4 fixed q reserve'))
    write_csv(out/'R2_saved_trace_compatibility.csv',diag)
    # Where manuscript package contains actual reference endpoint logs, retain
    # selected-support changes during camera/network outages as evidence.
    refs=[]; window=[]; window_trace=[]
    for name in outer.namelist():
        if not name.endswith('_references.csv') or '/figure_inputs/' not in name: continue
        if not name.startswith('SMPT_RECONSTRUCTION/'):continue
        rows=list(csv.DictReader(io.StringIO(outer.read(name).decode())));
        if not rows or 'selected_end_m' not in rows[0]: continue
        for i in sorted({int(x['follower']) for x in rows}):
            r=[x for x in rows if int(x['follower'])==i]; job=next(j for j in cfg if j[0]['id']==r[0]['case'] and j[1]==r[0]['method'] and j[2]==r[0]['model']); c=job[0]
            z=[x for x in r if all(e.faults(float(x['time_s']),i,c))];
            if not z:continue
            ends=np.array([float(x['selected_end_m']) for x in z]); ages=np.array([float(x['selected_age_s']) for x in z]);
            refs.append(dict(case=r[0]['case'],method=r[0]['method'],plant=r[0]['model'],vehicle=i,dual_outage_samples=len(z),end_span_m=float(np.ptp(ends)),end_changes=int(np.sum(abs(np.diff(ends))>1e-8)),age_min=float(min(ages)),age_max=float(max(ages)),fixed_selected_end=int(np.ptp(ends)<=1e-8),scalar_ceiling_applicable=0))
            # Exact trace matching for an archived state/reference pair, if available.
            # Treat fixed selected WORLD endpoint as a hypothetical q-budget only
            # for compatibility checking; negative reserve rules out direct use.
            fname=f"repro/results/traces/{r[0]['case']}_{r[0]['method']}_{r[0]['model']}.npz"
            if fname not in inner.namelist() or np.ptp(ends)>1e-8:continue
            ar=np.load(io.BytesIO(inner.read(fname)),allow_pickle=False)['states']; ar=ar[ar[:,1]==i]; V=c.get('speed',12.); prev=V; q=[0.]; vv=[V]; tt=[0.]
            for ss in ar:
                ax=ss[10]; dt=.1; w=max(0.,prev+ax*dt); q.append(q[-1]+(prev*dt+.5*ax*dt*dt if w>0 or ax>=0 else prev**2/(-2*ax))); vv.append(ss[5]);tt.append(ss[0]);prev=ss[5]
            q=np.array(q);vv=np.array(vv);tt=np.array(tt);t0=float(z[0]['time_s']);te=float(z[-1]['time_s'])+.1; ids=np.where((tt>=t0-1e-8)&(tt<=te+1e-8))[0]
            if not len(ids):continue
            par=e.vehicle(i,c.get('hetero',True),c.get('mu',.8),c['scenario']=='G_compound'); H=ends[0]-float(z[0]['observer_x_m'])-par['length']/2-2.; reserve=H-(q[ids]-q[ids[0]])-vv[ids]**2/6.
            window.append(dict(case=r[0]['case'],method=r[0]['method'],plant=r[0]['model'],vehicle=i,H_world_proxy_m=H,initial_body_reserve_m=reserve[0],min_body_reserve_m=min(reserve),negative_sample_count=int(np.sum(reserve< -1e-8)),fixed_body_proxy_pass=int(min(reserve)>=-1e-8),scalar_ceiling_applicable=0))
            window_trace.extend(dict(case=r[0]['case'],vehicle=i,time_since_outage_s=tt[k]-t0,body_reserve_m=val) for k,val in zip(ids,reserve))
    write_csv(out/'R2_selected_support_compatibility.csv',refs)
    write_csv(out/'R2_fixed_window_compatibility.csv',window);write_csv(out/'R2_fixed_window_reserve_trace.csv',window_trace)
    return dict(frozen_rows={k:len(v) for k,v in tables.items()},saved_trace_vehicle_rows=len(diag),reference_outage_rows=len(refs),matched_fixed_window_rows=len(window),paired_rows=len(pairs))

def _run_job(job):
    archive,base,s,plant,policy,paths,dt,h,gap,mu=job
    outer,inner=load_archive(archive)
    try:
        e,_=load_functions(inner)
        return run_case(e,base,s,plant,policy,paths,dt,h,gap,mu)
    finally:
        if inner is not outer: inner.close()
        outer.close()

def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',required=True,type=Path);p.add_argument('--plans',required=True,type=Path);p.add_argument('--out',required=True,type=Path);p.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1));args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    outer,inner=load_archive(args.archive);e,hashes=load_functions(inner);cfg=json.loads(args.plans.read_text(encoding='utf-8'));base=cfg['base'];sc=seq(cfg['scenarios']);paths={round(float(x['H']),6):x for x in seq(cfg['common_paths'])}
    summary=[];per=[];records=[]
    jobs=[(args.archive,base,s,plant,policy,paths,cfg['step'],cfg['substep'],cfg['gap'],cfg['mu']) for s in sc for plant in ['kinematic','nonlinear'] for policy in ['immediate','greedy','causal_replay','offline_witness']]
    def accept(result):
        a,b,c=result;summary.append(a);per.extend(b);records.extend(c)
        print(a['scenario'],a['plant'],a['policy'],round(a['P_body'],6),round(a['independent_ceiling'],6),a['scalar_admissible'],a['physical_pass'],flush=True)
        write_csv(args.out/'hierarchy_summary.csv',summary)
    if args.workers==1:
        for job in jobs:accept(_run_job(job))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for result in pool.map(_run_job,jobs):accept(result)
    write_csv(args.out/'hierarchy_summary.csv',summary);write_csv(args.out/'hierarchy_vehicle_results.csv',per);write_csv(args.out/'hierarchy_traces.csv',records)
    audit=archive_audit(outer,inner,e,args.out)
    valid=[r for r in per if r['scalar_admissible']]; excess=max([0]+[r['P_body']-r['ceiling'] for r in valid]);
    report=dict(source_hashes=hashes,archive_sha256=hashlib.sha256(args.archive.read_bytes()).hexdigest(),numpy=np.__version__,runs=len(summary),scalar_admissible=sum(r['scalar_admissible'] for r in summary),physical_pass=sum(r['physical_pass'] for r in summary),max_per_vehicle_ceiling_excess=excess,archive_audit=audit,note='Matched experiments reuse original R2 plant/PP/geometry functions, impose new fixed body-distance budget, and are not original R2 controller reruns or field validation. Causal schedule replay is not optimal for coupled plant.')
    (args.out/'BRIDGE_REPORT.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2));
    if excess>1e-7: raise RuntimeError('Admissible per-vehicle result exceeds analytic ceiling')
    if any(r['scalar_admissible'] and r['physical_pass'] and math.isfinite(r['coupled_geometry_ceiling']) and r['P_body']>r['coupled_geometry_ceiling']+1e-7 for r in summary):raise RuntimeError('Straight geometry upper bound violated')
if __name__=='__main__': main()
