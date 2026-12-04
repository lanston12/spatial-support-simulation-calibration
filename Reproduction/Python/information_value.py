"""R5-A. Optimize each sampled support and verify the endpoint witnesses."""
import math
import numpy as np
from common import *
import endpoint_certificate as C
from SMPT_R4_continuous import solve as archived_solve
from fractions import Fraction as F
from bisect import bisect_left
base=read_json(FROZEN/'assumptions.json')['scalar']
ds=np.array(list(map(float,C.D)))
plans={round(float(s['H']),6):s for s in read_json(FROZEN/'bridge_plans.json')['common_paths']}
hmin=C.V*C.TAU+C.V**2/(2*C.B)
hfull=C.V*C.D[-1]+C.V**2/(2*C.B)

def late_plan(H):
    switch=float((H-C.V**2/(2*C.B))/C.V)
    end=float(C.D[-1]); ss=max(float(C.TAU),switch)
    times=sorted({0.,float(C.TAU),end,*map(float,C.D),min(end,ss),min(end,ss+float(C.V/C.B))})
    return {'time':times,'v':[max(0.,float(C.V)-float(C.B)*max(0.,t-ss)) for t in times]}
def one(H,prior,seedplan,pivals):
    p=C.WEIGHTS[prior];pl,pu,pi_end=pivals
    loPI,hiPI=C.dot(p,pl),C.dot(p,pu)
    policy=C.dot(p,C.policy(H))
    hx=float(H);boundary=H==hmin or H>=hfull
    status='';attempt={};failure=''
    if boundary:
        xg=[z[0] for z in pi_end];wg=[z[1] for z in pi_end]
        status='analytic_minimum_support' if H==hmin else 'analytic_cruise'
    else:
        try:
            try:
                raw,states,_=archived_solve(base,hx,ds,np.array(p,float),seedplan)
            except (AssertionError,RuntimeError,ValueError,FloatingPointError) as first:
                import traceback
                loc=traceback.extract_tb(first.__traceback__)[-1]
                failure='initial '+type(first).__name__+' at '+str(loc.name)+': '+str(loc.line)
                raw,states,_=archived_solve(base,hx,ds,np.array(p,float),late_plan(hmin))
            xg=[C.near(s['distance_m']) for s in states];wg=[C.near(s['speed_mps']) for s in states]
            attempt=raw;status='SLSQP_success' if raw['solver_success'] else 'SLSQP_status_nonzero'
            if failure:status+='_retry'
        except (AssertionError,RuntimeError,ValueError,FloatingPointError) as err:
            status='archived_search_failed'
            failure+='; fallback after '+type(err).__name__+' '+str(err)
            plan=late_plan(H);tt=np.array(plan['time']);vv=np.array(plan['v'])
            xx=np.r_[0.,np.cumsum(np.diff(tt)*(vv[:-1]+vv[1:])/2)]
            xg=list(map(C.near,np.interp(ds,tt,xx)));wg=list(map(C.near,np.interp(ds,tt,vv)))
    xs,ws=C.feasible_witness(H,xg,wg)
    _,_,lower,_,_,slack=C.mesh(H,xs,ws,p)
    assert slack>=0
    if boundary:
        upper=loPI
        assert lower==upper==hiPI
        y=[];res=box=F(0)
    else:
        upper,y,res,box=C.certified_upper(H,p,xg,wg)
    assert upper>=lower and hiPI>=lower and hiPI>=policy
    # Intersection with the independent PI upper is another legitimate upper.
    u=min(upper,hiPI)
    # A feasible conventional policy is always available, even if the search failed.
    lower_used=max(lower,policy)
    il,ih=loPI-u,hiPI-lower_used
    assert ih>=il and ih>=0 and u>=lower_used
    active=[]
    for j,(x,w) in enumerate(zip(xs,ws)):
        if float(H-x-w*w/(2*C.B))<5e-5:active.append('S'+str(j))
        if float(C.V-w)<1e-5:active.append('V'+str(j))
        if float(w)<1e-5:active.append('Z'+str(j))
    row=dict(H=hx,prior_id=prior,J_PI=float(loPI),J_PI_upper=float(hiPI),J_NA_candidate=float(lower_used),
             J_NA_upper_bound=float(u),J_policy=float(policy),information_value_lower=float(il),information_value_upper=float(ih),
             constraint_loss=float(1-loPI),constraint_loss_lower=float(1-hiPI),policy_loss=float(lower_used-policy),
             policy_loss_upper=float(u-policy),candidate_upper_gap=float(u-lower_used),
             maximum_constraint_residual=attempt.get('max_scaled_constraint_violation',0 if boundary else ''),
             solver_status=status,witness_status='rational_feasible',raw_outer_bound=float(upper),raw_information_lower=float(loPI-upper),
             raw_candidate=attempt.get('continuous_candidate',''),raw_candidate_upper_gap=attempt.get('candidate_upper_gap',''),
             raw_search_candidate_pass=attempt.get('candidate_pass',''),positive_at_1e_8=int(il>F(1,10**8)),
             active_signature=' '.join(active),failure=failure)
    cert=dict(H=str(H),prior_id=prior,mode=status,tangent_x=C.pack(xg),tangent_w=C.pack(wg),witness_x=C.pack(xs),witness_w=C.pack(ws),
              multipliers=C.pack(y),PI_lower=str(loPI),PI_upper=str(hiPI),NA_witness=str(lower),NA_upper=str(upper),
              policy=str(policy),raw_stationarity_inf=float(res),exact_box_term=str(box),minimum_endpoint_slack=str(slack))
    return row,cert

def run():
    results={}; certificates={}
    def add(points):
        for H in sorted(set(points)-set(k[0] for k in results)):
            vals=C.pi_bounds(H)
            for prior in C.WEIGHTS:
                key=H,prior
                plan=plans.get(float(H),late_plan(H))
                results[key],certificates[key]=one(H,prior,plan,vals)
            if len(results)%75==0:print('completed',len(results),'rows, latest H',float(H),flush=True)
    coarse=sorted({hmin,F(307,10),*map(F,range(27,131))})
    add(coarse)
    refined=set()
    for pr in C.WEIGHTS:
        for i in range(1,len(coarse)-1):
            l,h,r=coarse[i-1:i+2]; a,b,c=(results[x,pr] for x in (l,h,r))
            peak=b['information_value_lower']>1e-7 and b['information_value_lower']>=max(a['information_value_lower'],c['information_value_lower'])
            transition=b['active_signature']!=a['active_signature'] or b['active_signature']!=c['active_signature']
            if peak or transition:
                for ll,rr in [(l,h),(h,r)]:
                    refined.update(ll+(rr-ll)*F(j,5) for j in range(1,5))
    add(refined)
    for pr in C.WEIGHTS:
        h=max((h for h,k in results if k==pr),key=lambda h:results[h,pr]['information_value_lower'])
        add(h+F(j,20) for j in range(-12,13) if hmin<h+F(j,20)<hfull)
    keys=sorted(results,key=lambda k:(k[0],list(C.WEIGHTS).index(k[1])))
    write_csv(INFO/'R5_information_value_full.csv',[results[k] for k in keys])
    write_csv(INFO/'R5_information_value_certificates.csv',[certificates[k] for k in keys])
    peaks=[]
    for pr in C.WEIGHTS:
        hs=[h for h,k in keys if k==pr]
        for i in range(1,len(hs)-1):
            l,h,r=hs[i-1:i+2];q=results[h,pr];lo=q['information_value_lower'];hi=q['information_value_upper']
            if lo>1e-8 and lo>=max(results[l,pr]['information_value_lower'],results[r,pr]['information_value_lower']):
                peaks.append(dict(prior_id=pr,H=float(h),information_value_lower=lo,information_value_upper=hi,left_sample=float(l),right_sample=float(r),largest_sample=int(lo==max(results[x,pr]['information_value_lower'] for x in hs)),type='sampled local maximum; location not a continuous maximizer certificate'))
    write_csv(INFO/'R5_information_value_peaks.csv',peaks)
    write_csv(INFO/'R5_information_value_boundary_checks.csv',[dict(H=float(h),prior_id=p,PI=results[h,p]['J_PI'],NA=results[h,p]['J_NA_candidate'],V_lower=results[h,p]['information_value_lower'],V_upper=results[h,p]['information_value_upper'],reason=results[h,p]['solver_status']) for h in (hmin,hfull,F(130)) for p in C.WEIGHTS])
    old=read_csv(FROZEN/'continuous_causal_certificate.csv'); anchor=[]
    for o in old:
        r=results[C.frac(o['H_m']),o['prior_id']]
        anchor.append(dict(H=r['H'],prior_id=r['prior_id'],frozen_primal=float(o['continuous_candidate']),R5_primal=r['J_NA_candidate'],frozen_upper=float(o['outer_LP_upper']),R5_upper=r['J_NA_upper_bound'],interval_separation=max(0.,r['J_NA_candidate']-float(o['outer_LP_upper']),float(o['continuous_candidate'])-r['J_NA_upper_bound'])))
    write_csv(INFO/'frozen_anchor_comparison.csv',anchor)
    print('support points',len(keys)//3,'peaks',[(v['prior_id'],v['H'],v['information_value_lower']) for v in peaks if v['largest_sample']])
    print('maximum gap',max(r['candidate_upper_gap'] for r in results.values()),'search failures',sum(bool(r['failure']) for r in results.values()),flush=True)
if __name__=='__main__':run()
