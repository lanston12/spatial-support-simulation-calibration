"""Replay exact endpoint certificates without the search solver, then cross-check traces."""
import csv,sys,math,json
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Python'))
from common import *
import endpoint_certificate as C
from analytic_checks import terminal_cap,tail_checks
def verify():
    report={}
    def check(condition,message):
        if not condition:raise ValueError(message)
    a=read_csv(INFO/'R5_information_value_full.csv');cs=read_csv(INFO/'R5_information_value_certificates.csv')
    cache={};maxwidth=0
    check(len(cs)==len(a)==834,'number of support/prior pairs')
    for r,c in zip(a,cs):
        h=F(c['H']);p=C.WEIGHTS[c['prior_id']]
        check(F(r['H'])==h and r['prior_id']==c['prior_id'],'key')
        if h not in cache:cache[h]=C.pi_bounds(h)[:2],C.policy(h)
        (pl,pu),pol=cache[h];piL,piU,policy=C.dot(p,pl),C.dot(p,pu),C.dot(p,pol)
        xs,ws=C.unpack(c['witness_x']),C.unpack(c['witness_w'])
        check(all(0<=v<=C.V for v in ws) and all(C.V*C.TAU<=x<=h for x in xs),'witness box')
        f,slack=C.mesh(h,xs,ws,p)[2::3]
        check(slack==F(c['minimum_endpoint_slack']) and slack>=0,'exact endpoint constraint')
        check(f==F(c['NA_witness']) and piL==F(c['PI_lower']) and piU==F(c['PI_upper']) and policy==F(c['policy']),'exact objectives')
        if c['multipliers']:
            ub,y,res,term=C.certified_upper(h,p,C.unpack(c['tangent_x']),C.unpack(c['tangent_w']),C.unpack(c['multipliers']))
            check(term==F(c['exact_box_term']),'box correction')
        else:
            check(h==C.V*C.TAU+C.V**2/(2*C.B) or h>=C.V*C.D[-1]+C.V**2/(2*C.B),'analytic mode')
            check(f==piL==piU,'zero-value boundaries');ub=piU
        check(ub==F(c['NA_upper']),'outer certificate')
        l,u=max(f,policy),min(piU,ub)
        check(l<=u and piU>=piL,'interval ordering')
        for k,val in [('J_PI',piL),('J_PI_upper',piU),('J_policy',policy),('J_NA_candidate',l),('J_NA_upper_bound',u),('information_value_lower',piL-u),('information_value_upper',piU-l)]:
            check(float(r[k])==float(val),k)
        maxwidth=max(maxwidth,float(u-l))
    hs=sorted(cache);check(max(npair[1]-npair[0] for npair in zip(hs,hs[1:]))<=1,'coarse coverage')
    report.update(exact_certificates=len(cs),distinct_supports=len(set(hs)),max_NA_width=maxwidth,positives_above_1e_8=sum(int(r['positive_at_1e_8']) for r in a),first_attempt_exceptions=sum(bool(r['failure']) for r in a))
    for f,k,n in [('continuous_causal_certificate.csv','frozen_continuous',9),('continuous_causal_endpoints.csv','frozen_endpoints',36),('continuous_causal_witness.csv','frozen_witness_rows',3749),('hierarchy_summary.csv','frozen_plant_runs',48),('hierarchy_vehicle_results.csv','frozen_affected_rows',96),('hierarchy_traces.csv','frozen_trajectory_rows',17280)]:
        rr=read_csv(FROZEN/f);report[k]=len(rr);check(len(rr)==n,k)
    cc=read_csv(FROZEN/'continuous_causal_certificate.csv')
    for col in ['candidate_upper_gap','max_scaled_constraint_violation','witness_max_endpoint_error_m_or_mps']:
        report['frozen_max_'+col]=max(float(r[col]) for r in cc)
    hh=read_csv(FROZEN/'hierarchy_summary.csv');check(all(r['physical_pass']==r['scalar_admissible']=='1' for r in hh),'frozen feasibility');report['frozen_max_tire']=max(float(r['max_tire_util']) for r in hh)
    r3=read_csv(R3/'matched_factorial.csv');report['R3_factorial_rows']=len(r3)
    plant=read_csv(LAT/'R5_lateral_constraint_cases.csv');trace=read_csv(LAT/'R5_lateral_constraint_traces.csv');checks=read_csv(LAT/'R5_lateral_constraint_checks.csv');bounds=read_csv(LAT/'R5_lateral_constraint_bounds.csv')
    groups=defaultdict(list)
    for r in trace:groups[(r['case_id'],r['plant'],r['policy'])].append(r)
    for r,c in zip(plant,checks):
        key=r['case_id'],r['plant'],r['policy'];rr=groups[key];check(len(rr)==1800,'both vehicles at 900 substeps')
        check(max(float(v['tire_demand']) for v in rr)==float(r['max_tire_util']),'tire maximum')
        passed=all(c[k]=='1' for k in ('tire_pass','road_pass','separation_pass','stopping_pass','steering_pass')) and float(r['longitudinal_excess'])<1e-8 and float(r['max_prefix_error'])<1e-7
        check(passed==bool(int(r['physical_and_scalar_pass'])),'witness classification')
    check(read_csv(INFO/'compatibility_tail_checks.csv')[0]['compatible_from_m']==tail_checks()[0]['compatible_from_m'],'compatibility threshold')
    for r in bounds:
        exact=terminal_cap(r['curvature_per_m'],r['mu'])
        check(exact['upper_exact']==r['path_exact_upper_fraction'] and exact['upper_decimal']==float(r['matched_path_upper']),'rational path bound')
        p=float(r['path_witness']);u=float(r['matched_path_upper']);j=float(r['independent_scalar_upper'])
        check(p<=u+1e-8 and u<=j+1e-8 and float(r['path_witness_peak_util'])<=1+1e-8,'matched mass interval')
        for plantname in ['kinematic','nonlinear']:
            elig=[float(v['P_body']) for v in plant if v['case_id']==r['case_id'] and v['plant']==plantname and v['physical_and_scalar_pass']=='1']
            check((not elig and not r[plantname+'_witness']) or (elig and max(elig)==float(r[plantname+'_witness']) and max(elig)<=float(r['free_bicycle_axle_upper'])+1e-7),'free-plant bracket')
    report.update(lateral_bicycle_runs=len(plant),lateral_eligible=sum(int(r['physical_and_scalar_pass']) for r in plant),lateral_bicycle_trace_rows=len(trace),lateral_mass_trace_rows=len(read_csv(LAT/'R5_lateral_constraint_point_mass_traces.csv')),max_axle_demand=max(float(r['max_tire_util']) for r in plant))
    report['frozen_checks']=sum(r['pass']=='1' for r in read_csv(FROZEN/'verification_checks.csv'))
    TABLE.mkdir(parents=True,exist_ok=True)
    (TABLE/'verification_summary.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print(json.dumps(report,indent=2))
if __name__=='__main__':verify()
