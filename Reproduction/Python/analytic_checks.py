"""Analytic checks for the high-support interval and exact-path friction upper bounds."""
from fractions import Fraction as F
from math import comb
import endpoint_certificate as C
from common import INFO,LAT,ROOT,read_json,write_csv

def terminal_cap(k,mu):
    """An upper tangent to H - a polynomial lower stop distance + recovery."""
    cfg=read_json(ROOT/'Reproduction'/'configs'/'lateral_cases.json')
    v=C.frac(cfg['speed_mps'])
    a=C.frac(cfg['accel_mps2'])
    b=C.frac(cfg['brake_mps2'])
    gamma=C.frac(mu)*C.frac(cfg['g'])
    k=C.frac(k)
    h=C.frac(cfg['support_m'])
    t=C.frac(cfg['horizon_s'])
    t0=C.frac(cfg['t0_s'])
    d=C.frac(cfg['duration_s'])
    recovery=t-t0-d
    assert k*v*v<gamma and recovery>=v/a
    nterms=13
    # S(w) >= integral of w / sqrt(gamma^2-k^2 w^4), since braking
    # may be further limited by b. Every omitted arcsin coefficient is positive.
    coeff=[F(comb(2*j,j),4**j*(2*j+1))*(k/gamma)**(2*j+1)/(2*k)
           for j in range(nterms)]
    def value(w):
        stop=sum(c*w**(4*j+2) for j,c in enumerate(coeff))
        return v*t0+h-stop+v*recovery-(v-w)**2/(2*a)
    def slope(w):
        stop_gradient=sum(c*(4*j+2)*w**(4*j+1) for j,c in enumerate(coeff))
        return (v-w)/a-stop_gradient
    # Binary search proposes a tangent point. Validity follows from concavity
    # for any point, including an inaccurate one.
    lo,hi=F(0),v
    for _ in range(32):
        mid=(lo+hi)/2
        if slope(mid)>0:lo=mid
        else:hi=mid
    point=(lo+hi)/2
    grad=slope(point)
    tangent=(value(point)+max(-point*grad,(v-point)*grad))/(v*t)
    # This is a separate, exact known-release bound for the fixed experiment.
    assert C.V==v and C.A==a and C.B==b and C.T==t and C.T0==t0
    i=C.D.index(d)
    independent=C.pi_bounds(h)[1][i]
    return dict(curvature=str(k),mu=str(C.frac(mu)),gamma=str(gamma),series_terms=nterms,
                tangent_speed=str(point),slope=str(grad),series_upper=str(tangent),
                independent=str(independent),upper_exact=str(min(tangent,independent)),
                upper_decimal=float(min(tangent,independent)))

def tail_checks():
    # When all releases through 6 s cruise, the longest branch has two seconds left.
    assert (C.V,C.A,C.B,C.D)==(12,F(3,2),3,(2,4,6,8))
    w=F(8)
    low=C.area(C.V,w,F(2),False)[0];high=C.area(C.V,w,F(2),True)[0]
    reserve=w*w/(2*C.B)
    start=C.V*C.D[-2]
    lowH=start+low+reserve;highH=start+high+reserve
    assert (low,high,lowH,highH)==(F(166,9),F(64,3),F(910,9),104)
    return [dict(duration_s=2,entry_speed=12,release_speed=8,min_segment_distance=str(low),
                 max_segment_distance=str(high),spent_at_last_branch_m=str(start),
                 required_terminal_stop_m=str(reserve),compatible_from_m=str(lowH),switch_m=str(highH),
                 cruise_sufficient_m=str(C.V*C.D[-1]+C.V**2/(2*C.B)))]

def run():
    write_csv(INFO/'compatibility_tail_checks.csv',tail_checks())
    cfg=read_json(ROOT/'Reproduction'/'configs'/'lateral_cases.json')
    rows=[]
    for adhesion in ('high','low'):
        for road,key in [('gentle','weak_curvature_per_m'),('strong','strong_curvature_per_m')]:
            r=terminal_cap(cfg[key],cfg[adhesion+'_mu'])
            rows.append(dict(case_id=road+'_'+adhesion,**r))
    write_csv(LAT/'R5_lateral_constraint_certificates.csv',rows)
if __name__=='__main__':run()
