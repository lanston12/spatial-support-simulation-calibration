from collections import Counter,defaultdict
from common import *
import math
def rows(folder,name):return read_csv(folder/(name+'.csv'))
def tex(path,heads,lines,fmt):
    path.parent.mkdir(parents=True,exist_ok=True)
    entries=[r'\begin{tabular}{'+fmt+'}',r'\toprule',' & '.join(heads)+r' \\',r'\midrule']
    entries+=[' & '.join(map(str,line))+r' \\' for line in lines]
    path.write_text('\n'.join(entries+[r'\bottomrule',r'\end{tabular}'])+'\n',encoding='utf8')
    TABLE.mkdir(parents=True,exist_ok=True)
    with (TABLE/('publication_'+path.stem+'.csv')).open('w',encoding='utf8',newline='') as output:
        import csv
        table_writer=csv.writer(output);table_writer.writerow(heads);table_writer.writerows(lines)
def run():
    mt=ROOT/'Main_Manuscript'/'tables';st=ROOT/'Supplementary_Material'/'supplementary_tables'
    iv=rows(INFO,'R5_information_value_full'); lat=rows(LAT,'R5_lateral_constraint_cases')
    bounds=rows(LAT,'R5_lateral_constraint_bounds');hier=rows(FROZEN,'hierarchy_summary')
    anchors=[r for r in iv if r['prior_id']=='equal' and float(r['H']) in (30.7,45,60)]
    write_csv(TABLE/'equal_prior_anchors.csv',anchors)
    per=lambda r,k,d=3:format(float(r[k])*100,'.%df'%d) if r[k] else '--'
    tex(mt/'anchors.tex',['$H$ (m)','$J_\\pi$','$J_{\\rm NA}^*$','$J_{\\rm PI}^*$','$L_{\\rm con}$','$L_{\\rm info}$','$L_{\\rm policy}$'],
        [[r['H']]+[per(r,k) for k in ('J_policy','J_NA_candidate','J_PI','constraint_loss','information_value_lower','policy_loss')] for r in anchors],'r'*7)
    peaks=rows(INFO,'R5_information_value_peaks')
    tex(st/'peaks.tex',['Prior','$H$ (m)','Left (m)','Right (m)','Lower (pp)','Upper (pp)'],[[r['prior_id'],r['H'],r['left_sample'],r['right_sample'],format(math.floor(float(r['information_value_lower'])*1e9)/1e7,'.7f'),format(math.ceil(float(r['information_value_upper'])*1e9)/1e7,'.7f')] for r in peaks],'lrrrrr')
    groups=defaultdict(list)
    for r in hier:groups[(r['scenario'],r['plant'])].append(r)
    sums=[]
    for (sc,plant),rr in groups.items():
        eligible=[r for r in rr if r['physical_pass']==r['scalar_admissible']=='1']
        best=max(eligible,key=lambda r:float(r['P_body']))
        independent=float(best['independent_ceiling']);g=float(best['coupled_geometry_ceiling'])
        u=min(independent,g) if math.isfinite(g) else independent
        sums.append(dict(scenario=sc,plant=plant,policy=best['policy'],lower=float(best['P_body']),upper=u,independent=independent,gap_pp=100*(u-float(best['P_body']))))
    write_csv(TABLE/'matched_brackets.csv',sums)
    names=dict(L1_straight='Straight',L1_curve='Curve',L2_heterogeneous='Heterogeneous',L2_homogeneous='Homogeneous',L3_sustained_lead='Sustained leader')
    tex(st/'hier.tex',['Scenario','Plant','Best witness (\\%)','Upper (\\%)','Gap (pp)'],[[r['scenario'].replace('_',' '),r['plant'],per(r,'lower',5),per(r,'upper',5),'%.5f'%r['gap_pp']] for r in sums],'llrrr')
    tex(mt/'lateral.tex',['$|\\kappa|$','$\\mu$','Stop (m)','Path upper','Path witness','Kin. witness','Dyn. witness'],[[r['curvature_per_m'],r['mu'],'%.2f'%float(r['true_stop_at_V_m']),per(r,'matched_path_upper'),per(r,'path_witness'),per(r,'kinematic_witness'),per(r,'nonlinear_witness')] for r in bounds],'rrrrrrr')
    checks=rows(LAT,'R5_lateral_constraint_checks')
    lines=[]
    for r,c in zip(lat,checks):
        fail=[s for k,s in [('tire_pass','tire'),('road_pass','road'),('separation_pass','gap'),('stopping_pass','reserve'),('steering_pass','steer')] if c[k]=='0']
        lines.append([r['case_id'].replace('_',' '),r['plant'][:3],{'scalar_PI':'PI','reserve_late_90':'late'}[r['policy']],per(r,'P_body'),'%.3f'%float(r['max_tire_util']),'%.3f'%float(r['min_road_margin_m']),'%.4f'%float(r['min_nominal_reserve_m']),', '.join(fail) or 'pass'])
    tex(st/'latall.tex',['Case','Plant','Plan','$P$ (\\%)','$U_{\\max}$','Road (m)','Res. (m)','Decision'],lines,'lllrrrrl')
    grid=rows(FROZEN,'causal_loss_decomposition')
    tex(st/'dp.tex',['$H$ (m)','$\\Delta t$ (s)','PI grid','NA grid','Late grid','PI cont.'],[[r['H_m'],r['dt_s']]+[per(r,k) for k in ('E_grid_offline','E_grid_causal','E_grid_greedy','E_continuous_offline')] for r in grid],'rrrrrr')
    phases=rows(FROZEN,'phase_counts')
    tex(st/'phase.tex',['Class','Cells','Grid share (\\%)'],[[r['category'],r['grid_cells'],per(r,'design_fraction',2)] for r in phases],'lrr')
    anchor_rows=[]
    for support in (30.7,45,60):
        vals=[next(r for r in iv if float(r['H'])==support and r['prior_id']==prior) for prior in ('early','equal','late')]
        anchor_rows.append([str(support)]+[per(r,'information_value_lower',4) for r in vals])
    tex(st/'prioranchors.tex',['$H$ (m)','Early','Equal','Late'],anchor_rows,'rrrr')
    policy_rows=[]
    for (case,plant),rr in groups.items():
        order=['immediate','greedy','causal_replay','offline_witness']
        points=[per(next(r for r in rr if r['policy']==pol),'P_body',4) for pol in order]
        policy_rows.append([case.replace('_',' '),plant]+points+['%.3f'%max(float(r['max_tire_util']) for r in rr)])
    tex(st/'allpolicies.tex',['Scenario','Plant','Immediate','Greedy','Replay','PI','$U_{\\max}$'],policy_rows,'llrrrrr')
    print('frozen groups', [(r['scenario'],round(r['gap_pp'],5)) for r in sums if r['plant']=='nonlinear'])
    print('Lateral checks',Counter(c['feasible'] for c in checks),'largest demand',max(float(r['max_tire_util']) for r in lat))
    print('R5 solver',Counter(r['solver_status'] for r in iv),'positive',sum(r['positive_at_1e_8']=='1' for r in iv))
if __name__=='__main__':run()
