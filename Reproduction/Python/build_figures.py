"""Rebuild vector plots and editable text SVGs from frozen and new result tables."""
from common import *
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch,FancyBboxPatch
from matplotlib.lines import Line2D
from fractions import Fraction as F
import endpoint_certificate as C
import shutil
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.titlesize':9,'axes.labelsize':8,'legend.fontsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#67757e','axes.titlelocation':'left','svg.fonttype':'none','svg.hashsalt':'finite-support-R5','pdf.fonttype':42,'figure.dpi':115,'savefig.facecolor':'white','lines.linewidth':1.5})
blue,teal,orange,slate,light='#214f79','#178479','#b15d22','#596670','#b3c3cf'
colors=[teal,blue,orange]
mfolder=ROOT/'Main_Manuscript'/'figures';sfolder=ROOT/'Supplementary_Material'/'supplementary_figures'
sources=[]
def inp(folder,name,fig):
    origin=folder/(name+'.csv');target=FIGDATA/(name+'.csv')
    FIGDATA.mkdir(parents=True,exist_ok=True)
    if not target.exists() or target.read_bytes()!=origin.read_bytes():shutil.copyfile(origin,target)
    sources.append(dict(figure=fig,source=str(origin.relative_to(ROOT)).replace('\\','/'),plot_data=target.name))
    return read_csv(origin)
def arr(rr,k):return np.array([float(r[k]) for r in rr])
def panel(ax,title,x='',y=''):
    ax.set_title(title,weight='semibold',pad=7);ax.set_xlabel(x);ax.set_ylabel(y)
    ax.grid(axis='y',alpha=.17);ax.set_axisbelow(True)
def save(fig,folder,name):
    folder.mkdir(exist_ok=True,parents=True)
    for ext,meta in [('pdf',{'CreationDate':None,'ModDate':None}),('svg',{'Date':None}),('png',{'Software':'Matplotlib'})]:
        fig.savefig(folder/(name+'.'+ext),bbox_inches=None if name=='Graphical_Abstract' else 'tight',pad_inches=.08,dpi=600,metadata=meta)
    plt.close(fig)
def framework():
    f,ax=plt.subplots(figsize=(7.05,2.85));ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
    def box(x,y,w,h,txt,fc):
        p=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.01,rounding_size=.02',ec='#b1bec7',fc=fc,lw=.8)
        ax.add_patch(p);ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=8.3,linespacing=1.32)
    def arrow(x,y,xx,yy):
        ax.annotate('',xy=(xx,yy),xytext=(x,y),arrowprops=dict(arrowstyle='->',lw=1.2,color=slate))
    box(.012,.62,.20,.24,'Spatial outage\nFixed support H','#eaf1f5');box(.266,.62,.20,.24,'Reachable endpoints\nStopping reserve','#eaf1f5')
    box(.536,.72,.19,.18,'Known release\nScenario optima','#e1efeb');box(.536,.42,.19,.18,'Observed release\nShared histories','#e1efeb')
    box(.788,.55,.195,.23,'Constraint loss\nInformation loss\nPolicy loss','#f6eee6')
    box(.155,.06,.29,.18,'Matched vehicle simulations\nFeasible witness','#edf0f2')
    box(.56,.06,.34,.18,'System progress interval\nCoupled upper bounds','#edf0f2')
    arrow(.215,.74,.262,.74);arrow(.47,.76,.532,.81);arrow(.47,.69,.532,.51);arrow(.727,.81,.785,.70);arrow(.727,.52,.785,.62)
    arrow(.365,.61,.32,.25);arrow(.448,.15,.554,.15);arrow(.886,.54,.807,.25)
    save(f,mfolder,'fig01')
def endpoint():
    f,axs=plt.subplots(2,2,figsize=(7.05,4.8),layout='constrained')
    h=F(307,10);d=F(19,5);p=inp(R3,'nominal_reference','2')[0];v=np.linspace(.6,12,301)
    L=np.array([float(C.V*C.TAU+C.area(C.V,C.frac(w),d,False)[0]) for w in v]);U=np.array([float(C.V*C.TAU+C.area(C.V,C.frac(w),d,True)[0]) for w in v]);B=float(h)-v*v/6
    P=(48+np.minimum(U,B)+[float(C.post(C.frac(w),F(10))) for w in v])/216
    write_csv(FIGDATA/'fig02_endpoint_slice.csv',[dict(w_mps=w,L_m=l,U_m=u,reserve_cap_m=b,J_if_admissible=z if l<=min(u,b) else '') for w,l,u,b,z in zip(v,L,U,B,P)])
    ax=axs[0,0];ax.fill_between(v,L,np.minimum(U,B),where=L<=np.minimum(U,B),color='#a5c8c2');ax.plot(v,L,color=blue,label='Minimum');ax.plot(v,U,color=slate,ls='--',label='Maximum');ax.plot(v,B,color=orange,label='Reserve cap');ax.scatter(float(p['terminal_speed_mps']),float(p['distance_at_release_m']),s=19,color='black',zorder=3);panel(ax,'a   Release endpoints','Release speed (m/s)','Outage distance (m)');ax.legend(ncol=2)
    ax=axs[0,1];ok=L<=np.minimum(U,B);ax.plot(v[ok],P[ok]*100,color=blue);ax.scatter(float(p['terminal_speed_mps']),float(p['P_upper'])*100,s=26,color=orange);panel(ax,'b   Full-window objective','Release speed (m/s)','Maximum progress (%)')
    z=inp(R3,'nominal_optimal_witness','2');z=[r for r in z if float(r['time_since_outage_s'])<=4.000001]
    ax=axs[1,0];ax.plot(arr(z,'time_since_outage_s'),arr(z,'speed_mps'),color=blue,label='Optimal endpoint witness');ax.plot([0,.2,4],[12,12,.6],color=slate,ls='--',label='Immediate braking');panel(ax,'c   Constructive trajectories','Time since outage (s)','Speed (m/s)');ax.legend()
    rr=inp(FROZEN,'reserve_margin','2');rr=[r for r in rr if r['viable']=='1'];ax=axs[1,1];ax.plot(arr(rr,'extra_margin_m'),100*arr(rr,'P_offline'),'-o',color=blue,ms=3,label='Known release');ax.plot(arr(rr,'extra_margin_m'),100*arr(rr,'P_late'),'--s',color=teal,ms=3,label='Late braking');panel(ax,'d   Additional reserve','Extra reserve (m)','Task progress (%)');ax.legend()
    save(f,mfolder,'fig02')
def phases():
    rr=inp(FROZEN,'phase_four_regions','3');f,ax=plt.subplots(figsize=(7.02,3.15),layout='constrained')
    hs=np.unique(arr(rr,'H_m'));ds=np.unique(arr(rr,'D_s'));n=len(ds)
    mat=lambda k:arr(rr,k).reshape(len(hs),n).T
    cmap=ListedColormap(['#c7cbd0','#dce7f0','#e9c993','#a8cbbf'])
    ax.pcolormesh(hs,ds,mat('category'),cmap=cmap,shading='nearest',vmin=-.5,vmax=3.5,rasterized=False)
    ax.contour(hs,ds,mat('P_offline'),levels=[.9],colors=[blue],linewidths=1.45);ax.contour(hs,ds,mat('P_late'),levels=[.9],colors=[slate],linestyles=['--'],linewidths=1.45)
    ax.axvline(26.4,color='white',lw=1.2);panel(ax,'90% progress target','Support (m)','Outage duration (s)')
    ax.legend(handles=[Patch(color=c,label=l) for c,l in zip(cmap.colors,['Initial infeasibility','Target unreachable','Late policy misses','Late policy succeeds'])]+[Line2D([],[],color=blue,label='Known-release boundary'),Line2D([],[],color=slate,ls='--',label='Late-policy boundary')],ncol=3,bbox_to_anchor=(.5,-.24),loc='upper center',frameon=False)
    save(f,mfolder,'fig03')
def similar():
    f,axs=plt.subplots(1,3,figsize=(7.2,2.5),layout='constrained')
    rr=inp(FROZEN,'dimensionless_similarity','4');dhat=sorted({float(r['D_hat']) for r in rr})[1];z=[r for r in rr if float(r['D_hat'])==dhat and r['viable']=='1' and float(r['b_mps2'])==3]
    ax=axs[0];ref=sorted([r for r in z if float(r['V_mps'])==12],key=lambda r:float(r['H_hat']));ax.plot(arr(ref,'H_hat'),100*arr(ref,'P_reference'),color=slate,lw=1,label='Reference')
    for j,(V,mark) in enumerate([(8,'o'),(12,'s'),(16,'^')]):
        zm=sorted([r for r in z if float(r['V_mps'])==V],key=lambda r:float(r['H_hat']))[j::3];ax.plot(arr(zm,'H_hat'),100*arr(zm,'P_scaled'),mark,color=colors[j],ms=4,fillstyle='none',label=str(V)+' m/s')
    panel(ax,'a   Similarity','Scaled support, bH/V²','Progress (%)');ax.legend(fontsize=6)
    z=inp(FROZEN,'dimensionless_inverse','4');ax=axs[1]
    for r,c in zip([.8,.9,.95],colors):
        zz=[q for q in z if float(q['V_mps'])==12 and float(q['target'])==r];ax.plot(arr(zz,'D_base_s')/4,arr(zz,'H_hat_scaled'),'.-',color=c,label=f'{100*r:g}%')
    panel(ax,'b   Inverse support','Scaled duration, bD/V','Required bH/V²');ax.legend()
    zz=inp(FROZEN,'matched_twins_r4','4');ax=axs[2]
    for k,l,c in [('P_H30_7','30.7 m',blue),('P_H45','45 m',orange)]:ax.plot(arr(zz,'D_s'),100*arr(zz,k),'-o',ms=3,color=c,label=l)
    ax.axhline(90,color=slate,ls=':');panel(ax,'c   Equal age (3 s)','Outage duration (s)','Progress (%)');ax.legend()
    save(f,mfolder,'fig04')
def causal():
    f,axs=plt.subplots(1,3,figsize=(7.2,2.7),layout='constrained')
    w=inp(FROZEN,'continuous_causal_witness','5');w=[r for r in w if r['prior_id']=='equal' and float(r['H_m'])==45];ends=inp(FROZEN,'continuous_causal_endpoints','5')
    ends=[r for r in ends if r['prior_id']=='equal' and float(r['H_m'])==45]
    x=np.r_[0,arr(w,'time_s')];v=np.r_[12,arr(w,'speed_mps')]; ax=axs[0];ax.plot(x,v,color=blue,label='Unrecovered')
    for k,r in enumerate(ends):
        d=float(r['release_s']);w0=float(r['speed_mps']);xx=np.linspace(d,min(d+4,10),40);ax.plot(xx,np.minimum(12,w0+1.5*(xx-d)),color=orange,ls='--',lw=1,label='Released' if k==0 else None)
    panel(ax,'a   Observed release','Time since outage (s)','Speed (m/s)');ax.legend()
    z=inp(FROZEN,'causal_by_release','5');z=[r for r in z if float(r['H_m'])==45 and float(r['dt_s'])==.1];ax=axs[1];ds=arr(z,'D_s')
    jna=[100*(48+float(r['distance_m'])+float(C.post(C.frac(r['speed_mps']),14-C.frac(r['release_s']))))/216 for r in ends]
    for ys,c,mark,l in [(100*arr(z,'P_offline_continuous'),blue,'o','Known'),(jna,teal,'s','Causal'),(100*arr(z,'P_causal_grid'),slate,'x','Grid causal')]:ax.plot(ds,ys,marker=mark,color=c,ms=4,lw=1 if l!='Grid causal' else 0,label=l)
    panel(ax,'b   Per-release outcomes','Outage duration (s)','Progress (%)');ax.legend()
    iv=inp(INFO,'R5_information_value_full','5/6');anc=[r for r in iv if r['prior_id']=='equal' and float(r['H']) in [30.7,45,60]]
    ax=axs[2];base=np.zeros(3)
    for key,l,c in [('constraint_loss','Constraint',light),('information_value_lower','Information',orange),('policy_loss','Policy',teal)]:
        y=100*arr(anc,key);ax.bar(np.arange(3),y,bottom=base,color=c,width=.62,label=l);base+=y
    ax.set_xticks(range(3),['30.7','45','60']);panel(ax,'c   Late-policy deficit','Support (m)','Loss (pp)');ax.legend()
    save(f,mfolder,'fig05')
def info():
    rr=inp(INFO,'R5_information_value_full','6');pk=inp(INFO,'R5_information_value_peaks','6')
    f=plt.figure(figsize=(7.05,4.5),layout='constrained');gs=f.add_gridspec(2,2,height_ratios=[1.3,1]);ax=f.add_subplot(gs[0,:])
    for i,pr in enumerate(['early','equal','late']):
        z=[r for r in rr if r['prior_id']==pr];xx=arr(z,'H');lo=100*arr(z,'information_value_lower');hi=100*arr(z,'information_value_upper')
        ax.fill_between(xx,lo,hi,color=colors[i],alpha=.35);ax.plot(xx,lo,color=colors[i],ls=['--','-','-.'][i],label=pr.capitalize(),lw=1.35);ax.plot(xx,hi,'.',color=colors[i],ms=1.3);pp=next(v for v in pk if v['prior_id']==pr and v['largest_sample']=='1');ax.plot(float(pp['H']),100*float(pp['information_value_lower']),'o',ms=4,color=colors[i])
    for xx,l,align in [(26.4,'Minimum 26.4 m','left'),(120,'Sufficient 120 m','right')]:ax.axvline(xx,color=slate,ls=':',lw=.8);ax.text(xx,.96,l,ha=align,va='top',transform=ax.get_xaxis_transform(),size=7)
    ax.axvline(910/9,color=teal,ls=':',lw=.8)
    ax.annotate('Compatible from\n101.11 m',xy=(910/9,.02),xytext=(94,1.30),ha='center',size=7,color=teal,arrowprops=dict(arrowstyle='-',color=teal,lw=.7))
    panel(ax,'a   Value of observing the release time in advance','Available support (m)','Information value (pp)');ax.legend(ncol=3,loc='upper center',bbox_to_anchor=(.59,1.03));ax.set_xlim(24,131);ax.set_ylim(-.12,5.55)
    ax=f.add_subplot(gs[1,0])
    for j,pr in enumerate(['early','equal','late']):
        z=[r for r in rr if r['prior_id']==pr and 36<=float(r['H'])<=44];ax.plot(arr(z,'H'),100*arr(z,'information_value_lower'),'.-',color=colors[j],lw=1,ms=2)
        p=next(v for v in pk if v['prior_id']==pr and v['largest_sample']=='1');ax.text(float(p['H']),100*float(p['information_value_lower'])+.09,f"{float(p['H']):.2f} m",ha='center',color=colors[j],size=7)
    panel(ax,'b   Sampled peak neighbourhood','Support (m)','Information value (pp)');ax.set_ylim(2.65,5.15)
    ax=f.add_subplot(gs[1,1]);h=F(81,2);_,_,ep=C.pi_bounds(h);zz=[]
    for j,(dd,(x,w)) in enumerate(zip(C.D,ep)):
        dur=dd-C.TAU;l=C.area(C.V,w,dur,False)[0];u=C.area(C.V,w,dur,True)[0];mix=(x-C.V*C.TAU-l)/(u-l) if u!=l else 0
        ts=np.linspace(0,2,101);vs=[]
        for tt in ts:
            st=min(dur,max(F(0),C.frac(tt)-C.TAU));lower=max(0,C.V-C.B*st,w-C.A*(dur-st));upper=min(C.V,C.V+C.A*st,w+C.B*(dur-st));val=float(lower+mix*(upper-lower));vs.append(val);zz.append(dict(D_s=float(dd),H_m=float(h),time_s=tt,example_PI_speed_mps=val))
        ax.plot(ts,vs,ls=['-','--','-.',':'][j],color=[blue,teal,orange,slate][j],label=f'{float(dd):g} s')
    write_csv(FIGDATA/'fig06_PI_examples.csv',zz);panel(ax,'c   Known-release witnesses','Unrecovered prefix (s)','Speed (m/s)');ax.legend(ncol=2)
    save(f,mfolder,'fig06')
def physical():
    z=inp(TABLE,'matched_brackets','7/8');f,axs=plt.subplots(1,2,figsize=(7.06,3.0),layout='constrained');ax=axs[0];scs=list(dict.fromkeys(r['scenario'] for r in z));labels=['Straight','Curve','Two vehicles','Async. A','Async. B','Sustained leader']
    for i,sc in enumerate(scs):
        for j,plant in enumerate(['kinematic','nonlinear']):
            r=next(x for x in z if x['scenario']==sc and x['plant']==plant);p=i+(-.12 if j==0 else .12);v,u=100*float(r['lower']),100*float(r['upper']);ax.plot([v,u],[p,p],color=colors[j],lw=2);ax.plot(v,p,'o',color=colors[j],ms=3);ax.plot(u,p,'|',color=colors[j],ms=6)
    ax.set_yticks(range(6),labels);ax.invert_yaxis();panel(ax,'a   Matched progress intervals','Body progress (%)');ax.legend(handles=[Line2D([],[],color=teal,label='Kinematic'),Line2D([],[],color=blue,label='Dynamic')],loc='lower right')
    ax=axs[1]
    for j,plant in enumerate(['kinematic','nonlinear']):
        zz=[r for r in z if r['plant']==plant];ax.scatter(arr(zz,'gap_pp'),np.arange(6)+(-.12 if j==0 else .12),marker=['o','s'][j],s=18,color=colors[j])
    ax.set_xscale('log');ax.set_yticks(range(6),labels);ax.invert_yaxis();panel(ax,'b   Residual width','Gap (pp, log scale)');save(f,mfolder,'fig07')
    f,axs=plt.subplots(1,3,figsize=(7.14,2.8),layout='constrained');r=z[-1];ax=axs[0]
    ax.barh([2,1,0],100*np.array([float(r['independent']),float(r['upper']),float(r['lower'])]),color=[light,blue,teal]);ax.set_yticks([2,1,0],['Independent','Geometry','Witness']);ax.set_xlim(65,96);panel(ax,'a   Aligned pair','Body progress (%)')
    b=inp(LAT,'R5_lateral_constraint_bounds','8');cases=['G/high','S/high','G/low','S/low'];ax=axs[1];xx=np.arange(4)
    for i,r in enumerate(b):
        ax.plot([100*float(r['path_witness']),100*float(r['matched_path_upper'])],[i,i],color=teal,lw=2);ax.plot(100*float(r['path_witness']),i,'o',color=teal,ms=4);ax.plot(100*float(r['matched_path_upper']),i,'|',color=blue,ms=8)
    ax.axvline(100*float(b[0]['independent_scalar_upper']),color=slate,ls=':');ax.set_yticks(xx,cases);ax.invert_yaxis();panel(ax,'b   Exact-path model','Path progress (%)')
    c=inp(LAT,'R5_lateral_constraint_cases','8');ax=axs[2]
    for i,r in enumerate(c):
        j=[v['case_id'] for v in b].index(r['case_id']);p=j+(-.20,-.07,.07,.20)[i%4];ok=r['physical_and_scalar_pass']=='1';ax.plot(float(r['max_tire_util']),p,'o' if ok else 'x',color=teal if ok else orange,ms=4.3)
    ax.axvline(1,color=slate,ls=':');ax.set_yticks(xx,cases);ax.invert_yaxis();panel(ax,'c   Free-tracking tests','Maximum axle demand');ax.legend(handles=[Line2D([],[],ls='',marker='o',color=teal,label='Eligible'),Line2D([],[],ls='',marker='x',color=orange,label='Failed')],loc='best',fontsize=6)
    save(f,mfolder,'fig08')
def supplemental():
    f,axs=plt.subplots(1,2,figsize=(7,2.55),layout='constrained');rr=inp(FROZEN,'R2_threshold_sweep','S1')
    for m,c in [('B0_PP',blue),('B2_MPC',orange),('FF',teal)]:
        z=[r for r in rr if r['dataset']=='independent' and r['method']==m];axs[0].step(100*arr(z,'threshold'),100*arr(z,'completion_fraction'),where='post',color=c,ls=['-','--',':'][[blue,orange,teal].index(c)],label=m.replace('_',' '))
    axs[0].set_xlim(60,92);panel(axs[0],'a   Fresh-seed runs','Required progress (%)','Completion (%)');axs[0].legend()
    r=inp(FROZEN,'R2_fixed_window_reserve_trace','S1')
    for v in sorted({x['vehicle'] for x in r}):
        z=[x for x in r if x['vehicle']==v];axs[1].plot(arr(z,'time_since_outage_s'),arr(z,'body_reserve_m'),lw=1)
    axs[1].axhline(0,color=slate,ls=':');panel(axs[1],'b   Four fixed-window proxies','Time since outage (s)','Body reserve (m)');save(f,sfolder,'figS01')
def graphical():
    rr=inp(INFO,'R5_information_value_full','Graphical abstract');z=[r for r in rr if r['prior_id']=='equal'];f=plt.figure(figsize=(8,3.2),layout='constrained');gs=f.add_gridspec(2,1,height_ratios=[.40,1]);flow=f.add_subplot(gs[0]);flow.set_xlim(0,1);flow.set_ylim(0,1);flow.axis('off')
    for i,label in enumerate(['Finite spatial\nsupport','Reachable\nendpoints','Shared-history\nreference','Service-loss\nattribution','Vehicle-model\ncalibration']):
        x=.101+i*.198;flow.text(x,.49,label,ha='center',va='center',size=8.7,color=blue,bbox=dict(boxstyle='round,pad=.35',facecolor='#eaf1f5',edgecolor='none'))
        if i<4:flow.annotate('',xy=(x+.125,.49),xytext=(x+.077,.49),arrowprops=dict(arrowstyle='->',color=slate,lw=.85))
    ax=f.add_subplot(gs[1]);ax.plot(arr(z,'H'),100*arr(z,'information_value_lower'),color=blue,lw=2);ax.fill_between(arr(z,'H'),0,100*arr(z,'information_value_lower'),color='#d7e8e8');peak=max(z,key=lambda row:float(row['information_value_lower']))
    peak_h=float(peak['H']);peak_pp=100*float(peak['information_value_lower'])
    boundary=[z[0],peak,next(row for row in z if float(row['H'])==120)]
    ax.scatter(arr(boundary,'H'),100*arr(boundary,'information_value_lower'),s=24,color=[slate,orange,slate])
    ax.annotate(f'{peak_pp:.3f} pp at {peak_h:.2f} m',xy=(peak_h,peak_pp),xytext=(52,4.55),arrowprops=dict(arrowstyle='-',color=orange),size=9);panel(ax,'Value of future recovery information under finite spatial support','Available support (m)','Equal-prior information value (pp)');ax.set_xlim(22,133);ax.set_ylim(-.15,5.45)
    save(f,ROOT/'Submission_Materials','Graphical_Abstract')
    (ROOT/'Submission_Materials'/'Graphical_Abstract.svg').replace(ROOT/'Submission_Materials'/'Graphical_Abstract_Editable.svg')
def run():
    for fn in (framework,endpoint,phases,similar,causal,info,physical,supplemental,graphical):fn()
    write_csv(FIGDATA/'figure_sources.csv',sources)
if __name__=='__main__':run()
