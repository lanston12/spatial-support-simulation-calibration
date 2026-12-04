function SMPT_R3_Validation(inputPath, outputDir)
% SMPT_R3_Validation  One-click synthetic reference-model and archive audit.
% MATLAB R2020b+; base MATLAB only. No field data are generated or inferred.
% Run: SMPT_R3_Validation
% or:  SMPT_R3_Validation('C:\project\COMPLETE_SUBMISSION.zip','C:\project\R3_results')
% Place COMPLETE_SUBMISSION.zip or R2_REPRO_LIGHT.zip beside this .m file.
% Outputs are NEW, separate from R2. Synthetic results are conditional on the
% scalar model (not a lateral safety certificate or a platoon-wide bound).
% No tuning, removal or replacement of R2 observations is performed.

here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(inputPath)
    candidates={fullfile(here,'COMPLETE_SUBMISSION.zip'),fullfile(pwd,'COMPLETE_SUBMISSION.zip'), ...
        fullfile(here,'R2_REPRO_LIGHT.zip'),fullfile(pwd,'R2_REPRO_LIGHT.zip')};
    inputPath='';
    for k=1:numel(candidates)
        if isfile(candidates{k}), inputPath=candidates{k}; break; end
    end
end
if nargin<2 || isempty(outputDir), outputDir=fullfile(here,'SMPT_R3_RESULTS'); end
if ~isfolder(outputDir), mkdir(outputDir); end
% Avoid overwriting earlier experimental results.
runDir=fullfile(outputDir,['run_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
mkdir(runDir);
logid=fopen(fullfile(runDir,'RUN_REPORT.txt'),'w');
assert(logid~=-1,'Cannot create run report');
closeLog=onCleanup(@() fclose(logid)); %#ok<NASGU>
C.V=12; C.v0=12; C.a=1.5; C.b=3; C.tau=.2; C.T=18; C.t0=4;
C.H=30.7; C.D=4; C.goal=.9;
C.label='SYNTHETIC_SCALAR_REFERENCE_NOT_FIELD_VALIDATION';
C.note='H is effective fixed support after footprint and margin; one-time coasting delay, no new road information until release.';
writeJSON(fullfile(runDir,'assumptions.json'),C);
fprintf(logid,'SMPT R3 | %s\nMATLAB %s\nAll additional model outputs are synthetic mathematical experiments.\n',C.label,version);

% (1) Exact endpoint reachability and independent numerical checks.
checks=runChecks(C);
writetable(checks,fullfile(runDir,'verification_checks.csv'));
assert(all(checks.Pass),'Reference-model verification failed. See verification_checks.csv.');
nom=solveEnvelope(C);
assert(nom.feasible);
[t,x,v,res]=witness(C,nom,0.01);
assert(min(res(t<=C.D+1e-10))>=-1e-7,'Witness violated support reserve');
assert(abs(x(end)+C.V*C.t0-nom.total)<=1e-7,'Witness endpoint mismatch');
writetable(table(t,x,v,res,'VariableNames',{'time_since_outage_s','distance_m','speed_mps','stopping_reserve_m'}),fullfile(runDir,'nominal_optimal_witness.csv'));
nomTable=table(C.H,C.V,C.D,C.tau,C.a,C.b,nom.pmax,nom.plate,nom.pimmediate,nom.w,nom.xD, ...
    'VariableNames',{'H_m','V_mps','outage_s','delay_s','amax_mps2','brake_mps2','P_upper','P_late','P_immediate','terminal_speed_mps','distance_at_release_m'});
writetable(nomTable,fullfile(runDir,'nominal_reference.csv'));
fprintf(logid,'Nominal synthetic H=%.1f m, D=%.1f s, V=%.1f m/s: upper %.9f, late %.9f, immediate %.9f.\n',C.H,C.D,C.V,nom.pmax,nom.plate,nom.pimmediate);

% (2) Exact phase diagram. All fixed-grid cells are retained, including infeasible ones.
Hgrid=15:1:65; Dgrid=1:.25:8; [HH,DD]=meshgrid(Hgrid,Dgrid);
P=nan(size(HH)); PL=P; PI=P; W=P; F=false(size(HH));
for k=1:numel(HH)
    q=C; q.H=HH(k); q.D=DD(k); s=solveEnvelope(q);
    F(k)=s.feasible; P(k)=s.pmax; PL(k)=s.plate; PI(k)=s.pimmediate; W(k)=s.w;
end
writetable(table(HH(:),DD(:),F(:),P(:),PL(:),PI(:),W(:), ...
    'VariableNames',{'H_m','outage_s','initially_viable','P_upper','P_late','P_immediate','terminal_speed_mps'}),fullfile(runDir,'phase_diagram.csv'));
% Minimal support required for a specified service target: monotonic feasibility.
Vlist=[8 12 16]; Blist=[2 3 4]; TauList=[0 .2 .6]; Goals=[.8 .9 .95];
thresholdRows=zeros(numel(Vlist)*numel(Blist)*numel(TauList)*numel(Dgrid)*numel(Goals),7); j=0;
for V=Vlist
 for b=Blist
  for tau=TauList
   for D=Dgrid
    q=C; q.V=V; q.v0=V; q.b=b; q.tau=tau; q.D=D;
    for goal=Goals
     j=j+1; thresholdRows(j,:)=[V,b,tau,D,goal,requiredSupport(q,goal),V*tau+V^2/(2*b)];
    end
   end
  end
 end
end
thresholds=array2table(thresholdRows,'VariableNames',{'V_mps','brake_mps2','delay_s','outage_s','target_progress','required_support_m','initial_stop_support_m'});
writetable(thresholds,fullfile(runDir,'required_support.csv'));

% (3) Balanced factorial matched twins. Age is an independent observation label
% for the same static support interval. No random field-failure probabilities.
Age=[.1 1 3 6]; Hset=[20 26.4 29.5 30.7 35 40 45 50 60 70];
Dset=[1 2 4 6 8]; N=numel(Vlist)*numel(Blist)*numel(TauList)*numel(Dset)*numel(Hset)*numel(Age);
rows=nan(N,12); j=0;
for V=Vlist
 for b=Blist
  for tau=TauList
   for D=Dset
    for H=Hset
     q=C; q.V=V; q.v0=V; q.b=b; q.tau=tau; q.D=D; q.H=H; s=solveEnvelope(q);
     for age=Age
      j=j+1; rows(j,:)=[V,b,tau,D,H,age,s.feasible,s.pmax,s.plate,s.pimmediate,s.feasible && s.pmax>=C.goal-1e-10, s.feasible && s.plate>=C.goal-1e-10];
     end
    end
   end
  end
 end
end
fac=array2table(rows,'VariableNames',{'V_mps','brake_mps2','delay_s','outage_s','H_m','age_s','initially_viable','P_upper','P_late','P_immediate','target_attainable','late_target_met'});
writetable(fac,fullfile(runDir,'matched_factorial.csv'));
viable=fac(fac.initially_viable==1,:);
% Exact in-design minimum classification error for ANY deterministic rule using
% the specified observables. Group majority is a diagnostic, not a trained model.
feat={{'age_s'},{'age_s','V_mps','outage_s','delay_s','brake_mps2'}, ...
      {'H_m'},{'H_m','V_mps','outage_s','delay_s','brake_mps2'}};
label={'Age only';'Age + dynamics + outage';'Support only';'Support + dynamics + outage'};
[errors,mixed,ngroups]=ambiguity(viable,feat);
amb=table(label,ngroups,mixed,errors,errors/height(viable),'VariableNames',{'available_observables','groups','mixed_groups','minimum_errors','minimum_error_fraction'});
writetable(amb,fullfile(runDir,'observable_ambiguity.csv'));
% Explicit equal-age, equal-dynamics, different-support witness pair.
q=C; q.H=30.7; s1=solveEnvelope(q); q.H=45; s2=solveEnvelope(q);
twins=table([3;3],[30.7;45],[s1.pmax;s2.pmax],[s1.pmax>=C.goal;s2.pmax>=C.goal], ...
    'VariableNames',{'age_s','H_m','P_upper','target_attainable'});
writetable(twins,fullfile(runDir,'matched_twin_example.csv'));
fprintf(logid,'Factorial: %d constructed rows (%d viable); repeated ages are paired design rows, not independent samples.\n',height(fac),height(viable));
fprintf(logid,'Nominal 90%% required support: %.6f m. Matched twins P=%.6f and %.6f.\n',requiredSupport(C,.9),s1.pmax,s2.pmax);

% Publication-style, editable MATLAB figures. All figures include evidence labels.
col=[.12 .33 .52;.80 .43 .15;.28 .55 .48;.42 .43 .49];
f=figure('Visible','off','Color','w','Position',[100 100 1250 460]);
tl=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile(tl); imagePanel(ax,Hgrid,Dgrid,P,[.45 1]); hold(ax,'on');
contour(ax,Hgrid,Dgrid,P,[.9 .9],'w','LineWidth',2); plot(ax,C.H,C.D,'wo','MarkerFaceColor',col(2,:),'MarkerSize',7);
xlabel(ax,'Effective fixed support H (m)'); ylabel(ax,'Outage duration D (s)'); title(ax,'a  Attainable progress ceiling');
ax=nexttile(tl); imagePanel(ax,Hgrid,Dgrid,100*(P-PL),[0 max(1,max(100*(P(F)-PL(F))))]); hold(ax,'on');
plot(ax,C.H,C.D,'wo','MarkerFaceColor',col(2,:),'MarkerSize',7); xlabel(ax,'Effective fixed support H (m)'); ylabel(ax,'Outage duration D (s)');
title(ax,'b  Ceiling minus late braking (percentage points)');
title(tl,'Synthetic scalar reference model | white = initial stop infeasible'); saveFig(f,runDir,'Fig_R3_01_phase_diagram');

f=figure('Visible','off','Color','w','Position',[100 100 1200 780]); tl=tiledlayout(f,2,2,'Padding','compact','TileSpacing','compact');
vs=linspace(nom.lo,nom.hi,501); [L,U]=areas(C.v0,vs,C.D-C.tau,C.a,C.b,C.V); X=C.v0*C.tau+min(U,C.H-C.v0*C.tau-vs.^2/(2*C.b));
ax=nexttile(tl); plot(ax,vs,C.v0*C.tau+U,'--','Color',col(4,:),'LineWidth',1.5); hold(ax,'on');
plot(ax,vs,C.H-vs.^2/(2*C.b),'Color',col(2,:),'LineWidth',1.5); plot(ax,vs,X,'Color',col(1,:),'LineWidth',2);
plot(ax,vs,C.v0*C.tau+L,':','Color',col(3,:),'LineWidth',1.5); plot(ax,nom.w,nom.xD,'ko','MarkerFaceColor',col(1,:));
xlabel(ax,'Release speed (m/s)'); ylabel(ax,'Distance at release (m)'); title(ax,'a  Exact endpoint reachability');
legend(ax,{'Dynamic maximum','Stopping reserve limit','Feasible maximum','Dynamic minimum','Optimal release state'},'Location','best','FontSize',8); grid(ax,'on');
ax=nexttile(tl); obj=(C.V*C.t0+X+postDistance(vs,C.T-C.t0-C.D,C.a,C.V))/(C.V*C.T); plot(ax,vs,obj,'Color',col(1,:),'LineWidth',2); hold(ax,'on');
plot(ax,nom.w,nom.pmax,'ko','MarkerFaceColor',col(2,:)); yline(ax,C.goal,'--','Task target'); xlabel(ax,'Release speed (m/s)'); ylabel(ax,'Final normalized progress'); title(ax,'b  Recovery-aware objective'); grid(ax,'on');
[xl,vl]=policyTrace(C,t,'late'); [xi,vi]=policyTrace(C,t,'immediate');
ax=nexttile(tl); plot(ax,t,v,'Color',col(1,:),'LineWidth',2); hold(ax,'on'); plot(ax,t,vl,'--','Color',col(2,:),'LineWidth',1.7); plot(ax,t,vi,':','Color',col(3,:),'LineWidth',1.7); xline(ax,C.D,'k--','Release'); xlabel(ax,'Time since outage (s)'); ylabel(ax,'Speed (m/s)'); title(ax,'c  Feasible trajectories'); legend(ax,{'Offline ceiling witness','Late braking','Immediate braking'},'Location','best','FontSize',8); grid(ax,'on');
ax=nexttile(tl); plot(ax,t,(C.V*C.t0+x)/(C.V*C.T),'Color',col(1,:),'LineWidth',2); hold(ax,'on'); plot(ax,t,(C.V*C.t0+xl)/(C.V*C.T),'--','Color',col(2,:),'LineWidth',1.7); plot(ax,t,(C.V*C.t0+xi)/(C.V*C.T),':','Color',col(3,:),'LineWidth',1.7); yline(ax,C.goal,'--','Task target'); xline(ax,C.D,'k--'); xlabel(ax,'Time since outage (s)'); ylabel(ax,'Normalized distance to full-window target'); title(ax,'d  Service cost through recovery'); grid(ax,'on');
title(tl,'Synthetic reference: offline release-aware bound, not a causal controller'); saveFig(f,runDir,'Fig_R3_02_exact_frontier');

f=figure('Visible','off','Color','w','Position',[100 100 1250 460]); tl=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile(tl); hold(ax,'on'); for ii=1:numel(Vlist)
    z=thresholds(thresholds.V_mps==Vlist(ii) & thresholds.brake_mps2==3 & thresholds.delay_s==.2 & thresholds.target_progress==.9,:);
    plot(ax,z.outage_s,z.required_support_m,'Color',col(ii,:),'LineWidth',2,'DisplayName',sprintf('%g m/s',Vlist(ii)));
end
xlabel(ax,'Outage duration (s)'); ylabel(ax,'Minimum effective support (m)'); title(ax,'a  Support requirement for 90% task progress'); legend(ax,'Location','northwest'); grid(ax,'on');
ax=nexttile(tl); barh(ax,100*amb.minimum_error_fraction,'FaceColor',col(1,:)); set(ax,'YTick',1:4,'YTickLabel',label,'YDir','reverse'); xlabel(ax,'Minimum in-design label error (%)'); title(ax,'b  Observable ambiguity (viable cases only)'); grid(ax,'on');
title(tl,'Synthetic matched design | descriptive fractions, not field probabilities'); saveFig(f,runDir,'Fig_R3_03_support_requirement');

% (4) Frozen R2 archive audit; optional if no source archive is present.
archiveOK=false;
if ~isempty(inputPath)
    try
        archiveOK=auditArchive(inputPath,runDir,col,logid);
    catch ME
        fprintf(logid,'ARCHIVE AUDIT FAILED: %s\n',getReport(ME,'basic','hyperlinks','off'));
        warning('R2 archive audit failed: %s. No archive conclusions should be used.',ME.message);
    end
else
    fprintf(logid,'R2 archive unavailable: synthetic results only. Provide original COMPLETE_SUBMISSION.zip.\n');
end
fprintf(logid,'ARCHIVE_AUDIT_OK=%d\n',archiveOK);
fprintf(logid,['Limits: scalar straight-road, bounded speed/acceleration, fixed support, independent follower, ', ...
    'one-time coasting delay, immediate release of constraint on reacquisition. The offline solver knows release time. ', ...
    'No road geometry, radar coupling, tyre/steering constraints or field validation. ', ...
    'Do not subtract the scalar ceiling from R2 progress as a causal-controller gap unless all assumptions are matched.\n']);
fprintf('SMPT R3 results: %s\n',runDir);
end

function [L,U]=areas(v,w,d,a,b,V)
% Exact integrals of the pointwise lower/upper feasible speed envelopes.
t=min(d,max(0,(w+b*d-v)/(a+b))); pk=v+a*t;
U=.5*(v+pk).*t+.5*(w+pk).*(d-t); mask=pk>V;
U(mask)=V*d-(V-v)^2/(2*a)-(V-w(mask)).^2/(2*b);
t=min(d,max(0,(v-w+a*d)/(a+b))); vl=v-b*t;
L=.5*(v+vl).*t+.5*(w+vl).*(d-t); mask=vl<0;
L(mask)=v^2/(2*b)+w(mask).^2/(2*a);
end

function g=postDistance(w,R,a,V)
q=min(R,max(0,(V-w)/a)); g=w.*q+.5*a*q.^2+V*(R-q);
end

function s=solveEnvelope(c)
% Endpoint problem is exact for the declared continuous scalar model.
% Numerical scalar maximization with feasible-interval bisection.
s=struct('feasible',false,'pmax',NaN,'plate',NaN,'pimmediate',NaN,'w',NaN,'xD',NaN,'total',NaN,'lo',NaN,'hi',NaN,'alpha',NaN);
V=c.V; v=c.v0; b=c.b; a=c.a; D=c.D; tau=c.tau; R=c.T-c.t0-D;
assert(v>=0 && v<=V && V>0 && a>0 && b>0 && D>=tau && tau>=0 && R>=0 && c.H>=0);
d=D-tau; x0=v*tau; h=c.H-x0;
if h<v^2/(2*b)-1e-9, return; end
lo=max(0,v-b*d); hi=min(V,v+a*d);
if reserveNeed(lo,v,d,a,b,V)>h+1e-8, return; end
if reserveNeed(hi,v,d,a,b,V)>h+1e-10
    low=lo; high=hi;
    for k=1:52
        mid=(low+high)/2;
        if reserveNeed(mid,v,d,a,b,V)<=h, low=mid; else, high=mid; end
    end
    hi=low;
end
fn=@(w) endpointObjective(w,c,d,h,x0,R);
if hi-lo>1e-10
    opts=optimset('TolX',1e-10,'Display','off'); wm=fminbnd(@(w)-fn(w),lo,hi,opts);
    candidates=[lo wm hi];
else
    candidates=lo;
end
vals=arrayfun(fn,candidates); [val,ix]=max(vals); w=candidates(ix);
[L,U]=areas(v,w,d,a,b,V); z=min(U,h-w^2/(2*b)); z=max(L,z);
s.feasible=true; s.total=V*c.t0+val; s.pmax=s.total/(V*c.T); s.w=w; s.xD=x0+z; s.lo=lo; s.hi=hi;
s.alpha=0; if U-L>1e-10, s.alpha=min(1,max(0,(z-L)/(U-L))); end
% The comparison policies are feasible under the same one-time delay.
% The supplied designs use v0=V. For v0<V, late means coast then brake,
% not a claim of maximum distance. Release always permits acceleration.
[xl,wl]=policyTrace(c,D,'late'); [xi,wi]=policyTrace(c,D,'immediate');
s.plate=(V*c.t0+xl+postDistance(wl,R,a,V))/(V*c.T);
s.pimmediate=(V*c.t0+xi+postDistance(wi,R,a,V))/(V*c.T);
assert(s.pmax>=max(s.plate,s.pimmediate)-1e-8,'Ceiling below a feasible comparison policy');
end

function q=reserveNeed(w,v,d,a,b,V)
[L,~]=areas(v,w,d,a,b,V); q=L+w^2/(2*b);
end
function val=endpointObjective(w,c,d,h,x0,R)
[~,U]=areas(c.v0,w,d,c.a,c.b,c.V);
val=x0+min(U,h-w.^2/(2*c.b))+postDistance(w,R,c.a,c.V);
end

function H=requiredSupport(c,goal)
% Direct inverse endpoint problem: minimize required support for a target.
% Equivalent to bisection of solveEnvelope, but substantially faster.
v=c.v0; V=c.V; b=c.b; a=c.a; d=c.D-c.tau; x0=v*c.tau; R=c.T-c.t0-c.D;
need=goal*V*c.T-V*c.t0-x0;
lo=max(0,v-b*d); hi=min(V,v+a*d);
if unrestrictedEndpoint(hi,v,d,a,b,V,R)<need-1e-9, H=NaN; return; end
if unrestrictedEndpoint(lo,v,d,a,b,V,R)<need-1e-10
    low=lo; high=hi;
    for k=1:48
        mid=(low+high)/2;
        if unrestrictedEndpoint(mid,v,d,a,b,V,R)>=need, high=mid; else, low=mid; end
    end
    lo=high;
end
fn=@(w) supportObjective(w,v,d,a,b,V,R,need,x0);
if hi-lo>1e-10
    wm=fminbnd(fn,lo,hi,optimset('TolX',1e-10,'Display','off'));
    H=min([fn(lo),fn(wm),fn(hi)]);
else
    H=fn(lo);
end
H=max(H,x0+v^2/(2*b));
end
function z=unrestrictedEndpoint(w,v,d,a,b,V,R)
[~,U]=areas(v,w,d,a,b,V); z=U+postDistance(w,R,a,V);
end
function H=supportObjective(w,v,d,a,b,V,R,need,x0)
[L,~]=areas(v,w,d,a,b,V); H=x0+max(L,need-postDistance(w,R,a,V))+w^2/(2*b);
end

function [x,v]=policyTrace(c,t,kind)
% Coasting until a safe brake switching time, then maximum braking.
if strcmp(kind,'late'), ts=max(c.tau,(c.H-c.v0^2/(2*c.b))/max(c.v0,eps)); else, ts=c.tau; end
z=min(t,c.D); coast=min(z,ts); q=min(max(0,z-ts),c.v0/c.b);
x=c.v0*coast+c.v0*q-.5*c.b*q.^2; v=c.v0-c.b*q;
if any(t>c.D)
    [xd,vd]=policyTrace(c,c.D,kind); R=t(t>c.D)-c.D;
    x(t>c.D)=xd+postDistance(vd,R,c.a,c.V); v(t>c.D)=min(c.V,vd+c.a*R);
end
end

function [t,x,v,res]=witness(c,s,step)
% Convex mixture of upper/lower velocity envelopes reaches the optimal state.
% Include all envelope breakpoints to make trapezoidal integration exact.
d=c.D-c.tau; w=s.w; v0=c.v0; V=c.V; a=c.a; b=c.b;
k=[0,d,(w+b*d-v0)/(a+b),(v0-w+a*d)/(a+b),(V-v0)/a, ...
    d-(V-w)/b,v0/b,d-w/a];
k=k(k>=0 & k<=d); tend=c.T-c.t0;
t=unique([0:step:tend, c.tau,c.D,tend,c.tau+k,c.D+(V-w)/a]); t=t(t>=0 & t<=tend+1e-12)';
v=zeros(size(t)); v(t<=c.tau)=v0; ix=t>c.tau & t<=c.D; q=t(ix)-c.tau;
upper=min([V*ones(size(q)),v0+a*q,w+b*(d-q)],[],2);
lower=max([zeros(size(q)),v0-b*q,w-a*(d-q)],[],2);
v(ix)=s.alpha*upper+(1-s.alpha)*lower; ix=t>c.D; v(ix)=min(V,w+a*(t(ix)-c.D));
x=cumtrapz(t,v); res=c.H-x-v.^2/(2*b); res(t>c.D+1e-10)=NaN;
assert(max(v)<=V+1e-8 && min(v)>=-1e-8);
dt=diff(t); dv=diff(v); good=dt>1e-8; slopes=dv(good)./dt(good);
assert(all(slopes>=-b-1e-7 & slopes<=a+1e-7),'Witness acceleration bound violated');
end

function tab=runChecks(C)
% Deterministic analytic cases plus independent dense numerical integration.
name={}; err=[]; tol=[];
q=C; q.H=200; z=solveEnvelope(q); name{end+1,1}='unrestricted cruise'; err(end+1,1)=abs(z.pmax-1); tol(end+1,1)=1e-9;
q=C; q.H=q.v0*q.tau+q.v0^2/(2*q.b)-.01; z=solveEnvelope(q); name{end+1,1}='initial nonviability'; err(end+1,1)=double(z.feasible); tol(end+1,1)=0;
q.H=q.H+.01; z=solveEnvelope(q); name{end+1,1}='boundary forces immediate braking'; err(end+1,1)=abs(z.pmax-z.pimmediate); tol(end+1,1)=1e-8;
q=C; q.D=q.tau; q.H=100; z=solveEnvelope(q); name{end+1,1}='release at reaction delay'; err(end+1,1)=abs(z.pmax-1); tol(end+1,1)=1e-9;
% Check formula against direct quadrature at fixed terminal speeds.
for qid=1:6
    q=C; q.D=1+qid; q.V=8+qid; q.v0=q.V-.5; q.b=2+.3*qid; q.a=1+.1*qid;
    d=q.D-q.tau; vlo=max(0,q.v0-q.b*d); vhi=min(q.V,q.v0+q.a*d); w=vlo+.37*(vhi-vlo);
    [L,U]=areas(q.v0,w,d,q.a,q.b,q.V); t=linspace(0,d,20001);
    uu=min([q.V*ones(size(t));q.v0+q.a*t;w+q.b*(d-t)],[],1);
    ll=max([zeros(size(t));q.v0-q.b*t;w-q.a*(d-t)],[],1);
    name{end+1,1}=sprintf('quadrature_%d',qid); err(end+1,1)=max(abs([L-trapz(t,ll),U-trapz(t,uu)])); tol(end+1,1)=1e-5;
end
% Independent terminal-speed enumeration with numerical time integration,
% no use of analytic areas or fminbnd for this reference check.
for H=[29.5 30.7 45 60]
    q=C; q.H=H; z=solveEnvelope(q); d=q.D-q.tau; R=q.T-q.t0-q.D;
    t=linspace(0,d,2001); ugrid=linspace(max(0,q.v0-q.b*d),min(q.V,q.v0+q.a*d),4001); best=-Inf;
    for w=ugrid
        uu=min([q.V*ones(size(t));q.v0+q.a*t;w+q.b*(d-t)],[],1);
        ll=max([zeros(size(t));q.v0-q.b*t;w-q.a*(d-t)],[],1);
        xmax=min(trapz(t,uu),H-q.v0*q.tau-w*w/(2*q.b));
        if xmax>=trapz(t,ll)-1e-8
            tr=linspace(0,R,2001); post=trapz(tr,min(q.V,w+q.a*tr));
            best=max(best,(q.V*q.t0+q.v0*q.tau+xmax+post)/(q.V*q.T));
        end
    end
    name{end+1,1}=sprintf('independent_grid_H_%g',H); err(end+1,1)=abs(z.pmax-best); tol(end+1,1)=5e-4;
    [tt,xx,~,rr]=witness(q,z,.02);
    name{end+1,1}=sprintf('constructive_witness_H_%g',H); err(end+1,1)=max(abs(xx(end)+q.V*q.t0-z.total),max(0,-min(rr(tt<=q.D+1e-10)))); tol(end+1,1)=1e-7;
end
% Inverse problem is checked against the forward problem, including a lower perturbation.
for target=[.8 .9 .95]
    q=C; q.H=requiredSupport(q,target); z=solveEnvelope(q);
    name{end+1,1}=sprintf('inverse_target_%g',target); err(end+1,1)=max(0,target-z.pmax); tol(end+1,1)=1e-7;
    if q.H>q.v0*q.tau+q.v0^2/(2*q.b)+.001
        q.H=q.H-.001; z=solveEnvelope(q);
        name{end+1,1}=sprintf('inverse_minimality_%g',target); err(end+1,1)=double(z.feasible && z.pmax>=target-1e-9); tol(end+1,1)=0;
    end
end
% Monotonicity in support for a fixed design.
p=[]; for H=27:2:65, q=C; q.H=H; z=solveEnvelope(q); p(end+1)=z.pmax; end %#ok<AGROW>
name{end+1,1}='monotonicity in effective support'; err(end+1,1)=max(0,-min(diff(p))); tol(end+1,1)=1e-8;
tab=table(name,err,tol,err<=tol,'VariableNames',{'Check','AbsoluteError','Tolerance','Pass'});
end

function [errors,mixed,ngroups]=ambiguity(T,features)
n=numel(features); errors=zeros(n,1); mixed=errors; ngroups=errors; y=T.target_attainable;
for k=1:n
    X=table2array(T(:,features{k})); [~,~,g]=unique(X,'rows');
    pos=accumarray(g,y); total=accumarray(g,1); neg=total-pos;
    errors(k)=sum(min(pos,neg)); mixed(k)=sum(pos>0 & neg>0); ngroups(k)=numel(pos);
end
end

function ok=auditArchive(path,runDir,col,logid)
% Read only original archived inputs. Never call simulated data 'measured'.
ok=false; tmp=tempname; mkdir(tmp); cleanup=onCleanup(@() rmdir(tmp,'s')); %#ok<NASGU>
if isfolder(path)
    root=path;
else
    unzip(path,tmp); root=tmp;
end
locked=findOne(root,'locked.csv',fullfile('repro','results'));
if isempty(locked)
    zz=findOne(root,'R2_REPRO_LIGHT.zip','reproduction');
    if isempty(zz), zz=findOne(root,'R2_REPRO_LIGHT.zip',''); end
    assert(~isempty(zz),'R2 archive not found'); inner=fullfile(tmp,'inner'); mkdir(inner); unzip(zz,inner); root=inner;
    locked=findOne(root,'locked.csv',fullfile('repro','results'));
end
ind=findOne(root,'independent.csv',fullfile('repro','results')); hist=findOne(root,'historical_fixed.csv',fullfile('repro','results'));
assert(~isempty(locked) && ~isempty(ind) && ~isempty(hist),'Frozen R2 CSV files missing');
L=readtable(locked,'TextType','string'); I=readtable(ind,'TextType','string'); H=readtable(hist,'TextType','string');
assert(height(L)==320 && height(I)==80 && height(H)==752,'Unexpected frozen design sizes');
assert(numel(unique(L.case+"|"+L.method+"|"+L.model+"|"+string(L.seed)))==320,'Duplicate main-design keys');
assert(numel(unique(I.case+"|"+I.method+"|"+I.model+"|"+string(I.seed)))==80,'Duplicate new-seed keys');
assert(numel(unique(H.case+"|"+H.method+"|"+H.model+"|"+string(H.seed)))==752,'Duplicate historical keys');
assert(isempty(intersect(unique(L.seed),unique(I.seed))),'Seed sets overlap');
methods=["B0_PP","B1_SMOOTH","FF","B2_MPC","B3_TIMEOUT","B4_SLOW","B5_COVERAGE","B7_ORACLE"];
labels={'PP','Smoothed PP','FF','MPC','Timeout','Fixed slowdown','Coverage','Oracle (separate)'};
threshold=.5:.005:.995; Tset={L,I,H}; setNames={'locked','independent','historical_fixed'};
rows=cell(0,6); summary=cell(0,7);
for j=1:3
    T=Tset{j}; ph=physical(T); assert(all(double(T.completed)==double(ph & T.progress>=.9)),'Archived completion mismatch');
    for k=1:8
        ix=T.method==methods(k); n=sum(ix); if n==0, continue; end
        summary(end+1,:)={setNames{j},char(methods(k)),n,sum(ph(ix)),sum(T.completed(ix)),sum(ph(ix)&T.min_stop_reserve(ix)<0),mean(T.progress(ix))}; %#ok<AGROW>
        for th=threshold
            done=sum(ix & ph & T.progress>=th);
            rows(end+1,:)={setNames{j},char(methods(k)),th,n,done,done/n}; %#ok<AGROW>
        end
    end
end
S=cell2table(summary,'VariableNames',{'dataset','method','n','physical_pass','completion_90','physical_pass_negative_stop_reserve','mean_progress'});
writetable(S,fullfile(runDir,'R2_archive_summary.csv'));
A=table(string(rows(:,1)),string(rows(:,2)),cell2mat(rows(:,3)),cell2mat(rows(:,4)),cell2mat(rows(:,5)),cell2mat(rows(:,6)), ...
    'VariableNames',{'dataset','method','progress_threshold','n','completed','completion_fraction'});
writetable(A,fullfile(runDir,'R2_threshold_sweep.csv'));
% Exact paired motion summaries versus policy-flag-dependent service.
X=L(L.method=="B2_MPC",:); Y=L(L.method=="B5_COVERAGE",:);
kx=X.case+"|"+X.model+"|"+string(X.seed); ky=Y.case+"|"+Y.model+"|"+string(Y.seed); [match,iy]=ismember(kx,ky);
assert(all(match) && numel(unique(iy))==40,'MPC/coverage pairing failed'); Y=Y(iy,:);
paired=table(X.case,X.model,X.seed,Y.progress-X.progress,Y.road_margin-X.road_margin,Y.rmse-X.rmse,Y.qp_failures-X.qp_failures,Y.team_seconds-X.team_seconds, ...
    'VariableNames',{'case_id','model','seed','delta_progress','delta_margin_m','delta_rmse_m','delta_qp','delta_team_service_s'});
writetable(paired,fullfile(runDir,'R2_matched_metric_pairs.csv'));
assert(max(abs(paired.delta_progress))<=1e-9 && max(abs(paired.delta_margin_m))<=1e-9 && max(abs(paired.delta_rmse_m))<=1e-9 && all(paired.delta_qp==0),'Expected R2 pair equivalence does not hold');
fprintf(logid,'R2 audit: main physical passes %d/%d; new-seed physical passes %d/%d; new-seed completions %d.\n',sum(physical(L)),height(L),sum(physical(I)),height(I),sum(I.completed));
fprintf(logid,'R2 paired summary: B2/B5 mean service %.6f / %.6f s; mean delta %.6f s.\n',mean(X.team_seconds),mean(Y.team_seconds),mean(paired.delta_team_service_s));
% Plot threshold profiles with oracle explicitly labelled and separate line style.
f=figure('Visible','off','Color','w','Position',[100 100 1300 500]); tl=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
colors=lines(8);
for j=1:2
 ax=nexttile(tl); hold(ax,'on');
 for k=1:8
    z=A(strcmp(A.dataset,setNames{j}) & strcmp(A.method,char(methods(k))),:); if isempty(z), continue; end
    ls='-'; if k==8, ls='--'; end
    plot(ax,z.progress_threshold,100*z.completion_fraction,ls,'LineWidth',1.6,'Color',colors(k,:),'DisplayName',labels{k});
 end
 xline(ax,.9,'k:','Frozen criterion'); ylim(ax,[0 105]); grid(ax,'on'); xlabel(ax,'Required normalized progress'); ylabel(ax,'Physical-pass completion (%)'); title(ax,setNames{j},'Interpreter','none'); legend(ax,'Location','southwest','FontSize',8);
end
title(tl,'Frozen R2 simulated archive | threshold sensitivity, no controller reruns'); saveFig(f,runDir,'Fig_R3_04_R2_thresholds');

f=figure('Visible','off','Color','w','Position',[100 100 1200 500]); tl=tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile(tl); hold(ax,'on'); plot(ax,1:40,paired.delta_team_service_s,'o-','Color',col(1,:),'MarkerSize',4); yline(ax,0,'k--'); xlabel(ax,'Paired configuration–plant index'); ylabel(ax,'Coverage minus MPC service (s)'); title(ax,'a  Equal motion summaries, unequal service'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on');
for k=1:7
 ix=L.method==methods(k); scatter(ax,L.min_stop_reserve(ix),L.progress(ix),24,colors(k,:),'filled','DisplayName',labels{k});
end
xline(ax,0,'k--'); yline(ax,.9,'k:'); xlabel(ax,'Minimum logged stopping reserve (m)'); ylabel(ax,'Task progress'); title(ax,'b  Reserve diagnostic vs realized progress'); legend(ax,'Location','best','FontSize',8); grid(ax,'on');
title(tl,'Frozen R2 simulated archive | reserve is not a collision or safety label'); saveFig(f,runDir,'Fig_R3_05_R2_metric_dependence');
ok=true;
end

function q=physical(T)
q=T.road_margin>=0 & T.clearance>0 & T.max_tire_util<=1.0001 & T.max_steer<=.450001 & T.max_rate<=.350001 & T.longitudinal_violation==0;
assert(all(isfinite(T.progress)) && all(isfinite(T.road_margin)) && all(isfinite(T.clearance)) && all(isfinite(T.max_tire_util)),'Nonfinite archived records require explicit review');
end
function p=findOne(root,name,prefer)
a=dir(fullfile(root,'**',name)); p='';
for k=1:numel(a)
 if a(k).isdir, continue; end
 if isempty(prefer) || endsWith(a(k).folder,prefer), p=fullfile(a(k).folder,a(k).name); return; end
end
end
function imagePanel(ax,x,y,z,clim)
h=imagesc(ax,x,y,z); set(h,'AlphaData',isfinite(z)); set(ax,'YDir','normal','Color','w'); colormap(ax,parula(256)); caxis(ax,clim); colorbar(ax); box(ax,'on');
end
function saveFig(f,dir,name)
set(findall(f,'-property','FontName'),'FontName','Arial');
try
    exportgraphics(f,fullfile(dir,[name '.pdf']),'ContentType','vector');
    exportgraphics(f,fullfile(dir,[name '.png']),'Resolution',300);
catch
    set(f,'PaperPositionMode','auto');
    print(f,fullfile(dir,[name '.pdf']),'-dpdf','-painters','-bestfit');
    print(f,fullfile(dir,[name '.png']),'-dpng','-r300');
end
savefig(f,fullfile(dir,[name '.fig'])); close(f);
end
function writeJSON(path,obj)
fid=fopen(path,'w'); assert(fid~=-1); fprintf(fid,'%s',jsonencode(obj)); fclose(fid);
end
