function SMPT_R4_Validation(inputPath,outputDir,pythonExe,resumeDir)
% R4: fixed-support reachability, nonanticipative lattice reference, matched
% plant hierarchy, and frozen R2 compatibility audit. MATLAB R2020b+.
% Base MATLAB for core. Companion Python bridge uses NumPy and frozen R2 code.
% Run: SMPT_R4_Validation('COMPLETE_SUBMISSION.zip','SMPT_R4_RESULTS','python')
% No source records are changed. No empirical vehicle validation is claimed.
% R4.1 operational hotfix: diagnostics, Python discovery, and core checkpoint resume.
% Scientific parameters, solver tolerances, and reference/plant algorithms are unchanged.
here=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(inputPath), inputPath=findArchive(here); end
if nargin<2 || isempty(outputDir), outputDir=fullfile(here,'SMPT_R4_RESULTS'); end
if nargin<3, pythonExe=''; end
if nargin<4, resumeDir=''; end
inputPath=char(inputPath); outputDir=char(outputDir); resumeDir=char(resumeDir);
if ~isfolder(outputDir), mkdir(outputDir); end
[ok,attr]=fileattrib(outputDir); if ok, outputDir=attr.Name; end
if isfile(inputPath), [ok,attr]=fileattrib(inputPath); if ok, inputPath=attr.Name; end; end
if isfolder(resumeDir), [ok,attr]=fileattrib(resumeDir); if ok, resumeDir=attr.Name; end; end
runDir=fullfile(outputDir,['run_' datestr(now,'yyyymmdd_HHMMSS_FFF')]); mkdir(runDir);
fid=fopen(fullfile(runDir,'RUN_REPORT.txt'),'w'); assert(fid>=0); guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf('R4.1 output directory: %s\n',runDir);
fprintf(fid,'R4.2 operational hotfix; original scientific parameters and tolerances retained.\n');
fprintf(fid,'Archive: %s\nResume from: %s\n',inputPath,resumeDir);
C=struct('V',12,'v0',12,'a',1.5,'b',3,'tau',.2,'T',18,'t0',4,'H',30.7,'D',4,'goal',.9);
Ds=[2 4 6 8]; prior=[.25 .25 .25 .25]; Hs=[30.7 45 60]; steps=[.2 .1];
if isempty(resumeDir)
    fprintf('Stage 1/3: MATLAB core verification and reference plans...\n');
writeJSON(fullfile(runDir,'assumptions.json'),struct('scalar',C,'release_times',Ds,'release_probabilities',prior,'support_values',Hs,'lattice_steps',steps,'grid_stop','Exact grid braking reserve, including final fractional-rate step.','note','Fixed support on integrated body-forward travel; finite-lattice exact conditional on grid. Unknown release time; all policies see actual release only when it occurs. Matched plant experiments are new numerical experiments, not original R2 field or fault validation.'));
checks=cell(0,4); S=solveEnvelope(C);
checks=check(checks,'R3 nominal reference',abs(S.pmax-.812247),2e-6);
% 1. Exact phase categories and continuous threshold robustness.
Hg=15:.5:70; Dg=1:.125:8; [HH,DD]=meshgrid(Hg,Dg); U=nan(size(HH)); L=U; I=U; cls=zeros(size(HH));
for k=1:numel(HH)
    q=C; q.H=HH(k); q.D=DD(k); s=solveEnvelope(q);
    if ~s.feasible, continue; end
    U(k)=s.pmax; L(k)=s.plate; I(k)=s.pimmediate;
    cls(k)=1+(s.pmax>=q.goal-1e-9)+(s.plate>=q.goal-1e-9);
end
checks=check(checks,'phase ceiling dominates feasible baselines',max([0;L(isfinite(U))-U(isfinite(U));I(isfinite(U))-U(isfinite(U))]),1e-7);
writetable(table(HH(:),DD(:),U(:),L(:),I(:),cls(:),'VariableNames',{'H_m','D_s','P_offline','P_late','P_immediate','category'}),fullfile(runDir,'phase_four_regions.csv'));
counts=accumarray(cls(:)+1,1,[4 1]); writetable(table((0:3)',counts,counts/numel(cls),'VariableNames',{'category','grid_cells','design_fraction'}),fullfile(runDir,'phase_counts.csv'));
colors=[.72 .74 .77;.78 .40 .36;.91 .70 .31;.24 .55 .48]; col=[.15 .34 .55;.80 .43 .16;.24 .55 .48;.42 .44 .48];
f=fig([1250 490]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl); imagesc(ax,Hg,Dg,cls); axis(ax,'xy'); colormap(ax,colors); caxis(ax,[-.5 3.5]); hold(ax,'on');
contour(ax,Hg,Dg,U,[.9 .9],'k-','LineWidth',1.5); contour(ax,Hg,Dg,L,[.9 .9],'k--','LineWidth',1.3); plot(ax,C.H,C.D,'wo','MarkerFaceColor',col(1,:));
cb=colorbar(ax); cb.Ticks=0:3; cb.TickLabels={'Initial stop infeasible','Target unreachable','Reachable, late misses','Late meets target'}; xlabel(ax,'Effective support (m)'); ylabel(ax,'Outage (s)'); title(ax,'a  Four mutually exclusive regions');
ax=nexttile(tl); im=imagesc(ax,Hg,Dg,100*(U-L)); set(im,'AlphaData',isfinite(U)); axis(ax,'xy'); colormap(ax,parula); colorbar(ax); xlabel(ax,'Effective support (m)'); ylabel(ax,'Outage (s)'); title(ax,'b  Offline ceiling minus late braking (pp)'); saveFig(f,runDir,'Fig_R4_01_failure_regions');
% 2. Safe witness and added reserve: H_eff=H-m, not a stochastic claim.
margins=[0 .5 1 2 4]; rrows=nan(numel(margins),7); tr=[];
for k=1:numel(margins)
    q=C; q.H=C.H-margins(k); z=solveEnvelope(q); rrows(k,:)=[margins(k),q.H,z.feasible,z.pmax,z.plate,z.pimmediate,NaN];
    if ~z.feasible, continue; end
    [t,x,v,r]=witness(q,z,.01); rrows(k,7)=min(r(t<=q.D+1e-9));
    checks=check(checks,sprintf('witness margin %.1f m',margins(k)),max([0,-rrows(k,7),abs(x(end)+q.V*q.t0-z.total)]),1e-7);
    for j=1:numel(t), tr(end+1,:)=[margins(k),t(j),x(j),v(j),r(j),r(j)+margins(k),double(t(j)<=q.D+1e-9)]; end %#ok<AGROW>
end
R=array2table(rrows,'VariableNames',{'extra_margin_m','effective_H_m','viable','P_offline','P_late','P_immediate','min_effective_reserve_m'}); writetable(R,fullfile(runDir,'reserve_margin.csv'));
W=array2table(tr,'VariableNames',{'extra_margin_m','time_s','x_m','v_mps','effective_reserve_m','physical_budget_reserve_m','during_outage'}); writetable(W,fullfile(runDir,'reserve_witnesses.csv'));
f=fig([1100 430]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
for k=1:height(R), z=W(W.extra_margin_m==R.extra_margin_m(k)&W.during_outage==1,:); if isempty(z), continue; end; plot(ax,z.time_s,z.physical_budget_reserve_m,'LineWidth',1.5,'DisplayName',sprintf('%.1f m extra',R.extra_margin_m(k))); end
xlabel(ax,'Time since outage (s)'); ylabel(ax,'Reserve to nominal support (m)'); yline(ax,0,'k:'); legend(ax,'Location','best'); title(ax,'a  Constructive reserve witnesses'); grid(ax,'on');
ax=nexttile(tl); plot(ax,R.extra_margin_m,100*[R.P_offline R.P_late R.P_immediate],'-o','LineWidth',1.5); xlabel(ax,'Extra deterministic reserve (m)'); ylabel(ax,'Final progress (%)'); legend(ax,{'Offline','Late','Immediate'},'Location','best'); title(ax,'b  Cost of additional reserve'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_02_margin_witness');
% 3. Nonanticipative dynamic programming. Exact on the declared lattice.
% All releases have a common history before they are observed. Solve separate
% singleton distributions for the perfect-information reference ON SAME GRID.
Drows=[]; Srows=[]; Trows=[]; PRows=[]; plans=struct('H',{},'time',{},'v',{});
for H=Hs
    q=C; q.H=H;
    O=zeros(size(Ds)); for j=1:numel(Ds), q.D=Ds(j); z=solveEnvelope(q); O(j)=z.pmax; end
    for dt=steps
        cdp=lattice(q,Ds,prior,dt,true); [tc,xc,vc,pc]=roll(q,Ds,cdp,'optimal'); %#ok<ASGLU>
        [~,~,~,pg]=roll(q,Ds,cdp,'greedy'); [~,~,~,pi]=roll(q,Ds,cdp,'immediate');
        oo=zeros(size(Ds)); for j=1:numel(Ds), d1=lattice(q,Ds(j),1,dt,false); oo(j)=d1.value; end
        eO=dot(prior,O); eG=dot(prior,oo); eC=dot(prior,pc); eL=dot(prior,pg); eI=dot(prior,pi);
        checks=check(checks,sprintf('DP value vs rollout H%.1f dt%.2f',H,dt),abs(cdp.value-eC),1e-9);
        checks=check(checks,sprintf('nested policy values H%.1f dt%.2f',H,dt),max([0,max(oo-O),max(pc-oo),eL-eC,eI-eC]),1e-8);
        Drows(end+1,:)=[H,dt,eO,eG,eC,eL,eI,1-eG,eG-eC,eC-eL,eO-eG,eO-eC]; %#ok<AGROW>
        for j=1:numel(Ds), Srows(end+1,:)=[H,dt,Ds(j),prior(j),O(j),oo(j),pc(j),pg(j),pi(j)]; end %#ok<AGROW>
        if dt==steps(end)
            plans(end+1)=struct('H',H,'time',tc(:)','v',vc(:)'); %#ok<AGROW>
            for j=1:numel(tc), Trows(end+1,:)=[H,tc(j),xc(j),vc(j),H-xc(j)-vc(j)^2/(2*q.b)]; end %#ok<AGROW>
        end
    end
    % Prior sensitivity: fix prior before optimization; compare on same lattice.
    for pp=[.55 .25 .15 .05; .05 .15 .25 .55]'
        p=pp'; d=lattice(q,Ds,p,.2,true); [~,~,~,pc]=roll(q,Ds,d,'optimal'); [~,~,~,pg]=roll(q,Ds,d,'greedy');
        for j=1:numel(Ds), PRows(end+1,:)=[H,.2,p(1),Ds(j),p(j),O(j),pc(j),pg(j)]; end %#ok<AGROW>
    end
end
B=array2table(Drows,'VariableNames',{'H_m','dt_s','E_continuous_offline','E_grid_offline','E_grid_causal','E_grid_greedy','E_grid_immediate','constraint_loss_grid','information_gap_grid','policy_gap_grid','offline_grid_discretization_gap','continuous_information_gap_upper'});
writetable(B,fullfile(runDir,'causal_loss_decomposition.csv'));
A=array2table(Srows,'VariableNames',{'H_m','dt_s','D_s','prior_weight','P_offline_continuous','P_offline_grid','P_causal_grid','P_greedy_grid','P_immediate_grid'}); writetable(A,fullfile(runDir,'causal_by_release.csv'));
writetable(array2table(PRows,'VariableNames',{'H_m','dt_s','prior_first_mass','D_s','prior_weight','P_offline_continuous','P_causal_grid','P_greedy_grid'}),fullfile(runDir,'causal_prior_sensitivity.csv'));
T=array2table(Trows,'VariableNames',{'H_m','time_s','x_m','v_mps','reserve_m'}); writetable(T,fullfile(runDir,'causal_common_path.csv'));
for H=Hs
    rr=B(B.H_m==H,:); checks=check(checks,sprintf('nested grid refinement H%.1f',H),max([0,rr.E_grid_offline(1)-rr.E_grid_offline(2),rr.E_grid_causal(1)-rr.E_grid_causal(2)]),1e-8);
end
f=fig([1200 470]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl); r=B(B.dt_s==steps(end),:); bar(ax,r.H_m,100*[r.E_grid_greedy r.policy_gap_grid r.information_gap_grid r.constraint_loss_grid],'stacked'); colormap(ax,[col(3,:);.90 .70 .32;col(2,:);.72 .74 .77]); ylim(ax,[0 100]); ylabel(ax,'Expected full-window progress / loss (%)'); xlabel(ax,'Support (m)'); title(ax,'a  Exact same-lattice loss decomposition'); legend(ax,{'Greedy progress','Policy gap','Information gap','Constraint loss'},'Location','southoutside');
ax=nexttile(tl); hold(ax,'on'); r=A(A.H_m==C.H & A.dt_s==steps(end),:); plot(ax,r.D_s,100*[r.P_offline_continuous r.P_offline_grid r.P_causal_grid r.P_greedy_grid],'-o','LineWidth',1.6); xlabel(ax,'Realized release time (s)'); ylabel(ax,'Final progress (%)'); title(ax,'b  Same causal policy across releases'); legend(ax,{'Continuous offline','Grid offline','Grid causal','Grid greedy'},'Location','best'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_03_causal_loss');
f=fig([1200 440]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
for H=Hs, z=T(T.H_m==H,:); plot(ax,z.time_s,z.v_mps,'LineWidth',1.7,'DisplayName',sprintf('H=%.1f m',H)); end
for D=Ds, xline(ax,D,':','HandleVisibility','off'); end; ylabel(ax,'Speed (m/s)'); xlabel(ax,'Time since outage (s)'); title(ax,'a  Shared nonanticipative path until release'); legend(ax,'Location','best'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for H=Hs, z=B(B.H_m==H,:); plot(ax,z.dt_s,100*(z.E_continuous_offline-z.E_grid_offline),'-o','LineWidth',1.6,'DisplayName',sprintf('H=%.1f m',H)); end; xlabel(ax,'Time lattice step (s)'); ylabel(ax,'Offline discretization gap (pp)'); title(ax,'b  Grid convergence diagnostic'); legend(ax,'Location','best'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_04_causal_path_grid');
% 4. Dimensionless similarity: scaling all time/length variables consistently.
% Fixed V and b in physical units is NOT a similarity test. Preserve lambda,
% tau_hat, T_hat, t0_hat, D_hat and v0/V, not just H_hat and D_hat.
rows=[]; base=C;
for hhat=.55:.05:1.65
 for dhat=.5:.25:2
    p=base; p.H=hhat*base.V^2/base.b; p.D=dhat*base.V/base.b; s=solveEnvelope(p);
    for V=[8 12 16 20]
      for b=[2 3 4]
        q=scaled(p,V,b); z=solveEnvelope(q); rows(end+1,:)=[hhat,dhat,V,b,z.feasible,z.pmax,s.pmax]; %#ok<AGROW>
      end
    end
 end
end
N=array2table(rows,'VariableNames',{'H_hat','D_hat','V_mps','b_mps2','viable','P_scaled','P_reference'}); writetable(N,fullfile(runDir,'dimensionless_similarity.csv'));
checks=check(checks,'dimensionless viability equality',sum(xor(isfinite(N.P_scaled),isfinite(N.P_reference))),0);
ix=isfinite(N.P_scaled)&isfinite(N.P_reference); checks=check(checks,'dimensionless progress equality',max(abs(N.P_scaled(ix)-N.P_reference(ix))),1e-7);
% Also verify inversion in dimensional units, using matched physical and scaled models.
rr=[]; for D=1:8, p=C; p.D=D; for goal=[.8 .9 .95], h=requiredSupport(p,goal); for V=[8 12 16], q=scaled(p,V,4); hs=requiredSupport(q,goal); rr(end+1,:)=[D,goal,V,4,h*C.b/C.V^2,hs*q.b/q.V^2]; end, end, end %#ok<AGROW>
Q=array2table(rr,'VariableNames',{'D_base_s','target','V_mps','b_mps2','H_hat_reference','H_hat_scaled'}); writetable(Q,fullfile(runDir,'dimensionless_inverse.csv'));
checks=check(checks,'dimensionless inverse support equality',max(abs(Q.H_hat_reference-Q.H_hat_scaled)),1e-7);
f=fig([1100 450]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
for V=[8 12 16 20], z=N(N.V_mps==V & N.b_mps2==3 & abs(N.D_hat-1)<1e-8,:); plot(ax,z.H_hat,z.P_scaled,'-o','LineWidth',1,'DisplayName',sprintf('V=%g',V)); end; xlabel(ax,'Dimensionless support bH/V^2'); ylabel(ax,'Maximum progress'); title(ax,'a  Similarity collapse at fixed D-hat'); legend(ax,'Location','southeast'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for goal=[.8 .9 .95], z=Q(Q.target==goal & Q.V_mps==12,:); plot(ax,z.D_base_s*C.b/C.V,z.H_hat_scaled,'-o','LineWidth',1.5,'DisplayName',sprintf('Target %.0f%%',100*goal)); end; xlabel(ax,'Dimensionless outage bD/V'); ylabel(ax,'Minimum dimensionless support'); title(ax,'b  Inverse support in similarity coordinates'); legend(ax,'Location','best'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_05_dimensionless');
% 5. Matched twins: analytical threshold surface, not a classifier score.
rows=[]; f=fig([1150 450]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
for V=[8 12 16]
  pp=C; pp.V=V; pp.v0=V; req=zeros(size(Dg)); for j=1:numel(Dg), pp.D=Dg(j); req(j)=requiredSupport(pp,.9); rows(end+1,:)=[V,Dg(j),req(j)]; end %#ok<AGROW>
  plot(ax,Dg,req,'LineWidth',1.8,'DisplayName',sprintf('%g m/s',V));
end
xlabel(ax,'Outage (s)'); ylabel(ax,'Minimum support (m)'); title(ax,'a  Inverse target boundary'); legend(ax,'Location','best'); grid(ax,'on');
writetable(array2table(rows,'VariableNames',{'V_mps','D_s','H_required_m'}),fullfile(runDir,'required_support_r4.csv'));
ax=nexttile(tl); hold(ax,'on'); q=C; d=2:6; tw=[]; for D=d, q.D=D; q.H=30.7; s=solveEnvelope(q); q.H=45; z=solveEnvelope(q); tw(end+1,:)=[3,D,s.pmax,z.pmax,s.pmax<.9 && z.pmax>=.9]; end %#ok<AGROW>
plot(ax,d,100*tw(:,3),'-o','Color',col(1,:),'LineWidth',1.6); plot(ax,d,100*tw(:,4),'-s','Color',col(2,:),'LineWidth',1.6); yline(ax,90,'k--'); xlabel(ax,'Outage (s)'); ylabel(ax,'Progress (%)'); title(ax,'b  Matched age (3 s), unequal support'); legend(ax,{'H=30.7 m','H=45 m','90% target'},'Location','best'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_06_matched_twins'); writetable(array2table(tw,'VariableNames',{'age_s','D_s','P_H30_7','P_H45','target_reversal'}),fullfile(runDir,'matched_twins_r4.csv'));
% 6. Build explicit matched plant scenarios and offline witness schedules.
% Every follower starts outage at V after a prescribed cruise prefix. In the
% hierarchy the stopping reserve is imposed on q=int v_body dt, not on world x.
% Curved-road and following effects are audited separately; no R2 bound unless
% support, timing, speed cap, prefix and progress coordinate really match.
scenarios=makeScenarios(C); specs=struct('name',{},'level',{},'road',{},'leader',{},'vehicles',{});
for k=1:numel(scenarios)
    z=scenarios(k); outv=struct('H',{},'D',{},'t0',{},'ceiling',{},'offline_t',{},'offline_v',{});
    for i=1:size(z.param,1)
        q=C; q.H=z.param(i,1); q.D=z.param(i,2); q.t0=z.param(i,3); s=solveEnvelope(q); [t,~,v,~]=witness(q,s,.01);
        tg=(0:round(q.D/.1))*.1; vg=interp1(t,v,tg,'linear');
        outv(end+1)=struct('H',q.H,'D',q.D,'t0',q.t0,'ceiling',s.pmax,'offline_t',tg,'offline_v',vg); %#ok<AGROW>
    end
    specs(end+1)=struct('name',z.name,'level',z.level,'road',z.road,'leader',z.leader,'vehicles',outv); %#ok<AGROW>
end
writeJSON(fullfile(runDir,'bridge_plans.json'),struct('base',C,'common_paths',plans,'scenarios',specs,'step',.1,'substep',.02,'gap',24,'mu',.8));
else
    fprintf('Stage 1/3: reusing the completed MATLAB core from %s\n',resumeDir);
    try
        [checks,B,counts]=restoreCore(resumeDir,runDir,Hs,steps,marginsForResume());
    catch ME
        logException(ME,runDir,'RESUME_ERROR.txt',fid);
        fprintf(fid,'RESUME_FAILED; no validation claimed.\n');
        clear guard;
        warning('SMPT_R4:ResumeFailed','Cannot resume saved core. See RESUME_ERROR.txt or run SMPT_R4_Validation from scratch.');
        return
    end
    S=solveEnvelope(C);
    col=[.15 .34 .55;.80 .43 .16;.24 .55 .48;.42 .44 .48];
end
Kcore=checkTable(checks);
writetable(Kcore,fullfile(runDir,'core_verification_checks.csv'));
writetable(Kcore,fullfile(runDir,'verification_checks.csv'));
showChecks(Kcore,'MATLAB core');
if ~all(Kcore.pass)
    fprintf(fid,'MATLAB_CORE_CHECK_FAILED; Python stages not started. See core_verification_checks.csv.\n');
    clear guard;
    warning('SMPT_R4:CoreCheckFailed','MATLAB core checks failed. Named failed rows are printed above. Output: %s',runDir);
    return
end
% Both helpers are genuinely executed; no use of PREVIEW_RESULTS as run results.
[pycmd,pyOK]=choosePython(here,pythonExe,runDir);
continuousStatus='NOT_RUN'; status='NOT_RUN';
helper=fullfile(here,'SMPT_R4_continuous.py'); bridge=fullfile(here,'SMPT_R4_bridge.py');
if ~pyOK
    fprintf(fid,'Python preflight failed; see PYTHON_PREFLIGHT.txt.\n');
else
    fprintf('Stage 2/3: continuous causal optimization...\n');
    if isfile(helper) && isfile(fullfile(here,'SMPT_R4_reference.py'))
        try
            cmd=helperCommand(pycmd,helper,{'--plans',fullfile(runDir,'bridge_plans.json'),'--out',runDir});
            [cc,txt]=system(cmd,'-echo'); writeText(fullfile(runDir,'CONTINUOUS_CONSOLE.txt'),txt);
            if cc~=0, error('SMPT_R4:ContinuousExit','Continuous Python exit code %d. See CONTINUOUS_CONSOLE.txt.',cc); end
            if ~isfile(fullfile(runDir,'continuous_causal_certificate.csv')), error('SMPT_R4:ContinuousMissing','Continuous certificate was not generated.'); end
            J=readtable(fullfile(runDir,'continuous_causal_certificate.csv'),'TextType','string');
        checks=check(checks,'continuous causal certificates',sum(J.candidate_pass~=1)+abs(height(J)-9),0);
        ix=J.prior_id=="equal"; rr=B(B.dt_s==steps(end),:); [found,loc]=ismember(rr.H_m,J.H_m(ix)); jj=J(ix,:); assert(all(found),'Equal-prior H rows missing'); jj=jj(loc,:);
        checks=check(checks,'independent continuous causal value encloses grid',max([0;rr.E_grid_causal-jj.outer_LP_upper;jj.continuous_candidate-rr.E_continuous_offline]),1e-7);
        f=fig([1100 430]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl);
        bar(ax,jj.H_m,100*[jj.E_late jj.continuous_candidate-jj.E_late jj.E_offline-jj.continuous_candidate 1-jj.E_offline],'stacked'); colormap(ax,[col(3,:);.90 .70 .32;col(2,:);.72 .74 .77]); ylim(ax,[0 100]); xlabel(ax,'Support (m)'); ylabel(ax,'Expected progress / loss (%)'); title(ax,'a  Continuous endpoint loss decomposition'); legend(ax,{'Late progress','Policy gap','Information gap','Constraint loss'},'Location','southoutside');
        ax=nexttile(tl); hold(ax,'on'); for pp=["early","equal","late"], zz=J(J.prior_id==pp,:); plot(ax,zz.H_m,100*(zz.E_offline-zz.continuous_candidate),'-o','LineWidth',1.5,'DisplayName',char(pp)); end; xlabel(ax,'Support (m)'); ylabel(ax,'Perfect-information gap (pp)'); title(ax,'b  Prior sensitivity'); legend(ax,'Location','best'); grid(ax,'on'); saveFig(f,runDir,'Fig_R4_09_continuous_causal');
            continuousStatus='COMPLETED';
        catch ME
            continuousStatus='FAILED'; logException(ME,runDir,'CONTINUOUS_MATLAB_ERROR.txt',fid);
        end
    else
        fprintf(fid,'Continuous not run: SMPT_R4_continuous.py or SMPT_R4_reference.py missing. Extract the full hotfix ZIP.\n');
        fprintf(2,'Continuous helper missing. Extract the full ZIP.\n');
    end
    fprintf('Stage 3/3: frozen-source plant bridge and archive audit...\n');
    if isfile(inputPath) && isfile(bridge)
        try
            args={'--archive',inputPath,'--plans',fullfile(runDir,'bridge_plans.json'),'--out',runDir};
            % Windows: use serial execution by default to avoid process-spawn issues.
            % This changes execution scheduling only, not experimental parameters.
            if ispc, args=[args {'--workers','1'}]; end
            cmd=helperCommand(pycmd,bridge,args);
            [code,txt]=system(cmd,'-echo'); writeText(fullfile(runDir,'BRIDGE_CONSOLE.txt'),txt);
            if code~=0, error('SMPT_R4:BridgeExit','Plant Python exit code %d. See BRIDGE_CONSOLE.txt.',code); end
            if ~isfile(fullfile(runDir,'hierarchy_summary.csv')), error('SMPT_R4:BridgeMissing','Plant summary was not generated.'); end
            H=readtable(fullfile(runDir,'hierarchy_summary.csv'),'TextType','string');
        valid=H.scalar_admissible==1; checks=check(checks,'all 48 matched runs pass physical checks',sum(H.physical_pass~=1),0); checks=check(checks,'all matched cases satisfy scalar model',sum(~valid),0); checks=check(checks,'all 48 matched runs present',abs(height(H)-48),0); checks=check(checks,'matched admissible cases do not exceed independent ceiling',max([0;H.P_body(valid)-H.independent_ceiling(valid)]),1e-7);
        ix=H.level==1 & H.policy=="offline_witness" & H.scalar_admissible==1 & H.physical_pass==1;
        checks=check(checks,'straight calibration witnesses present',double(sum(ix)~=2),0);
        if any(ix), checks=check(checks,'straight witness gap to exact reference',max(abs(H.P_body(ix)-H.independent_ceiling(ix))),.005); end
        ix=valid & H.physical_pass==1 & isfinite(H.coupled_geometry_ceiling); checks=check(checks,'straight coupled geometry ceiling',max([0;H.P_body(ix)-H.coupled_geometry_ceiling(ix)]),1e-7);
        report=jsondecode(fileread(fullfile(runDir,'BRIDGE_REPORT.json')));
        checks=check(checks,'per-vehicle scalar ceiling (bridge report)',report.max_per_vehicle_ceiling_excess,1e-7);
        checks=check(checks,'bridge archive audit row counts',abs(report.archive_audit.frozen_rows.locked-320)+abs(report.archive_audit.frozen_rows.independent-80)+abs(report.archive_audit.frozen_rows.historical_fixed-752),0);
        plotBridge(H,runDir);
        if isfile(fullfile(runDir,'R2_fixed_window_reserve_trace.csv'))
            E=readtable(fullfile(runDir,'R2_fixed_window_reserve_trace.csv'),'TextType','string'); f=fig([1200 440]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
            for ii=unique(E.vehicle)', zz=E(E.vehicle==ii,:); plot(ax,zz.time_since_outage_s,zz.body_reserve_m,'LineWidth',1.5,'DisplayName',sprintf('Follower %d',ii)); end
            yline(ax,0,'k--'); xlabel(ax,'Time since dual outage (s)'); ylabel(ax,'Hypothetical fixed body reserve (m)'); title(ax,'a  Archived R2: assumption fails'); legend(ax,'Location','best'); grid(ax,'on');
            ax=nexttile(tl); zz=H(H.scenario=="L3_sustained_lead" & H.plant=="nonlinear",:); bar(ax,100*[zz.P_body zz.coupled_geometry_ceiling zz.independent_ceiling]); xticks(ax,1:height(zz)); xticklabels(ax,zz.policy); set(ax,'TickLabelInterpreter','none'); xtickangle(ax,20); ylabel(ax,'Final progress (%)'); ylim(ax,[0 100]); title(ax,'b  Straight pair: tighter geometry bound'); legend(ax,{'Realized','Geometry ceiling','Independent ceiling'},'Location','southoutside'); saveFig(f,runDir,'Fig_R4_10_applicability_coupling');
        end
            if isfile(fullfile(runDir,'R2_fixed_window_reserve_trace.csv'))
                status='COMPLETED';
            else
                status='COMPLETED_LIGHT_ARCHIVE';
                fprintf(fid,'Original R2 fixed-window trace not found; use COMPLETE_SUBMISSION.zip for full R4-10.\n');
            end
        catch ME
            status='FAILED'; logException(ME,runDir,'BRIDGE_MATLAB_ERROR.txt',fid);
        end
    else
        fprintf(fid,'Bridge not run: archive exists=%d, bridge script exists=%d.\nArchive: %s\nBridge script: %s\n',isfile(inputPath),isfile(bridge),inputPath,bridge);
        fprintf(2,'Bridge skipped: archive exists=%d, script exists=%d.\nArchive: %s\nBridge: %s\n',isfile(inputPath),isfile(bridge),inputPath,bridge);
    end
end
% A completed full run also needs every expected figure format.
if strcmp(status,'COMPLETED') && strcmp(continuousStatus,'COMPLETED')
    missing=0;
    for n=1:10
        for ext={'pdf','png','fig'}
            if isempty(dir(fullfile(runDir,sprintf('Fig_R4_%02d_*.%s',n,ext{1})))), missing=missing+1; end
        end
    end
    checks=check(checks,'all ten figures in three formats',missing,0);
end
K=checkTable(checks); writetable(K,fullfile(runDir,'verification_checks.csv'));
fprintf(fid,'All recorded checks %d/%d pass. Bridge status: %s; continuous status: %s.\n',sum(K.pass),height(K),status,continuousStatus);
fprintf(fid,'Nominal exact P %.9f, four-region counts %s.\n',S.pmax,mat2str(counts'));
fprintf(fid,'Lattice terms refer to SAME finite grid; continuous helper uses independent endpoint optimization and a numerical tangent-LP bound, with its own checks.\n');
fprintf(fid,'Matched hierarchy upper bound applies to integrated body-forward q and matching assumptions, not automatically to R2 world-x progress or real vehicle safety. No experimental validation from this program.\n');
ok=all(K.pass) && strcmp(status,'COMPLETED') && strcmp(continuousStatus,'COMPLETED');
if ok, result='NUMERICAL_CHECKS_PASS'; else, result='INCOMPLETE_OR_CHECK_FAILED'; end
fprintf(fid,'%s\n',result);
if ~ok, fprintf(fid,'Do not report failed or missing items as validated. See named failing checks and module logs.\n'); end
showChecks(K,'R4 final');
fprintf('Continuous: %s\nBridge: %s\nFinal: %s\nR4 output: %s\n',continuousStatus,status,result,runDir);
clear guard; % flush and close the report before displaying any warning
if ~ok
    warning('SMPT_R4:Incomplete','R4 is NOT fully validated. See RUN_REPORT.txt, PYTHON_PREFLIGHT.txt, verification_checks.csv and module logs in %s. Use SMPT_R4_Repair to resume after correction.',runDir);
end
end

function D=lattice(c,ds,p,dt,keep)
% v_j=j*dv, x_i=i*dx after compulsory coasting; exact trapezoidal
% displacement under piecewise constant acceleration. No interpolation.
% Since d/dt(x+v^2/(2b))=v(1+u/b)>=0, endpoint admissibility is sufficient.
assert(abs(sum(p)-1)<1e-12 && all(p>0)); dv=c.a*dt; dx=dt*dv/2;
nv=round(c.V/dv); assert(abs(nv*dv-c.V)<1e-8); assert(abs(c.b/dv*dt-round(c.b/dv*dt))<1e-8);
J=round((ds-c.tau)/dt); assert(all(abs(J*dt+c.tau-ds)<1e-8) && all(J>0)); M=max(J);
x0=c.v0*c.tau; nx=floor((c.H-x0)/dx+1e-9); assert(nx>=0);
x=(0:nx)'*dx; v=(0:nv)*dv;
% Grid-stop viability: maximum grid braking, then final fractional-rate step.
% This extra O(dt^2) reserve makes every admissible state indefinitely viable
% on this lattice (continuous stopping alone can strand an odd speed index).
r=round(c.b*dt/dv); remv=mod(0:nv,r); stop=v.^2/(2*c.b)+.5*dv*dt*remv.*(1-remv/r);
feasible=(x+stop<=c.H-x0+1e-9);
assert(feasible(1,nv+1)); F=-inf(nx+1,nv+1); offsets=-round(c.b*dt/dv):round(c.a*dt/dv);
if keep, policy=repmat(int8(127),nx+1,nv+1,M); else, policy=[]; end
for k=M:-1:1
    d=c.tau+k*dt; rem=sum(p(J>=k)); hazard=sum(p(J==k))/rem;
    if hazard>0
        reward=(c.V*c.t0+x0+x+postDistance(v,c.T-c.t0-d,c.a,c.V))/(c.V*c.T);
    end
    if hazard>=1-1e-12, G=reward; elseif hazard<=1e-12, G=F; else, G=hazard*reward+(1-hazard)*F; end
    G(~feasible)=-inf; Z=-inf(size(F)); P=repmat(int8(127),size(F));
    for j=0:nv
        for off=offsets
            w=j+off; if w<0 || w>nv, continue; end
            shift=j+w; n=nx+1-shift; if n<=0, continue; end
            idx=(1:n)'; y=G(idx+shift,w+1); old=Z(idx,j+1); take=y>old+1e-14; ids=idx(take);
            Z(ids,j+1)=y(take); P(ids,j+1)=int8(off);
        end
    end
    Z(~feasible)=-inf; P(~feasible)=int8(127); F=Z; if keep, policy(:,:,k)=P; end
end
D=struct('value',F(1,nv+1),'policy',policy,'dv',dv,'dx',dx,'dt',dt,'nx',nx,'nv',nv,'M',M,'J',J,'offsets',offsets,'feasible',feasible); assert(isfinite(D.value));
end
function [t,x,v,p]=roll(c,ds,D,mode)
% One single path conditional on non-release. After actual release, use amax.
j=D.nv; i=0; t=[0;c.tau+(0:D.M)'*D.dt]; x=[0;c.v0*c.tau+zeros(D.M+1,1)]; v=[c.v0;c.v0+zeros(D.M+1,1)];
for k=1:D.M
    if strcmp(mode,'optimal'), off=double(D.policy(i+1,j+1,k)); assert(off~=127); w=j+off;
    else
        wset=j+D.offsets; wset=wset(wset>=0 & wset<=D.nv); good=false(size(wset));
        for r=1:numel(wset), ii=i+j+wset(r); good(r)=ii<=D.nx && D.feasible(ii+1,wset(r)+1); end
        wset=wset(good); assert(~isempty(wset)); if strcmp(mode,'greedy'), w=max(wset); else, w=min(wset); end
    end
    i=i+j+w; j=w; assert(D.feasible(i+1,j+1)); x(k+2)=c.v0*c.tau+i*D.dx; v(k+2)=j*D.dv;
end
p=zeros(size(ds)); for j=1:numel(ds), k=D.J(j)+2; p(j)=(c.V*c.t0+x(k)+postDistance(v(k),c.T-c.t0-ds(j),c.a,c.V))/(c.V*c.T); end
end
function q=scaled(p,V,b)
q=p; ts=(V/b)/(p.V/p.b); xs=(V^2/b)/(p.V^2/p.b); q.V=V; q.v0=p.v0/p.V*V; q.b=b; q.a=p.a/p.b*b; q.H=p.H*xs; q.D=p.D*ts; q.tau=p.tau*ts; q.T=p.T*ts; q.t0=p.t0*ts;
end
function S=makeScenarios(~)
S(1)=struct('name','L1_straight','level',1,'road','straight','leader','none','param',[30.7 4 4]);
S(2)=struct('name','L2_curve','level',2,'road','recovery','leader','none','param',[30.7 4 4]);
S(3)=struct('name','L3_two','level',3,'road','straight','leader','brake_pulse','param',[45 4 4]);
S(4)=struct('name','L4_async_A','level',4,'road','recovery','leader','cruise','param',[30.7 4 4;45 2 4.5;60 6 5;45 4 5.5]);
S(5)=struct('name','L4_async_B','level',4,'road','lane_change','leader','cruise','param',[60 6 4;30.7 4 4.5;45 8 5;30.7 2 5.5]);
S(6)=struct('name','L3_sustained_lead','level',3,'road','straight','leader','sustained_slow','param',[45 4 4]);
end
function plotBridge(H,d)
f=fig([1300 540]); tl=tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact'); ax=nexttile(tl); hold(ax,'on');
P=unique(H.policy,'stable'); markers={'o','s','^','d'}; for k=1:numel(P), ix=H.policy==P(k)&H.scalar_admissible==1&H.physical_pass==1; scatter(ax,H.independent_ceiling(ix),H.P_body(ix),42,markers{min(k,4)},'filled','DisplayName',char(P(k))); end
plot(ax,[.4 1],[.4 1],'k--','HandleVisibility','off'); xlabel(ax,'Independent body-progress ceiling'); ylabel(ax,'Realized minimum body progress'); title(ax,'a  Certified matched upper-bound check'); legend(ax,'Location','southeast','Interpreter','none'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for k=1:numel(P), ix=H.policy==P(k); scatter(ax,H.level(ix)+.06*(k-2.5),100*(H.P_world(ix)-H.P_body(ix)),35,markers{min(k,4)},'filled','DisplayName',char(P(k))); end; yline(ax,0,'k:'); xticks(ax,1:4); xlabel(ax,'Hierarchy level'); ylabel(ax,'World-x minus body progress (pp)'); title(ax,'b  Coordinate mismatch (all runs)'); grid(ax,'on'); saveFig(f,d,'Fig_R4_07_plant_calibration');
% Display best feasible lower witness per scenario/plant; not coupled optimum.
f=fig([1200 460]); ax=axes(f); hold(ax,'on'); names=unique(H.scenario+"/"+H.plant,'stable');
for k=1:numel(names), ix=H.scenario+"/"+H.plant==names(k); j=find(ix,1); cap=H.independent_ceiling(j); if isfinite(H.coupled_geometry_ceiling(j)), cap=min(cap,H.coupled_geometry_ceiling(j)); end; plot(ax,[k k],[0 cap],'Color',[.78 .78 .78],'LineWidth',3,'HandleVisibility','off'); plot(ax,k,cap,'kv','MarkerFaceColor','k','HandleVisibility','off'); ok=ix&H.scalar_admissible==1&H.physical_pass==1; if any(ok), v=max(H.P_body(ok)); plot(ax,[k k],[v cap],'-','Color',[.80 .43 .16],'LineWidth',2,'HandleVisibility','off'); plot(ax,k,v,'o','Color',[.24 .55 .48],'MarkerFaceColor',[.24 .55 .48],'HandleVisibility','off'); else, plot(ax,k,0,'rx','HandleVisibility','off'); end; end
xticks(ax,1:numel(names)); xticklabels(ax,names); xtickangle(ax,35); set(ax,'TickLabelInterpreter','none'); ylim(ax,[0 1.05]); ylabel(ax,'Minimum body progress'); title(ax,'Feasible witness (circle) and available upper bound (triangle)'); grid(ax,'on'); saveFig(f,d,'Fig_R4_08_hierarchy_brackets');
end
function rows=check(rows,name,err,tol)
rows(end+1,:)={name,err,tol,isfinite(err)&&err<=tol};
end
function f=fig(sz)
f=figure('Visible','off','Color','w','Position',[100 100 sz]);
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


function K=checkTable(checks)
K=table(string(checks(:,1)),cell2mat(checks(:,2)),cell2mat(checks(:,3)),cell2mat(checks(:,4)),'VariableNames',{'check','error','tolerance','pass'});
end
function showChecks(K,label)
fprintf('%s: %d/%d numerical checks passed.\n',label,sum(K.pass),height(K));
if any(~K.pass)
    fprintf(2,'Failed numerical checks (name / error / tolerance):\n');
    disp(K(~K.pass,{'check','error','tolerance'}));
end
end
function m=marginsForResume()
m=[0 .5 1 2 4];
end
function [checks,B,counts]=restoreCore(src,dst,Hs,steps,margins)
% Only reuse checks and data belonging to the original MATLAB scalar stage.
% Never use a bundled Python preview or old helper CSV to mark a new run PASS.
if ~isfolder(src), error('SMPT_R4:ResumeDir','Resume folder not found: %s',src); end
cf=fullfile(src,'core_verification_checks.csv');
if ~isfile(cf), cf=fullfile(src,'verification_checks.csv'); end
if ~isfile(cf), error('SMPT_R4:ResumeChecks','No verification_checks.csv in %s. Run SMPT_R4_Validation for a fresh run.',src); end
K=readtable(cf,'TextType','string');
expected=["R3 nominal reference";"phase ceiling dominates feasible baselines"];
for m=margins, expected(end+1,1)=string(sprintf('witness margin %.1f m',m)); end
for H=Hs
    for dt=steps
        expected(end+1,1)=string(sprintf('DP value vs rollout H%.1f dt%.2f',H,dt));
        expected(end+1,1)=string(sprintf('nested policy values H%.1f dt%.2f',H,dt));
    end
end
for H=Hs, expected(end+1,1)=string(sprintf('nested grid refinement H%.1f',H)); end
expected=[expected;"dimensionless viability equality";"dimensionless progress equality";"dimensionless inverse support equality"];
[found,loc]=ismember(expected,string(K.check));
if ~all(found), error('SMPT_R4:ResumeIncomplete','Core check list incomplete in %s. Run a fresh SMPT_R4_Validation.',src); end
K=K(loc,:);
flag=ismember(lower(strtrim(string(K.pass))),["1","true"]);
% Reevaluate numerical threshold, not just a saved pass flag.
flag=flag & isfinite(K.error) & isfinite(K.tolerance) & K.error<=K.tolerance;
checks=[cellstr(string(K.check)),num2cell(K.error),num2cell(K.tolerance),num2cell(flag)];
files={'assumptions.json','phase_four_regions.csv','phase_counts.csv','reserve_margin.csv','reserve_witnesses.csv','causal_loss_decomposition.csv','causal_by_release.csv','causal_prior_sensitivity.csv','causal_common_path.csv','dimensionless_similarity.csv','dimensionless_inverse.csv','required_support_r4.csv','matched_twins_r4.csv','bridge_plans.json'};
for k=1:numel(files)
    f=fullfile(src,files{k}); if ~isfile(f), error('SMPT_R4:ResumeFile','Required core file missing: %s',f); end
    [ok,msg]=copyfile(f,fullfile(dst,files{k})); if ~ok, error('SMPT_R4:Copy','%s',msg); end
end
for i=1:6
    a=dir(fullfile(src,sprintf('Fig_R4_%02d_*',i)));
    for k=1:numel(a), if ~a(k).isdir, copyfile(fullfile(src,a(k).name),fullfile(dst,a(k).name)); end; end
end
B=readtable(fullfile(dst,'causal_loss_decomposition.csv'),'TextType','string');
ct=readtable(fullfile(dst,'phase_counts.csv')); counts=ct.grid_cells;
writeText(fullfile(dst,'RESUME_PROVENANCE.txt'),sprintf('Core files copied from %s\nThe original MATLAB core was not recalculated during this repair. No helper results were copied.\n',src));
end
function p=findArchive(here)
roots={here,pwd,fileparts(here),fileparts(pwd)};
for nm={'R4_BRIDGE_INPUT.zip','COMPLETE_SUBMISSION.zip','R2_REPRO_LIGHT.zip'}
    for k=1:numel(roots)
        q=fullfile(roots{k},nm{1}); if isfile(q), p=q; return; end
    end
end
p=fullfile(here,'COMPLETE_SUBMISSION.zip');
end
function [cmd,ok]=choosePython(here,requested,runDir)
probe=fullfile(here,'SMPT_R4_preflight.py'); cmd=''; ok=false;
logfile=fullfile(runDir,'PYTHON_PREFLIGHT.txt');
f=fopen(logfile,'w'); assert(f>=0); cleanup=onCleanup(@()fclose(f)); %#ok<NASGU>
if ~isfile(probe)
    fprintf(f,'Missing SMPT_R4_preflight.py; extract all files from R4.1 ZIP.\n'); fprintf(2,'Missing SMPT_R4_preflight.py.\n'); return
end
if ~isempty(requested)
    candidates={char(requested)};
else
    candidates={};
    try
        pe=pyenv; if ~isempty(pe.Executable), candidates{end+1}=char(pe.Executable); end
    catch
    end
    candidates=[candidates {'python','python3'}];
    if ispc, candidates{end+1}='py -3'; end
end
candidates=unique(candidates,'stable');
for i=1:numel(candidates)
    e=strtrim(candidates{i});
    if isempty(e), continue; end
    if strcmp(e,'py -3'), prefix='py -3'; else, prefix=quoteArg(e); end
    probeCmd=helperCommand(prefix,probe,{});
    fprintf(f,'Trying: %s\n',e);
    [rc,txt]=system(probeCmd); fprintf(f,'Exit %d\n%s\n',rc,txt);
    if rc==0 && contains(txt,'R4_PREFLIGHT_OK')
        cmd=prefix; ok=true; fprintf('Python preflight passed: %s\n%s\n',e,txt); return
    end
end
fprintf(2,'No usable Python/NumPy/SciPy environment. See %s\n',logfile);
fprintf(2,'Install dependencies in the intended interpreter, then run SMPT_R4_Repair.\n');
end
function cmd=helperCommand(prefix,script,args)
cmd=[prefix ' -X utf8 -u ' quoteArg(script)];
for i=1:numel(args), cmd=[cmd ' ' quoteArg(args{i})]; end %#ok<AGROW>
cmd=[cmd ' 2>&1'];
end
function q=quoteArg(s)
s=char(s);
if contains(s,'"'), error('SMPT_R4:PathQuote','Double quotes in paths are not supported. Pass an unquoted path as MATLAB text.'); end
q=['"' s '"'];
end
function writeText(path,text)
f=fopen(path,'w'); assert(f>=0); c=onCleanup(@()fclose(f)); %#ok<NASGU>
fprintf(f,'%s',text);
end
function logException(ME,runDir,name,fid)
txt=getReport(ME,'extended','hyperlinks','off'); writeText(fullfile(runDir,name),txt);
fprintf(fid,'%s\n%s\n',name,txt); fprintf(2,'%s\n%s\n',name,txt);
end
