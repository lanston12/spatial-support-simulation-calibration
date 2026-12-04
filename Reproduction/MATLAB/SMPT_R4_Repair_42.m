function SMPT_R4_Repair_42(previousRun,pythonExe)
% R4.2 path-independent repair, using the bundled original-source subset.
% Extract ALL files into the original R4 folder (keep SMPT_R4_RESULTS).
% Run SMPT_R4_Repair_42 or provide a previous run folder explicitly.
here=fileparts(mfilename('fullpath'));
if nargin<1, previousRun=''; end
if nargin<2, pythonExe=''; end
archive=fullfile(here,'R4_BRIDGE_INPUT.zip');
required={'SMPT_R4_Validation.m','SMPT_R4_Repair.m','SMPT_R4_bridge.py', ...
    'SMPT_R4_continuous.py','SMPT_R4_reference.py','SMPT_R4_preflight.py', ...
    'R4_BRIDGE_INPUT.zip','R4_BRIDGE_INPUT_MANIFEST.json'};
for k=1:numel(required)
    q=fullfile(here,required{k});
    if ~isfile(q), error('SMPT_R4:MissingRepairFile','Missing repair file: %s. Extract the entire R4.2 ZIP.',q); end
end
orig=pwd; restore=onCleanup(@()cd(orig)); %#ok<NASGU>
cd(here); rehash;
if ~strcmpi(which('SMPT_R4_Validation'),fullfile(here,'SMPT_R4_Validation.m'))
    error('SMPT_R4:ShadowedFunction','MATLAB resolved a different validator: %s',which('SMPT_R4_Validation'));
end
if isempty(previousRun)
    roots=unique({fullfile(here,'SMPT_R4_RESULTS'), ...
        fullfile(fileparts(here),'SMPT_R4_RESULTS'), ...
        fullfile(orig,'SMPT_R4_RESULTS')},'stable');
    best=-inf;
    for i=1:numel(roots)
        d=dir(fullfile(roots{i},'run_*'));
        for k=1:numel(d)
            if ~d(k).isdir, continue; end
            q=fullfile(d(k).folder,d(k).name);
            if hasCore(q)&&d(k).datenum>best, previousRun=q; best=d(k).datenum; end
        end
    end
end
if isempty(previousRun)
    fprintf('No complete saved MATLAB core found. Select an existing run folder containing bridge_plans.json.\n');
    if usejava('desktop')
        previousRun=uigetdir(here,'Select an existing R4 run folder');
        if isequal(previousRun,0), fprintf('Cancelled: no run was started.\n'); return; end
    else
        error('SMPT_R4:NoCheckpoint','Provide the previous run folder as the first argument, or run SMPT_R4_Validation for a fresh calculation.');
    end
end
previousRun=char(previousRun);
if ~hasCore(previousRun), error('SMPT_R4:IncompleteCheckpoint','The selected folder lacks one or more required core files: %s',previousRun); end
fprintf('R4.2 bundled archive: %s\n',archive);
fprintf('R4.2 bridge script: %s\n',fullfile(here,'SMPT_R4_bridge.py'));
fprintf('R4.2 saved core: %s\n',previousRun);
SMPT_R4_Validation(archive,fileparts(previousRun),pythonExe,previousRun);
end
function ok=hasCore(q)
files={'assumptions.json','phase_four_regions.csv','phase_counts.csv','reserve_margin.csv', ...
    'reserve_witnesses.csv','causal_loss_decomposition.csv','causal_by_release.csv', ...
    'causal_prior_sensitivity.csv','causal_common_path.csv','dimensionless_similarity.csv', ...
    'dimensionless_inverse.csv','required_support_r4.csv','matched_twins_r4.csv','bridge_plans.json'};
ok=isfolder(q)&&(isfile(fullfile(q,'core_verification_checks.csv'))||isfile(fullfile(q,'verification_checks.csv')));
for k=1:numel(files), ok=ok&&isfile(fullfile(q,files{k})); end
end
