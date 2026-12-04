function SMPT_R4_Repair(previousRun,inputPath,pythonExe)
% Resume the MATLAB core of a previous R4 run without overwriting it.
% Copy the full R4.1 package into the original code directory first.
% Usage: SMPT_R4_Repair
% Or: SMPT_R4_Repair('D:\project\SMPT_R4_RESULTS\run_...','D:\project\COMPLETE_SUBMISSION.zip','D:\Python39\python.exe')
here=fileparts(mfilename('fullpath'));
if nargin<1, previousRun=''; end
if nargin<2, inputPath=''; end
if nargin<3, pythonExe=''; end
if isempty(previousRun)
    roots=unique({fullfile(here,'SMPT_R4_RESULTS'),fullfile(pwd,'SMPT_R4_RESULTS')},'stable');
    best=-inf;
    for i=1:numel(roots)
        d=dir(fullfile(roots{i},'run_*'));
        for k=1:numel(d)
            if ~d(k).isdir, continue; end
            q=fullfile(d(k).folder,d(k).name);
            hasChecks=isfile(fullfile(q,'core_verification_checks.csv'))||isfile(fullfile(q,'verification_checks.csv'));
            if hasChecks && isfile(fullfile(q,'bridge_plans.json')) && d(k).datenum>best
                previousRun=q; best=d(k).datenum;
            end
        end
    end
end
if isempty(previousRun)
    fprintf('No previous MATLAB checkpoint found. Starting a fresh R4.1 run.\n');
    SMPT_R4_Validation(inputPath,[],pythonExe);
    return
end
previousRun=char(previousRun);
if ~isfolder(previousRun), error('SMPT_R4:PreviousRun','Previous output folder not found: %s',previousRun); end
fprintf('Previous run: %s\n',previousRun);
p=fullfile(previousRun,'RUN_REPORT.txt');
if isfile(p), fprintf('Previous report:\n%s\n',fileread(p)); end
% Do not reuse a partial Python output. Both Python stages are re-executed
% from the preserved MATLAB plans in a new timestamped directory.
SMPT_R4_Validation(inputPath,fileparts(previousRun),pythonExe,previousRun);
end
