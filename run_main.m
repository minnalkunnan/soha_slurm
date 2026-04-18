function run_main()
projectRoot = fileparts(mfilename('fullpath'));
codeRoot = fullfile(projectRoot, 'Code');
logsRoot = fullfile(projectRoot, 'logs');
outputRoot = fullfile(projectRoot, 'Turing');

if ~exist(codeRoot, 'dir')
    error('run_main:MissingCodeDir', 'Code directory not found: %s', codeRoot);
end

mkdir(logsRoot);
mkdir(outputRoot);

addpath(genpath(projectRoot));
cd(codeRoot);

setenv('SOHA_PROJECT_ROOT', projectRoot);
setenv('SOHA_CODE_ROOT', codeRoot);

cfg = soha_run_config();
entryPoint = cfg.entry_point;
entryScript = fullfile(codeRoot, strcat(entryPoint, '.m'));

if ~isfile(entryScript)
    error('run_main:MissingEntryPoint', 'Entry point script not found: %s', entryScript);
end

fprintf('Project root: %s\n', projectRoot);
fprintf('Code root: %s\n', codeRoot);
fprintf('Entry point: %s\n', entryPoint);
fprintf('Smoke test: %d\n', cfg.smoke_test);
fprintf('PNG export enabled: %d\n', cfg.enable_png);

cleanupObj = onCleanup(@() cd(projectRoot));

try
    run(entryScript);
catch ME
    fprintf(2, 'MATLAB batch run failed: %s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    delete(cleanupObj);
    exit(1);
end

delete(cleanupObj);
exit(0);
end
