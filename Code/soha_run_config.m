function cfg = soha_run_config()
cfg.project_root = fileparts(fileparts(mfilename('fullpath')));
cfg.code_root = fullfile(cfg.project_root, 'Code');
cfg.entry_point = getenv_string('SOHA_ENTRY_POINT', 'Main_Turing');
cfg.smoke_test = getenv_logical('SOHA_SMOKE_TEST', false);
cfg.enable_png = getenv_logical('SOHA_ENABLE_PNG', false);
cfg.max_experiments = getenv_number('SOHA_MAX_EXPERIMENTS', inf);

if cfg.smoke_test && ~isfinite(cfg.max_experiments)
    cfg.max_experiments = 1;
end
end

function value = getenv_string(name, defaultValue)
value = getenv(name);
if isempty(value)
    value = defaultValue;
end
end

function value = getenv_logical(name, defaultValue)
rawValue = getenv(name);
if isempty(rawValue)
    value = defaultValue;
    return;
end

value = any(strcmpi(strtrim(rawValue), {'1', 'true', 'yes', 'on'}));
end

function value = getenv_number(name, defaultValue)
rawValue = getenv(name);
if isempty(rawValue)
    value = defaultValue;
    return;
end

value = str2double(rawValue);
if isnan(value)
    value = defaultValue;
end
end
