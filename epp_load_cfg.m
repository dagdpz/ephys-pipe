function cfg = epp_load_cfg(project, version)
%EPP_LOAD_CFG  Build cfg from general, project, and version settings.
%
%   cfg = epp_load_cfg(project, version)
%
%   Order: epp_general_settings -> settings/<project>/general_project_settings.m
%   -> settings/<project>/<version>.m (eval in folder; assign cfg — avoids run()).
%
%   Then: EPOCHS cell table -> struct; statistics tables -> comparisons;
%   mkdir every non-empty cfg.roots.*.
%
%   Pipeline controls (defaults in general_settings, override in project/version):
%     cfg.todo.*            stage toggles for epp_initiation
%     cfg.session_range.<M> [start end] Session YYYYMMDD bounds per monkey

epp_ensure_paths();

if nargin < 1 || isempty(project)
    error('Provide project name.');
end
if nargin < 2 || isempty(version)
    error('Provide version name.');
end

cfg = struct;
cfg.project_version = version;
cfg = epp_general_settings(project, cfg);

project_settings = [cfg.roots.settings 'general_project_settings.m'];
if exist(project_settings, 'file')
    cfg = eval_settings_m_script(cfg, project_settings);
else
    warning('Missing project settings file: %s', project_settings);
end

if ~isempty(cfg.project_version)
    version_settings = [cfg.roots.settings sprintf('%s.m', cfg.project_version)];
    if exist(version_settings, 'file')
        cfg = eval_settings_m_script(cfg, version_settings);
    else
        warning('Missing version settings file: %s', version_settings);
    end
end

cfg.EPOCHS = epochs_table_to_struct(cfg.EPOCHS);
cfg.statistics.comparisons = build_statistics_comparisons(cfg.statistics);
cfg.statistics.combined_comparisons = build_statistics_combined( ...
    cfg.statistics, cfg.statistics.comparisons);

root_fields = fieldnames(cfg.roots);
for i = 1:numel(root_fields)
    fn = root_fields{i};
    if ~isempty(cfg.roots.(fn)) && ~isfolder(cfg.roots.(fn))
        mkdir(cfg.roots.(fn));
    end
end

end

function cfg = eval_settings_m_script(cfg, script_path)
% Settings scripts assign cfg.*; eval must see cfg as a local (not nested hide).
[script_dir, script_name] = fileparts(script_path);
cdback = pwd;
    cd(script_dir);
    eval(script_name); %#ok<EVLDOT>
    cd(cdback);
end

function epochs = epochs_table_to_struct(epochs_table)
% Convert cfg.EPOCHS cell table to struct array (same field style as cfg.WINDOWS).
%
% Settings rows: name | state | start | end
% Empty rows (blank name) are skipped.

if isstruct(epochs_table)
    epochs = epochs_table(:);
    return;
end

epochs = repmat(struct('name', '', 'align_state', [], 't_start_s', [], 't_end_s', []), 0, 1);

if isempty(epochs_table) || ~iscell(epochs_table)
    return;
end

if size(epochs_table, 2) ~= 4
    error('epp_load_cfg:InvalidEpochsColumns', ...
        'EPOCHS table must have 4 columns: name, state, start, end.');
end

for r = 1:size(epochs_table, 1)
    name_val = epochs_table{r, 1};
    if isempty(name_val)
        continue;
    end

    ep = struct();
    ep.name = name_val;
    ep.align_state = epochs_table{r, 2};
    ep.t_start_s = epochs_table{r, 3};
    ep.t_end_s = epochs_table{r, 4};
    epochs = [epochs; ep]; %#ok<AGROW>
end
end

function comparisons = build_statistics_comparisons(statistics)
% Merge within_epoch and across_epochs tables into one comparison struct array.

comparisons = repmat(empty_comparison_struct(), 0, 1);

for r = 1:size(statistics.within_epoch, 1)
    if isempty(statistics.within_epoch{r, 1})
        continue;
    end
    cmp = comparison_row_to_struct(statistics.within_epoch(r, :), ...
        'within_epoch', statistics.within_epoch_test);
    comparisons = [comparisons; cmp]; %#ok<AGROW>
end

for r = 1:size(statistics.across_epochs, 1)
    if isempty(statistics.across_epochs{r, 1})
        continue;
    end
    cmp = comparison_row_to_struct(statistics.across_epochs(r, :), ...
        'across_epochs', statistics.across_epochs_test);
    comparisons = [comparisons; cmp]; %#ok<AGROW>
end
end

function cmp = comparison_row_to_struct(row, comparison_scope, test_name)
if numel(row) ~= 5
    error('epp_load_cfg:InvalidComparisonColumns', ...
        'Statistics comparison rows need 5 columns (see within_epoch / across_epochs format).');
end

cmp = empty_comparison_struct();
cmp.comparison_scope = comparison_scope;
cmp.name = row{1};
cmp.epoch = row{2};
cmp.conditions = condition_index_vector(row{3});
cmp.test = test_name;
cmp.sign_labels = parse_sign_labels(row{5});

switch comparison_scope
    case 'within_epoch'
        cmp.baseline_epoch = row{2};
        cmp.baseline_conditions = condition_index_vector(row{4});
    case 'across_epochs'
        cmp.baseline_epoch = row{4};
        cmp.baseline_conditions = cmp.conditions;
    otherwise
        error('epp_load_cfg:UnknownComparisonScope', ...
            'Unknown comparison scope: %s', comparison_scope);
end
end

function cmp = empty_comparison_struct()
cmp = struct( ...
    'comparison_scope', '', ...
    'name', '', ...
    'epoch', '', ...
    'conditions', [], ...
    'baseline_epoch', '', ...
    'baseline_conditions', [], ...
    'test', '', ...
    'sign_labels', {{'', ''}});
end

function labels = parse_sign_labels(value)
if ~iscell(value) || numel(value) ~= 2
    error('epp_load_cfg:InvalidSignLabels', ...
        'sign_labels must be a 1x2 cell of char/string, {mean_a<mean_b, mean_a>mean_b}.');
end
labels = cell(1, 2);
for i = 1:2
    if isstring(value{i})
        labels{i} = char(value{i});
    elseif ischar(value{i})
        labels{i} = value{i};
    else
        error('epp_load_cfg:InvalidSignLabels', ...
            'sign_labels{%d} must be char or string.', i);
    end
end
end

function idx = condition_index_vector(value)
idx = double(value(:).');
end

function combined = build_statistics_combined(statistics, comparisons)
% combined: { output_name, {source cmp.name...}, mode }
% mode: OR | AND | COMBINE. Sources may name earlier combined outputs (order).

combined = repmat(empty_combined_struct(), 0, 1);
if ~isfield(statistics, 'combined') || isempty(statistics.combined)
    return;
end
if ~iscell(statistics.combined)
    error('epp_load_cfg:InvalidCombined', 'statistics.combined must be a cell table.');
end

known_names = {comparisons.name};
for r = 1:size(statistics.combined, 1)
    row = statistics.combined(r, :);
    if numel(row) < 3 || isempty(row{1})
        continue;
    end
    entry = empty_combined_struct();
    entry.name = char(string(row{1}));
    entry.sources = parse_source_name_list(row{2});
    entry.mode = upper(strtrim(char(string(row{3}))));
    if ~ismember(entry.mode, {'OR', 'AND', 'COMBINE'})
        error('epp_load_cfg:InvalidCombinedMode', ...
            'Row %d (%s): mode must be OR, AND, or COMBINE.', r, entry.name);
    end
    for s = 1:numel(entry.sources)
        if ~any(strcmp(known_names, entry.sources{s}))
            error('epp_load_cfg:UnknownCombinedSource', ...
                'Combined ''%s'': unknown source ''%s'' (define it above in comparisons or combined).', ...
                entry.name, entry.sources{s});
        end
    end
    if any(strcmp(known_names, entry.name))
        error('epp_load_cfg:DuplicateCombinedName', ...
            'Combined output name ''%s'' already used.', entry.name);
    end
    entry.field_name = matlab.lang.makeValidName(entry.name);
    combined = [combined; entry]; %#ok<AGROW>
    known_names{end + 1} = entry.name; %#ok<AGROW>
end
end

function sources = parse_source_name_list(value)
if ischar(value) || isstring(value)
    sources = {char(string(value))};
elseif iscell(value)
    sources = cellfun(@(x) char(string(x)), value, 'UniformOutput', false);
else
    error('epp_load_cfg:InvalidCombinedSources', ...
        'Source list must be a cell of names or a single char/string.');
end
sources = sources(:).';
end

function entry = empty_combined_struct()
entry = struct('name', '', 'field_name', '', 'sources', {{}}, 'mode', '');
end

