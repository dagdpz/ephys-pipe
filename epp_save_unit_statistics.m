function epp_save_unit_statistics(cfg, unit_statistics)
%EPP_SAVE_UNIT_STATISTICS  Write the per-unit comparison table.
%
%   epp_save_unit_statistics(cfg, unit_statistics)
%
%   Inputs:
%     cfg             - roots.statistics
%     unit_statistics - combined array after initiation merges this run's
%                       units into any existing file by Neuron_ID
%
%   Writes cfg.roots.statistics/unit_statistics.mat (unit_statistics +
%   statistics_table) and unit_statistics.xlsx.

statistics_table = unit_statistics_to_table(unit_statistics);
save(fullfile(cfg.roots.statistics, 'unit_statistics.mat'), 'unit_statistics', 'statistics_table');
writetable(statistics_table, fullfile(cfg.roots.statistics, 'unit_statistics.xlsx'));
end

function statistics_table = unit_statistics_to_table(unit_statistics)
row_cells = {};
for u = 1:numel(unit_statistics)
    comparison_names = fieldnames(unit_statistics(u).comparisons);
    for c = 1:numel(comparison_names)
        cmp_name = comparison_names{c};
        cmp = unit_statistics(u).comparisons.(cmp_name);
        row_cells{end+1} = comparison_to_table_row(unit_statistics(u).Neuron_ID, cmp_name, cmp); %#ok<AGROW>
    end
end

if isempty(row_cells)
    statistics_table = empty_statistics_table();
else
    statistics_table = struct2table(vertcat(row_cells{:}));
end
end

function row = comparison_to_table_row(neuron_id, comparison_name, cmp)
row = struct( ...
    'Neuron_ID', neuron_id, ...
    'comparison', comparison_name, ...
    'comparison_scope', cmp.comparison_scope, ...
    'name', cmp.name, ...
    'test', cmp.test, ...
    'epoch', cmp.epoch, ...
    'conditions', condition_indices_to_text(cmp.conditions), ...
    'baseline_epoch', cmp.baseline_epoch, ...
    'baseline_conditions', condition_indices_to_text(cmp.baseline_conditions), ...
    'n_a', cmp.n_a, ...
    'n_b', cmp.n_b, ...
    'p', cmp.p, ...
    'p_adj', p_adj_from_cmp(cmp), ...
    'mc_family', mc_family_from_cmp(cmp), ...
    'mc_method', mc_method_from_cmp(cmp), ...
    'tstat', cmp.tstat, ...
    'df', cmp.df, ...
    'mean_a', cmp.mean_a, ...
    'mean_b', cmp.mean_b, ...
    'direction_label', direction_label_from_cmp(cmp));
end

function v = p_adj_from_cmp(cmp)
if isfield(cmp, 'p_adj') && isfinite(cmp.p_adj)
    v = cmp.p_adj;
elseif isfield(cmp, 'p')
    v = cmp.p;
else
    v = NaN;
end
end

function v = mc_family_from_cmp(cmp)
if isfield(cmp, 'mc_family') && ~isempty(cmp.mc_family)
    v = cmp.mc_family;
else
    v = '';
end
end

function v = mc_method_from_cmp(cmp)
if isfield(cmp, 'mc_method') && ~isempty(cmp.mc_method)
    v = cmp.mc_method;
else
    v = '';
end
end

function text_out = direction_label_from_cmp(cmp)
if isfield(cmp, 'direction_label') && ~isempty(cmp.direction_label)
    text_out = cmp.direction_label;
else
    text_out = '-';
end
end

function text_out = condition_indices_to_text(condition_indices)
if isempty(condition_indices)
    text_out = '';
else
    text_out = strjoin(arrayfun(@num2str, condition_indices(:).', 'UniformOutput', false), ',');
end
end

function statistics_table = empty_statistics_table()
statistics_table = table( ...
    strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), ...
    strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), ...
    zeros(0, 1), zeros(0, 1), nan(0, 1), nan(0, 1), strings(0, 1), strings(0, 1), ...
    nan(0, 1), nan(0, 1), nan(0, 1), nan(0, 1), strings(0, 1), ...
    'VariableNames', { ...
    'Neuron_ID', 'comparison', 'comparison_scope', 'name', 'test', 'epoch', ...
    'conditions', 'baseline_epoch', 'baseline_conditions', ...
    'n_a', 'n_b', 'p', 'p_adj', 'mc_family', 'mc_method', ...
    'tstat', 'df', 'mean_a', 'mean_b', 'direction_label'});
end
