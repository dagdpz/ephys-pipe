function epp_plot_population_psth(cfg)
%EPP_PLOT_POPULATION_PSTH  Population mean PSTH from unit rasters.
%
%   epp_plot_population_psth(cfg)
%
%   Legacy (population_psth.stat_comparisons empty): one mean PSTH over all
%   units with *_raster.mat under roots.raster.
%
%   Stratified (stat_comparisons nonempty): for each listed comparison name
%   (statistics_table.name), each unique direction_label, and each entry in
%   population_psth.groups, average units that match the group filter and
%   that label. Saves population_psth_<comparison>_<label>_<group>.png per slice.
%
%   Group rows: {'all','all'} = all units; {id, field, value} filters unit_info
%   (numeric ismember; char/string equality).

epp_ensure_paths();
unit_rasters = load_unit_raster_windows(cfg.roots.raster);
if isempty(unit_rasters)
    warning('epp_plot_population_psth:NoData', 'No unit raster files found in %s.', cfg.roots.raster);
    return;
end

stat_names = population_stat_comparisons(cfg);
groups = population_groups(cfg);

if isempty(stat_names)
    pop_data = build_population_psth_data(unit_rasters, cfg, psth_conv_kernel(cfg));
    title_text = sprintf('Population PSTH  n=%d units', pop_data.n_units);
    plot_population_psth_figure(pop_data, cfg, title_text);
    out_png = fullfile(cfg.roots.population_psth, 'population_psth.png');
    save_population_figure(gcf, out_png);
    save(fullfile(cfg.roots.population_psth, 'population_psth.mat'), 'pop_data');
    return;
end

[unit_info, statistics_table] = load_unit_info_and_statistics(cfg);
conv_kernel = psth_conv_kernel(cfg);

for si = 1:numel(stat_names)
    cmp_name = stat_names{si};
  labels = unique_direction_labels(statistics_table, cmp_name);
    for li = 1:numel(labels)
        dir_label = labels{li};
        for gi = 1:size(groups, 1)
            group_row = groups(gi, :);
            neuron_ids = select_neuron_ids(statistics_table, unit_info, unit_rasters, ...
                cmp_name, dir_label, group_row);
            if isempty(neuron_ids)
                continue;
            end
            subset = subset_unit_rasters(unit_rasters, neuron_ids);
            pop_data = build_population_psth_data(subset, cfg, conv_kernel);
            pop_data.stat_comparison = cmp_name;
            pop_data.direction_label = dir_label;
            pop_data.population_group = char(string(group_row{1}));
            group_id = safe_plot_token(group_row{1});
            label_id = safe_plot_token(dir_label);
            cmp_id = safe_plot_token(cmp_name);
            base = sprintf('population_psth_%s_%s_%s', cmp_id, label_id, group_id);
            title_text = sprintf('%s | %s | group=%s | n=%d', cmp_name, dir_label, ...
                char(string(group_row{1})), pop_data.n_units);
            plot_population_psth_figure(pop_data, cfg, title_text);
            out_png = fullfile(cfg.roots.population_psth, [base '.png']);
            save_population_figure(gcf, out_png);
            save(fullfile(cfg.roots.population_psth, [base '.mat']), 'pop_data');
        end
    end
end
end

function stat_names = population_stat_comparisons(cfg)
stat_names = {};
if isfield(cfg, 'population_psth') && isfield(cfg.population_psth, 'stat_comparisons') ...
        && ~isempty(cfg.population_psth.stat_comparisons)
    raw = cfg.population_psth.stat_comparisons;
    if ischar(raw) || isstring(raw)
        stat_names = {char(string(raw))};
    elseif iscell(raw)
        stat_names = cellfun(@(x) char(string(x)), raw, 'UniformOutput', false);
    end
end
end

function groups = population_groups(cfg)
groups = {'all', 'all'};
if isfield(cfg, 'population_psth') && isfield(cfg.population_psth, 'groups') ...
        && ~isempty(cfg.population_psth.groups)
    groups = cfg.population_psth.groups;
end
end

function [unit_info, statistics_table] = load_unit_info_and_statistics(cfg)
unit_info = struct([]);
statistics_table = table();
if isfield(cfg, 'unit_info_file') && isfile(cfg.unit_info_file)
    loaded = load(cfg.unit_info_file, 'unit_info');
    unit_info = loaded.unit_info;
end
stats_mat = fullfile(cfg.roots.statistics, 'unit_statistics.mat');
if isfile(stats_mat)
    loaded = load(stats_mat, 'statistics_table');
    if isfield(loaded, 'statistics_table')
        statistics_table = loaded.statistics_table;
    end
end
end

function labels = unique_direction_labels(statistics_table, comparison_name)
labels = {};
if isempty(statistics_table) || ~ismember('name', statistics_table.Properties.VariableNames)
    labels = {'-'};
    return;
end
mask = strcmp(string(statistics_table.name), comparison_name);
if ~any(mask)
    warning('epp_plot_population_psth:NoComparison', ...
        'No statistics rows for comparison ''%s''.', comparison_name);
    labels = {'-'};
    return;
end
labs = statistics_table.direction_label(mask);
if isstring(labs) || iscellstr(labs)
    labels = unique(cellstr(labs), 'stable');
else
    labels = cellstr(unique(labs, 'stable'));
end
if isempty(labels)
    labels = {'-'};
end
end

function neuron_ids = select_neuron_ids(statistics_table, unit_info, unit_rasters, ...
    comparison_name, direction_label, group_row)
neuron_ids = {};
if isempty(statistics_table)
    return;
end
row_mask = strcmp(string(statistics_table.name), comparison_name) ...
    & strcmp(string(statistics_table.direction_label), direction_label);
stat_neurons = unique(statistics_table.Neuron_ID(row_mask));
if isempty(stat_neurons)
    return;
end
group_neurons = neuron_ids_for_group(unit_info, group_row);
raster_neurons = {unit_rasters.Neuron_ID};
if isstring(stat_neurons)
    stat_neurons = cellstr(stat_neurons);
end
neuron_ids = intersect(stat_neurons, group_neurons, 'stable');
neuron_ids = intersect(neuron_ids, raster_neurons, 'stable');
neuron_ids = neuron_ids(:);
end

function ids = neuron_ids_for_group(unit_info, group_row)
if isempty(unit_info)
    ids = {};
    return;
end
if is_group_all(group_row)
    ids = {unit_info.Neuron_ID};
    return;
end
if numel(group_row) < 3
    error('epp_plot_population_psth:InvalidGroup', ...
        'Population group rows need {id,''all''} or {id, field, value}.');
end
field_name = char(string(group_row{2}));
target = group_row{3};
mask = false(numel(unit_info), 1);
for i = 1:numel(unit_info)
    if ~isfield(unit_info(i), field_name)
        continue;
    end
    uv = unit_info(i).(field_name);
    if isnumeric(target) || islogical(target)
        mask(i) = ismember(uv, target);
    else
        mask(i) = strcmp(char(string(uv)), char(string(target)));
    end
end
ids = {unit_info(mask).Neuron_ID};
end

function tf = is_group_all(group_row)
tf = false;
if numel(group_row) >= 2 && strcmpi(char(string(group_row{2})), 'all')
    tf = true;
elseif numel(group_row) >= 1 && strcmpi(char(string(group_row{1})), 'all')
    if numel(group_row) < 2 || strcmp(char(string(group_row{2})), 'all')
        tf = true;
    end
end
end

function subset = subset_unit_rasters(unit_rasters, neuron_ids)
keep = ismember({unit_rasters.Neuron_ID}, neuron_ids);
subset = unit_rasters(keep);
end

function plot_population_psth_figure(pop_data, cfg, title_text)
n_windows = numel(pop_data.windows);
if n_windows == 0
    return;
end
n_conditions = numel(cfg.CONDITIONS);
fig = figure('units', 'normalized', 'outerposition', [0 0 1 1], 'color', 'w');
cond_groups = {1:n_conditions};
if ~isempty(cfg.psth.condition_subplots)
    cond_groups = cfg.psth.condition_subplots;
end
n_groups = numel(cond_groups);
window_gap_s = 0.1;
label_name = {pop_data.windows.name};

for gi = 1:n_groups
    group = cond_groups{gi}(:).';

    ax = subplot(n_groups, 1, gi);
    hold(ax, 'on');
    state_separator = 0;
    y_max = 0;
    align_x = zeros(n_windows, 1);
    label_x = zeros(n_windows, 1);
    legend_h = gobjects(n_conditions, 1);

    for wi = 1:n_windows
        w_info = pop_data.windows(wi);
        state_shift = state_separator - w_info.t_start_s;
        state_separator = state_shift + w_info.t_end_s + window_gap_s;
        align_x(wi) = state_shift;
        label_x(wi) = state_shift + (w_info.t_start_s + w_info.t_end_s) / 2;

        for ci = group
            cond = w_info.conditions(ci);
            if isempty(cond.mean_rate_hz) || all(~isfinite(cond.mean_rate_hz))
                continue;
            end
            color = normalize_plot_color(cfg.CONDITIONS(ci).color);
            mean_rate = cond.mean_rate_hz(:).';
            sem_rate = cond.sem_rate_hz(:).';
            x_plot = cond.bin_centers_s(:).' + state_shift;

            peak = max(mean_rate + sem_rate, [], 'omitnan');
            if isfinite(peak)
                y_max = max(y_max, peak);
            end

            H = shadedErrorBar(x_plot, mean_rate, sem_rate, {'color', color, 'linewidth', 1.5}, 1);
            if ~isgraphics(legend_h(ci))
                if isstruct(H) && isfield(H, 'mainLine')
                    legend_h(ci) = H.mainLine;
                elseif isgraphics(H)
                    legend_h(ci) = H;
                end
            end
        end
    end

    if ~(y_max > 0)
        y_max = 1;
    end

    xlim(ax, [0, state_separator - window_gap_s]);
    ylim(ax, [0, y_max]);
    yt = get(ax, 'YTick');
    set(ax, 'YTick', yt(yt >= 0));

    tick_step = 0.2;
    xtick = [];
    xticklabel = {};
    for wi = 1:n_windows
        w_info = pop_data.windows(wi);
        rel = ceil(w_info.t_start_s / tick_step) * tick_step : tick_step : floor(w_info.t_end_s / tick_step) * tick_step;
        rel = round(rel / tick_step) * tick_step;
        if w_info.t_start_s <= 0 && w_info.t_end_s >= 0
            rel = unique([rel, 0]);
        end
        xtick = [xtick, align_x(wi) + rel]; %#ok<AGROW>
        xticklabel = [xticklabel, arrayfun(@(t) sprintf('%g', t), rel, 'UniformOutput', false)]; %#ok<AGROW>
    end
    set(ax, 'XTick', xtick, 'XTickLabel', xticklabel);

    for wi = 1:n_windows
        line(ax, [align_x(wi) align_x(wi)], [0 y_max], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
        text(ax, label_x(wi), y_max - 0.05 * y_max, label_name{wi}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Interpreter', 'none');
    end

    if gi == n_groups
        xlabel(ax, 'Time (s)');
    end
    ylabel(ax, 'Rate (Hz)');
    if gi == 1
        title(ax, title_text, 'Interpreter', 'none');
    end
    if any(isgraphics(legend_h))
        legend(ax, legend_h(isgraphics(legend_h)), {cfg.CONDITIONS(isgraphics(legend_h)).name}, ...
            'Interpreter', 'none', 'Location', 'northeast');
    end
    hold(ax, 'off');
end
drawnow;
end

function save_population_figure(fig, out_png)
frame = getframe(fig);
imwrite(frame.cdata, out_png);
close(fig);
end

function token = safe_plot_token(x)
token = regexprep(char(string(x)), '[^\w\-+]', '_');
if isempty(token)
    token = 'empty';
end
end

function pop_data = build_population_psth_data(unit_rasters, cfg, conv_kernel)
n_windows = numel(unit_rasters(1).windows);
n_conditions = numel(cfg.CONDITIONS);

pop_data = struct();
pop_data.n_units = numel(unit_rasters);
pop_data.Neuron_ID = {unit_rasters.Neuron_ID};
pop_data.windows = repmat(struct( ...
    'name', '', 'align_state', [], 't_start_s', [], 't_end_s', [], ...
    'conditions', []), n_windows, 1);

for wi = 1:n_windows
    w_ref = unit_rasters(1).windows(wi);
    pop_data.windows(wi).name = w_ref.name;
    pop_data.windows(wi).align_state = w_ref.align_state;
    pop_data.windows(wi).t_start_s = w_ref.t_start_s;
    pop_data.windows(wi).t_end_s = w_ref.t_end_s;
    pop_data.windows(wi).conditions = repmat(struct( ...
        'name', '', 'n_units', 0, 'n_trials_total', 0, ...
        'bin_centers_s', [], 'mean_rate_hz', [], 'sem_rate_hz', []), n_conditions, 1);

    for ci = 1:n_conditions
        [unit_means, bin_centers, n_trials_vec] = collect_condition_means( ...
            unit_rasters, wi, ci, cfg, conv_kernel);
        if isempty(unit_means)
            continue;
        end

        pop_mean = mean(unit_means, 1, 'omitnan');
        n_units_ci = size(unit_means, 1);
        pop_sem = std(unit_means, 0, 1, 'omitnan') ./ sqrt(max(n_units_ci, 1));

        pop_data.windows(wi).conditions(ci).name = cfg.CONDITIONS(ci).name;
        pop_data.windows(wi).conditions(ci).n_units = n_units_ci;
        pop_data.windows(wi).conditions(ci).n_trials_total = sum(n_trials_vec);
        pop_data.windows(wi).conditions(ci).bin_centers_s = bin_centers;
        pop_data.windows(wi).conditions(ci).mean_rate_hz = pop_mean;
        pop_data.windows(wi).conditions(ci).sem_rate_hz = pop_sem;
    end
end
end

function unit_rasters = load_unit_raster_windows(raster_root)
unit_rasters = struct([]);
raster_files = dir(fullfile(raster_root, '*_raster.mat'));
for i = 1:numel(raster_files)
    loaded = load(fullfile(raster_root, raster_files(i).name), 'Neuron_ID', 'windows');
    if ~isfield(loaded, 'windows') || isempty(loaded.windows)
        continue;
    end
    entry = struct('Neuron_ID', loaded.Neuron_ID, 'windows', loaded.windows);
    unit_rasters = [unit_rasters; entry]; %#ok<AGROW>
end
end

function [unit_means, bin_centers, n_trials_vec] = collect_condition_means( ...
    unit_rasters, wi, ci, cfg, conv_kernel)
unit_means = [];
bin_centers = [];
n_trials_vec = [];

for u = 1:numel(unit_rasters)
    if numel(unit_rasters(u).windows) < wi
        continue;
    end
    w = unit_rasters(u).windows(wi);
    [mean_rate, centers, n_trials] = unit_condition_psth(w, ci, cfg, conv_kernel);
    if isempty(mean_rate)
        continue;
    end
    if isempty(bin_centers)
        bin_centers = centers(:).';
    elseif numel(centers) ~= numel(bin_centers) || any(centers(:) ~= bin_centers(:))
        continue;
    end
    unit_means = [unit_means; mean_rate(:).']; %#ok<AGROW>
    n_trials_vec = [n_trials_vec; n_trials]; %#ok<AGROW>
end
end

function [mean_rate, psth_centers, n_trials] = unit_condition_psth(w, ci, cfg, conv_kernel)
% Same pad -> smooth -> crop -> psth-bin path as epp_plot_psth.
mean_rate = [];
psth_centers = [];
n_trials = 0;
if ~isfield(w, 'raster') || isempty(w.raster) || ~isfield(w, 'cond_mask') ...
        || isempty(w.cond_mask) || ci > size(w.cond_mask, 2)
    return
end
keep_mask = w.cond_mask(:, ci);
if ~any(keep_mask)
    return
end

core_cols = (w.psth_pad_bins + 1):(size(w.raster, 2) - w.psth_pad_bins);
psth_edges = w.t_start_s:cfg.psth.bin_size_s:w.t_end_s;
if numel(psth_edges) < 2 || psth_edges(end) < w.t_end_s
    psth_edges(end+1) = w.t_end_s; %#ok<AGROW>
end
psth_centers = psth_edges(1:end-1).' + diff(psth_edges(1:2)) / 2;
n_psth_bins = numel(psth_centers);
raster_to_psth_bin = discretize(w.bin_centers(core_cols), psth_edges);

cond_rate = double(w.raster(keep_mask, :)) ./ w.bin_size_s;
cond_rate = conv2(cond_rate, conv_kernel, 'same');
cond_rate = cond_rate(:, core_cols);
cond_rate_psth = NaN(size(cond_rate, 1), n_psth_bins);
for bi = 1:n_psth_bins
    src_cols = raster_to_psth_bin == bi;
    if any(src_cols)
        cond_rate_psth(:, bi) = mean(cond_rate(:, src_cols), 2, 'omitnan');
    end
end
mean_rate = mean(cond_rate_psth, 1, 'omitnan');
n_trials = nnz(keep_mask);
end

function conv_kernel = psth_conv_kernel(cfg)
bin_size_s = cfg.raster_bin_size_s;
switch lower(char(cfg.psth.smoothing_kernel))
    case 'gaussian'
        sigma_bins = max(cfg.psth.smoothing_width_s / bin_size_s, eps);
        radius_bins = max(1, ceil(4 * sigma_bins));
        x = -radius_bins:radius_bins;
        conv_kernel = exp(-0.5 * (x / sigma_bins).^2);
        conv_kernel = conv_kernel ./ sum(conv_kernel);
    case 'box'
        box_bins = max(1, round(cfg.psth.smoothing_width_s / bin_size_s));
        conv_kernel = ones(1, box_bins) / box_bins;
    otherwise
        conv_kernel = 1;
end
end

function color = normalize_plot_color(color_in)
color = color_in(:).';
if numel(color) ~= 3
    color = [0 0 0];
end
if max(color) > 1
    color = color / 255;
end
end