function unit_statistics = epp_finalize_epoch_statistics(cfg, unit_statistics)
%EPP_FINALIZE_EPOCH_STATISTICS  MC adjustment and direction labels on unit stats.
%
%   unit_statistics = epp_finalize_epoch_statistics(cfg, unit_statistics)
%
%   Called after all per-unit tests, before epp_save_unit_statistics.
%   cfg.statistics.multiple_correction:
%     .method   '' | 'bonferroni' | 'fdr_bh'
%     .families cell {family_id, {comparison names}}; empty name list = all
%               comparisons on that unit. Names match cmp.name (table column
%               "name"), not MATLAB field names under .comparisons.
%   Families are corrected independently per Neuron_ID. Raw p is kept; p_adj
%   is set when method is nonempty. direction_label uses p_adj when present.
%
%   cfg.statistics.combined_comparisons (from statistics.combined at load):
%     { name, {source cmp.name...}, mode } with mode OR | AND | COMBINE.
%     Processed after primary labels, in row order (later rows may use earlier
%     combined names). Missing source → label '-'.

mc = mc_options_from_cfg(cfg);
default_alpha = default_alpha_from_cfg(cfg);
combined_defs = combined_defs_from_cfg(cfg);

unit_statistics = apply_multiple_comparison_correction(unit_statistics, mc);
unit_statistics = assign_direction_labels(unit_statistics, default_alpha, mc);
unit_statistics = apply_combined_comparisons(unit_statistics, combined_defs);
end

function defs = combined_defs_from_cfg(cfg)
defs = repmat(struct('name', '', 'field_name', '', 'sources', {{}}, 'mode', ''), 0, 1);
if isfield(cfg, 'statistics') && isfield(cfg.statistics, 'combined_comparisons')
    defs = cfg.statistics.combined_comparisons;
end
end

function mc = mc_options_from_cfg(cfg)
mc = struct('method', '', 'families', repmat(struct('id', '', 'names', {{}}), 0, 1));
if ~isfield(cfg, 'statistics')
    return;
end
if isfield(cfg.statistics, 'multiple_correction')
    mcs = cfg.statistics.multiple_correction;
    if isfield(mcs, 'method') && ~isempty(mcs.method)
        mc.method = lower(strtrim(char(string(mcs.method))));
    end
    if isfield(mcs, 'families') && ~isempty(mcs.families)
        mc.families = parse_mc_families(mcs.families);
    end
end
end

function families = parse_mc_families(families_cell)
families = repmat(struct('id', '', 'names', {{}}), 0, 1);
if ~iscell(families_cell)
    return;
end
for r = 1:size(families_cell, 1)
    row = families_cell(r, :);
    if numel(row) < 1
        continue;
    end
    fam = struct('id', '', 'names', {{}});
    fam.id = char(string(row{1}));
    if numel(row) >= 2 && ~isempty(row{2})
        names_in = row{2};
        if ischar(names_in) || isstring(names_in)
            fam.names = {char(string(names_in))};
        elseif iscell(names_in)
            fam.names = cellfun(@(x) char(string(x)), names_in, 'UniformOutput', false);
        end
    end
    families(end + 1) = fam; %#ok<AGROW>
end
end

function default_alpha = default_alpha_from_cfg(cfg)
default_alpha = 0.05;
if isfield(cfg, 'statistics') && isfield(cfg.statistics, 'alpha') ...
        && isscalar(cfg.statistics.alpha) && isfinite(cfg.statistics.alpha)
    default_alpha = cfg.statistics.alpha;
end
end

function unit_statistics = apply_multiple_comparison_correction(unit_statistics, mc)
for u = 1:numel(unit_statistics)
    unit_statistics(u) = apply_mc_per_unit(unit_statistics(u), mc);
end
end

function unit = apply_mc_per_unit(unit, mc)
if ~isfield(unit, 'comparisons') || isempty(unit.comparisons)
    return;
end
field_names = fieldnames(unit.comparisons);
if isempty(mc.method)
    for k = 1:numel(field_names)
        cmp = unit.comparisons.(field_names{k});
        cmp.p_adj = cmp.p;
        cmp.mc_family = '';
        cmp.mc_method = '';
        unit.comparisons.(field_names{k}) = cmp;
    end
    return;
end

assigned = false(numel(field_names), 1);
families = mc.families;
if isempty(families)
    families = struct('id', 'all', 'names', {{}});
end

for f = 1:numel(families)
    fam = families(f);
    idx = comparison_indices_in_family(unit, field_names, fam.names, assigned);
    if isempty(idx)
        continue;
    end
    p_raw = zeros(numel(idx), 1);
    for j = 1:numel(idx)
        p_raw(j) = unit.comparisons.(field_names{idx(j)}).p;
    end
    p_adj = adjust_p_values(p_raw, mc.method);
    for j = 1:numel(idx)
        fn = field_names{idx(j)};
        cmp = unit.comparisons.(fn);
        cmp.p_adj = p_adj(j);
        cmp.mc_family = fam.id;
        cmp.mc_method = mc.method;
        unit.comparisons.(fn) = cmp;
        assigned(idx(j)) = true;
    end
end

for k = 1:numel(field_names)
    if assigned(k)
        continue;
    end
    cmp = unit.comparisons.(field_names{k});
    cmp.p_adj = cmp.p;
    cmp.mc_family = '';
    cmp.mc_method = '';
    unit.comparisons.(field_names{k}) = cmp;
end
end

function idx = comparison_indices_in_family(unit, field_names, family_names, already_assigned)
idx = [];
for k = 1:numel(field_names)
    if already_assigned(k)
        continue;
    end
    cmp = unit.comparisons.(field_names{k});
    if ~isfield(cmp, 'name')
        continue;
    end
    cmp_name = char(string(cmp.name));
    if isempty(family_names) || any(strcmp(cmp_name, family_names))
        idx(end + 1) = k; %#ok<AGROW>
    end
end
end

function p_adj = adjust_p_values(p_raw, method)
p_adj = nan(size(p_raw));
finite = isfinite(p_raw);
if ~any(finite)
    return;
end
p = p_raw(finite);
switch lower(method)
    case 'bonferroni'
        adj = min(p * numel(p), 1);
    case 'fdr_bh'
        adj = fdr_bh(p);
    otherwise
        error('epp_finalize_epoch_statistics:UnknownMCMethod', ...
            'multiple_correction.method must be '''', ''bonferroni'', or ''fdr_bh''.');
end
p_adj(finite) = adj;
end

function p_adj = fdr_bh(p)
% Benjamini-Hochberg FDR on a vector of p-values (finite only).
p = p(:);
m = numel(p);
[p_sorted, order] = sort(p);
q = p_sorted .* m ./ (1:m)';
for i = m - 1:-1:1
    q(i) = min(q(i), q(i + 1));
end
q = min(q, 1);
p_adj = nan(m, 1);
p_adj(order) = q;
end

function unit_statistics = assign_direction_labels(unit_statistics, default_alpha, mc)
use_adj = ~isempty(mc.method);
for u = 1:numel(unit_statistics)
    if ~isfield(unit_statistics(u), 'comparisons') || isempty(unit_statistics(u).comparisons)
        continue;
    end
    names = fieldnames(unit_statistics(u).comparisons);
    for k = 1:numel(names)
        cmp = unit_statistics(u).comparisons.(names{k});
        alpha = default_alpha;
        if isfield(cmp, 'alpha') && isscalar(cmp.alpha) && isfinite(cmp.alpha)
            alpha = cmp.alpha;
        end
        sign_labels = cmp.sign_labels;
        if isempty(sign_labels)
            sign_labels = {'', ''};
        end
        p_label = cmp.p;
        if use_adj && isfield(cmp, 'p_adj') && isfinite(cmp.p_adj)
            p_label = cmp.p_adj;
        end
        cmp.direction_label = direction_label_from_means( ...
            p_label, cmp.mean_a, cmp.mean_b, sign_labels, alpha);
        unit_statistics(u).comparisons.(names{k}) = cmp;
    end
end
end

function label = direction_label_from_means(p, mean_a, mean_b, sign_labels, alpha)
label = '-';
if iscell(sign_labels) && numel(sign_labels) == 1 && iscell(sign_labels{1})
    sign_labels = sign_labels{1};
end
if ~iscell(sign_labels) || numel(sign_labels) < 2
    return;
end
if ~isfinite(p) || p >= alpha || ~isfinite(mean_a) || ~isfinite(mean_b)
    return;
end
diff_ab = mean_a - mean_b;
if diff_ab < 0
    label = sign_labels{1};
elseif diff_ab > 0
    label = sign_labels{2};
end
end

function unit_statistics = apply_combined_comparisons(unit_statistics, combined_defs)
if isempty(combined_defs)
    return;
end
for u = 1:numel(unit_statistics)
    unit_statistics(u) = apply_combined_per_unit(unit_statistics(u), combined_defs);
end
end

function unit = apply_combined_per_unit(unit, combined_defs)
if ~isfield(unit, 'comparisons')
    unit.comparisons = struct();
end
for d = 1:numel(combined_defs)
    def = combined_defs(d);
    labels = cell(1, numel(def.sources));
    for s = 1:numel(def.sources)
        labels{s} = direction_label_for_cmp_name(unit, def.sources{s});
    end
    direction = combine_direction_labels(labels, def.mode);
    unit.comparisons.(def.field_name) = struct( ...
        'name', def.name, ...
        'comparison_scope', 'combined', ...
        'combine_mode', def.mode, ...
        'components', {def.sources}, ...
        'direction_label', direction, ...
        'test', '', ...
        'epoch', '', ...
        'conditions', [], ...
        'baseline_epoch', '', ...
        'baseline_conditions', [], ...
        'sign_labels', {{'', ''}}, ...
        'p', NaN, ...
        'p_adj', NaN, ...
        'mc_family', '', ...
        'mc_method', '', ...
        'n_a', NaN, ...
        'n_b', NaN, ...
        'tstat', NaN, ...
        'df', NaN, ...
        'mean_a', NaN, ...
        'mean_b', NaN);
end
end

function label = direction_label_for_cmp_name(unit, cmp_name)
cmp_name = char(string(cmp_name));
fields = fieldnames(unit.comparisons);
for k = 1:numel(fields)
    cmp = unit.comparisons.(fields{k});
    if isfield(cmp, 'name') && strcmp(char(string(cmp.name)), cmp_name)
        if isfield(cmp, 'direction_label') && ~isempty(cmp.direction_label)
            label = char(string(cmp.direction_label));
        else
            label = '-';
        end
        return;
    end
end
label = '-';
end

function label = combine_direction_labels(labels, mode)
labels = cellfun(@(x) char(string(x)), labels, 'UniformOutput', false);
switch upper(mode)
    case 'OR'
        label = combine_labels_or(labels);
    case 'AND'
        label = combine_labels_and(labels);
    case 'COMBINE'
        label = combine_labels_concat(labels);
    otherwise
        error('epp_finalize_epoch_statistics:InvalidCombineMode', ...
            'combine mode must be OR, AND, or COMBINE.');
end
end

function label = combine_labels_or(labels)
% One significant direction with the rest '-'; all '-'; all same.
non_dash = labels(~strcmp(labels, '-'));
if isempty(non_dash)
    label = '-';
    return;
end
u = unique(non_dash, 'stable');
if numel(u) > 1
    label = 'incongruent';
    return;
end
if all(cellfun(@(l) strcmp(l, '-') || strcmp(l, u{1}), labels))
    label = u{1};
else
    label = 'incongruent';
end
end

function label = combine_labels_and(labels)
if all(strcmp(labels, '-'))
    label = '-';
    return;
end
if any(strcmp(labels, '-'))
    label = 'incongruent';
    return;
end
u = unique(labels, 'stable');
if numel(u) == 1
    label = u{1};
else
    label = 'incongruent';
end
end

function label = combine_labels_concat(labels)
if all(strcmp(labels, '-'))
    label = '-';
    return;
end
label = '';
for i = 1:numel(labels)
    label = [label labels{i}]; %#ok<AGROW>
end
end