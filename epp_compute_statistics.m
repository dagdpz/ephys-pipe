function unit_statistic = epp_compute_statistics(cfg, unit_row)
%EPP_COMPUTE_STATISTICS  Epoch firing-rate comparisons for one unit.
%
%   unit_statistic = epp_compute_statistics(cfg, unit_row)
%
%   Inputs:
%     cfg      - from epp_load_cfg. Reads
%                cfg.paths.epochs/<Neuron_ID>_epochs.mat; uses
%                cfg.statistics.comparisons and cond_mask. No spike files.
%     unit_row - one unit_info element (Neuron_ID).
%
%   Outputs:
%     unit_statistic.Neuron_ID, .comparisons.<name> with n_a/n_b, p, tstat,
%     df, mean_a/mean_b, comparison metadata (no direction_label; see
%     epp_finalize_epoch_statistics before save).
%
%   Events kept when any requested cond_mask column is true. Unpaired:
%   pool those rates. Paired: match unit-local trial_n; require equal event
%   counts per trial; sort by event_time.
%
%   Tests (cfg.statistics.within_epoch_test / across_epochs_test):
%     unpaired_ttest | unpaired_ranksum (Wilcoxon rank-sum)
%     paired_ttest   | paired_signrank (Wilcoxon signed-rank)
%   tstat holds t or normal-approx z; df only for t-tests.

unit_statistic = struct('Neuron_ID', unit_row.Neuron_ID, 'comparisons', struct());
epochs_file = fullfile(cfg.paths.epochs, sprintf('%s_epochs.mat', unit_row.Neuron_ID));
if ~isfile(epochs_file)
    error('epp_compute_statistics:MissingRaster', ...
        'No raster for %s. Run epp_build_rasters first.', unit_row.Neuron_ID);
end
loaded = load(epochs_file, 'epochs');
if ~isfield(loaded, 'epochs') || isempty(loaded.epochs)
    error('epp_compute_statistics:NoEpochRates', ...
        'Raster %s has no epochs. Re-run epp_build_rasters.', unit_row.Neuron_ID);
end

unit_statistic.comparisons = build_unit_comparisons(loaded.epochs, cfg);
end

function comparisons = build_unit_comparisons(epochs, cfg)
comparisons = struct();
if isempty(epochs)
    epoch_idx_by_name = containers.Map('KeyType', 'char', 'ValueType', 'double');
else
    epoch_idx_by_name = containers.Map({epochs.name}, num2cell(1:numel(epochs)));
end

for i = 1:numel(cfg.statistics.comparisons)
    cmp_def = cfg.statistics.comparisons(i);
    fr_a = epochs(resolve_epoch_index(epoch_idx_by_name, cmp_def.epoch));
    fr_b = epochs(resolve_epoch_index(epoch_idx_by_name, cmp_def.baseline_epoch));
    [rates_a, rates_b] = comparison_rates(fr_a, fr_b, cmp_def);

    alpha = 0.05;
    if isfield(cfg.statistics, 'alpha') && isscalar(cfg.statistics.alpha) ...
            && isfinite(cfg.statistics.alpha)
        alpha = cfg.statistics.alpha;
    end

    meta = struct( ...
        'comparison_scope', cmp_def.comparison_scope, ...
        'name', cmp_def.name, ...
        'epoch', cmp_def.epoch, ...
        'conditions', cmp_def.conditions, ...
        'baseline_epoch', cmp_def.baseline_epoch, ...
        'baseline_conditions', cmp_def.baseline_conditions, ...
        'sign_labels', {cmp_def.sign_labels}, ...
        'alpha', alpha);

    field_name = comparison_field_name(cmp_def.name);
    comparisons.(field_name) = run_statistical_test(cmp_def.test, rates_a, rates_b, meta);
end
end

function [rates_a, rates_b] = comparison_rates(fr_a, fr_b, cmp_def)
mask_a = event_condition_keep(fr_a, cmp_def.conditions);
mask_b = event_condition_keep(fr_b, cmp_def.baseline_conditions);

if is_paired_statistical_test(cmp_def.test)
    [rates_a, rates_b] = pair_epoch_rates_by_trial(fr_a, fr_b, mask_a, mask_b);
else
    rates_a = fr_a.rate_hz(mask_a);
    rates_b = fr_b.rate_hz(mask_b);
end
end

function keep = event_condition_keep(fr, condition_idxs)
% True when unit-local trial_n is valid and any cond_mask column is true.
n = numel(fr.rate_hz);
keep = false(n, 1);
if ~isfield(fr, 'cond_mask') || isempty(fr.cond_mask)
    return
end
cols = condition_idxs(:).';
cols = cols(cols >= 1 & cols <= size(fr.cond_mask, 2));
if isempty(cols)
    return
end
keep = fr.trial_n(:) > 0 & any(fr.cond_mask(:, cols), 2);
end

function [rates_a, rates_b] = pair_epoch_rates_by_trial(fr_a, fr_b, mask_a, mask_b)
% Pair on unit-local trial_n. Same event count required; sort by event_time.
idx_a = find(mask_a);
idx_b = find(mask_b);
shared = intersect(fr_a.trial_n(idx_a), fr_b.trial_n(idx_b), 'stable');
rates_a = zeros(0, 1);
rates_b = zeros(0, 1);
for s = 1:numel(shared)
    trial_id = shared(s);
    sel_a = idx_a(fr_a.trial_n(idx_a) == trial_id);
    sel_b = idx_b(fr_b.trial_n(idx_b) == trial_id);
    if numel(sel_a) ~= numel(sel_b)
        continue
    end
    [~, order_a] = sort(fr_a.event_time(sel_a));
    [~, order_b] = sort(fr_b.event_time(sel_b));
    rates_a = [rates_a; fr_a.rate_hz(sel_a(order_a))]; %#ok<AGROW>
    rates_b = [rates_b; fr_b.rate_hz(sel_b(order_b))]; %#ok<AGROW>
end
end

function epoch_idx = resolve_epoch_index(epoch_idx_by_name, epoch_name)
if ~isKey(epoch_idx_by_name, epoch_name)
    error('epp_compute_statistics:UnknownEpoch', 'Unknown epoch: %s', epoch_name);
end
epoch_idx = epoch_idx_by_name(epoch_name);
end


function result = run_statistical_test(test_name, sample_a, sample_b, meta)
result = meta;
result.test = test_name;
result.n_a = 0;
result.n_b = 0;
result.p = NaN;
result.tstat = NaN;
result.df = NaN;
result.mean_a = NaN;
result.mean_b = NaN;

sample_a = sample_a(:);
sample_b = sample_b(:);

switch lower(test_name)
    case 'paired_ttest'
        [sample_a, sample_b, n_ok] = paired_finite_samples(sample_a, sample_b);
        result.n_a = n_ok;
        result.n_b = n_ok;
        if n_ok < 2
            return;
        end
        [~, p, ~, stats] = ttest(sample_a, sample_b);
        result.p = p;
        result.tstat = stats.tstat;
        result.df = stats.df;
        result.mean_a = mean(sample_a);
        result.mean_b = mean(sample_b);

    case 'paired_signrank'
        [sample_a, sample_b, n_ok] = paired_finite_samples(sample_a, sample_b);
        result.n_a = n_ok;
        result.n_b = n_ok;
        if n_ok < 2
            return;
        end
        [p, ~, stats] = signrank(sample_a, sample_b, 'method', 'approximate');
        result.p = p;
        result.tstat = wilcoxon_z_from_stats(stats);
        result.mean_a = mean(sample_a);
        result.mean_b = mean(sample_b);

    case 'unpaired_ttest'
        sample_a = sample_a(isfinite(sample_a));
        sample_b = sample_b(isfinite(sample_b));
        result.n_a = numel(sample_a);
        result.n_b = numel(sample_b);
        if result.n_a < 2 || result.n_b < 2
            return;
        end
        [~, p, ~, stats] = ttest2(sample_a, sample_b);
        result.p = p;
        result.tstat = stats.tstat;
        result.df = stats.df;
        result.mean_a = mean(sample_a);
        result.mean_b = mean(sample_b);

    case 'unpaired_ranksum'
        sample_a = sample_a(isfinite(sample_a));
        sample_b = sample_b(isfinite(sample_b));
        result.n_a = numel(sample_a);
        result.n_b = numel(sample_b);
        if result.n_a < 2 || result.n_b < 2
            return;
        end
        [p, ~, stats] = ranksum(sample_a, sample_b, 'method', 'approximate');
        result.p = p;
        result.tstat = wilcoxon_z_from_stats(stats);
        result.mean_a = mean(sample_a);
        result.mean_b = mean(sample_b);

    otherwise
        error('epp_compute_statistics:UnknownTest', ...
            ['Unknown statistical test: %s. Use paired_ttest, paired_signrank, ' ...
            'unpaired_ttest, or unpaired_ranksum.'], test_name);
end
end

function tf = is_paired_statistical_test(test_name)
tf = ismember(lower(test_name), {'paired_ttest', 'paired_signrank'});
end

function [sample_a, sample_b, n] = paired_finite_samples(sample_a, sample_b)
valid = isfinite(sample_a) & isfinite(sample_b);
sample_a = sample_a(valid);
sample_b = sample_b(valid);
n = numel(sample_a);
end

function z = wilcoxon_z_from_stats(stats)
z = NaN;
if isempty(stats)
    return;
end
if isstruct(stats) && isfield(stats, 'zval') && isfinite(stats.zval)
    z = stats.zval;
end
end

function field_name = comparison_field_name(comparison_name)
field_name = matlab.lang.makeValidName(comparison_name);
end
