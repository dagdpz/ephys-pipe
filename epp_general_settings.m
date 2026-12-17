function cfg = epp_general_settings(project, cfg)
%EPP_GENERAL_SETTINGS  Default paths and analysis parameters.
%
%   cfg = epp_general_settings(project, cfg)
%
%   Inputs:
%     project - char/string. Project folder name under settings/<project>/.
%     cfg     - struct, optional. Must already contain cfg.project_version
%               (set by epp_load_cfg). Missing cfg starts from struct().
%
%   Outputs:
%     cfg with defaults for:
%       roots.*, sorting_sheet, spike_threshold, unit_info_file,
%       monkeys, datasets, session_range, todo.*,
%       min_edge_rate_hz, raster_*, WINDOWS, EPOCHS, CONDITIONS,
%       movements, psth, statistics.
%     Project/version scripts may override afterward.
%
%   Pipeline toggles (cfg.todo.*): false skips that stage in epp_initiation.
%   session_range: optional per-monkey inclusive Session date bounds
%     cfg.session_range.<Monkey> = [YYYYMMDD YYYYMMDD]; missing/[] = all.

if nargin < 2 || isempty(cfg)
    cfg = struct;
end

if nargin < 1 || isempty(project)
    error('Provide project name.');
end

% Path roots. Project settings live in this repo under settings/<project>/.
repo_root = fileparts(mfilename('fullpath'));
cfg.roots.settings = [fullfile(repo_root, 'settings', project) filesep];
cfg.roots.sorting_tables = 'Y:\Data\Sorting_tables';
cfg.roots.ephys_tanks = 'Y:\Data\TDTtanks';
cfg.roots.behavior = 'Y:\Data';
cfg.roots.project_version = fullfile('Y:\Projects', project, 'EPP', cfg.project_version);
cfg.roots.processed_trials = fullfile(cfg.roots.project_version, 'behavior');
cfg.roots.raster = fullfile(cfg.roots.project_version, 'rasters');
cfg.roots.epochs = fullfile(cfg.roots.project_version, 'epochs');
cfg.roots.psth = fullfile(cfg.roots.project_version, 'unit_psth');
cfg.roots.population_psth = fullfile(cfg.roots.project_version, 'population_psth');
cfg.roots.statistics = fullfile(cfg.roots.project_version, 'statistics');

% Sorting workbook sheet, spike-file threshold token, and unit_info.mat path.
% Spike files are dataspikes_rb<FFF>_ch<CCC>_<spike_threshold>.mat.
cfg.sorting_sheet = 'automatic_sorting';
cfg.spike_threshold = 'negthr';
cfg.unit_info_file = fullfile(cfg.roots.project_version, 'unit_info.mat');
cfg.site_info_file = fullfile(cfg.roots.project_version, 'site_info.mat');

% Default pipeline behavior (project/version settings may override).
cfg.monkeys = {};
cfg.datasets = [];

% Inclusive Session date range per monkey: [start_YYYYMMDD end_YYYYMMDD].
% Missing field or [] keeps all sessions for that monkey.
% Example: cfg.session_range.Feno = [20170501 20171231];
cfg.session_range.Feno = [0 inf];

% Which stages epp_initiation runs (project/version may flip these).
cfg.todo.unit_info = true;              % sorting tables -> unit_info.mat
cfg.todo.prepare_blocks = true;         % sync behavior, write block payloads
cfg.todo.build_rasters = true;          % load unit + write rasters/epochs
cfg.todo.plot_psth = true;              % per-unit PSTH PNG
cfg.todo.compute_statistics = true;     % epoch tests + unit_statistics table
cfg.todo.plot_population_psth = true;   % population mean PSTH from rasters

% Drop leading and trailing trials at or below this rate (spikes/s).
% Rate is that unit's spikes from one trial timestamp to the next.
cfg.min_edge_rate_hz = 0;

% Default raster settings used by epp_initiation.
cfg.raster_bin_size_s = 0.001;
% Boxcar width in raster bins after interpolation. 1 leaves the trace unchanged.
% Which traces are downsampled first is behavior_to_downsample in epp_build_rasters.
cfg.raster_smooth_samples = 1;
cfg.WINDOWS = struct( ...
    'name', {'Default'}, ...
    'align_state', {2}, ...
    't_start_s', {-0.5}, ...
    't_end_s', {1.0});


% EPOCHS table: name | state | start | end
% Converted to struct array in epp_load_cfg.
cfg.EPOCHS = { ...
    'INI',   2,  -0.4,  -0.1; ...
    'Facq',  3,  -0.4,  -0.1; ...
    'Fhol',  6,  -0.3,   0; ...
    'Cue',   6,   0.06,  0.12; ...
    'Del',   4,  -0.3,   0; ...
    'PreS',  60, -0.22, -0.02; ...
    'PeriS', 60, -0.02,  0.08; ...
    'PostS', 61,  0.05,  0.2; ...
    'PreR',  62, -0.4,  -0.1; ...
    'PeriR', 62, -0.05,  0.25; ...
    'PostR', 63,  0.1,   0.4; ...
    'Thol',  20, -0.3,   0; ...
    };

cfg.CONDITIONS = struct( ...
    'name', {'Ipsi', 'Contra'}, ...
    'color', {[200 55 12], [100 55 22]}, ...
    'parameters', num2cell(struct('choice', {0, 0}, 'hemifield', {-1, 1})));


% Saccade/reach detection. Passed to MP_add_saccades_and_reaches as cfg.movements.
% saccade_definition: 'closest_big_enough' (default), 'biggest_close_enough',
%   'last_in_state', 'first_in_state', 'first_big_enough',
%   'first_end_in_target', 'first_start_in_target'
% reach_definition: 'first_touch_in_target' (default), 'first_touch',
%   'state_change_position'
cfg.movements.interpolated_SR = 1000;
cfg.movements.downsampling = 1;
cfg.movements.smoothing_samples = 12;
cfg.movements.sac_ini_t = 200;       % saccade onset velocity threshold
cfg.movements.sac_end_t = 50;        % saccade offset velocity threshold
cfg.movements.sac_min_dur = 0.03;
cfg.movements.sac_min_amp = 2;
cfg.movements.sac_max_off = 50;
cfg.movements.nsacc_max = 20;
cfg.movements.saccade_definition = 'closest_big_enough';
cfg.movements.reach_definition = 'first_touch_in_target';
cfg.movements.correct_offset = 1;
cfg.movements.enable_cleaning = 1;

% Default PSTH plotting settings.
cfg.psth.bin_size_s = 0.01;
cfg.psth.smoothing_kernel = 'gaussian'; % 'gaussian' or 'box'
cfg.psth.smoothing_width_s = 0.03;
% Condition indices per vertical subplot. {} draws every condition on one axes.
% {1, 2, 3} is one subplot per condition. {[1 2], [3 4]} overlays within a subplot.
cfg.psth.condition_subplots = {};

% Population PSTH (epp_plot_population_psth).
% stat_comparisons: cmp.name values from unit_statistics; empty = one plot, all
% units with rasters (legacy). groups: {id, 'all'} or {id, unit_info_field, value}.
cfg.population_psth.stat_comparisons = {};
cfg.population_psth.groups = { ...
    'all', 'all'; ...
    };
% Population PSTH normalization: {epoch_name, type, {cond_groups}}.
% type: 'baseline' | 'divisive' | 'signalchange'. Each cond_groups{k} lists
% condition indices pooled for EP_g. Empty = raw Hz (no epochs load).
cfg.population_psth.normalization = {};

% Statistics (cell tables; merged to cfg.statistics.comparisons in epp_load_cfg).
%
% within_epoch:  name | epoch | conditions | baseline_conditions | sign_labels
% across_epochs: name | epoch | conditions | baseline_epoch | sign_labels
% sign_labels: {label if p<alpha & mean_a>mean_b, label if p<alpha & mean_a<mean_b}; else '-'
cfg.statistics.alpha = 0.05;
cfg.statistics.within_epoch = { ...
    'PreSpace',  'PreR', [1 2], [3 4], {'pos', 'neg'}; ...
    'PeriSpace', 'PeriR', [1 2], [3 4], {'pos', 'neg'}; ...
    };

cfg.statistics.across_epochs = { ...
    'Cue_vs_INI',  'Cue',   [1 2], 'INI', {'pos', 'neg'}; ...
    'PeriR_vs_INI','PeriR', [1 2], 'INI', {'pos', 'neg'}; ...
    };

cfg.statistics.within_epoch_test = 'unpaired_ttest';   % or unpaired_ranksum
cfg.statistics.across_epochs_test = 'paired_ttest';    % or paired_signrank

% Multiple comparison (per Neuron_ID, before direction_label). method '' = off.
% families: {family_id, {cmp.name strings}}; empty name cell = all comparisons.
cfg.statistics.multiple_correction.method = '';
cfg.statistics.multiple_correction.families = { ...
    'all_epoch_comparisons', {}; ...
    };

% Combined direction_label after MC (processed top-to-bottom).
% { output_name, {source cmp.name...}, OR|AND|COMBINE }
cfg.statistics.combined = { ...
    };

end
