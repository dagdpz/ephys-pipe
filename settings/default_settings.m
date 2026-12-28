%% Pipeline-wide defaults (EPP). cfg.project / cfg.version / cfg.repo_root from loader.

cfg.pipeline = 'epp';

cfg.paths.root = 'Y:\';
cfg.paths.data_tdt = fullfile(cfg.paths.root, 'Data', 'TDTtanks');
cfg.paths.data_sorting = fullfile(cfg.paths.root, 'Data', 'Sorting_tables');
cfg.paths.data_behavior = fullfile(cfg.paths.root, 'Data');
cfg.paths.project = fullfile(cfg.paths.root, 'Projects', cfg.project);
cfg.paths.repo_settings = fullfile(cfg.repo_root, 'settings', cfg.project);

cfg.paths.run = fullfile(cfg.paths.project, 'EPP', cfg.version);
cfg.paths.behavior = fullfile(cfg.paths.run, 'behavior');
cfg.paths.rasters = fullfile(cfg.paths.run, 'rasters');
cfg.paths.epochs = fullfile(cfg.paths.run, 'epochs');
cfg.paths.psth = fullfile(cfg.paths.run, 'unit_psth');
cfg.paths.population_psth = fullfile(cfg.paths.run, 'population_psth');
cfg.paths.statistics = fullfile(cfg.paths.run, 'statistics');
cfg.paths.unit_info = fullfile(cfg.paths.run, 'unit_info.mat');
cfg.paths.site_info = fullfile(cfg.paths.run, 'site_info.mat');

cfg.sorting_sheet = 'automatic_sorting';
cfg.spike_threshold = 'negthr';
cfg.min_edge_rate_hz = 0;
cfg.contra_ipsi_relative_to = 'Hemisphere';

cfg.monkeys = {};
cfg.datasets = [];
cfg.session_range.Feno = [0 inf];

cfg.todo.unit_info = true;
cfg.todo.prepare_blocks = true;
cfg.todo.build_rasters = true;
cfg.todo.plot_psth = true;
cfg.todo.compute_statistics = true;
cfg.todo.plot_population_psth = true;

cfg.raster_bin_size_s = 0.001;
cfg.raster_smooth_samples = 1;
cfg.WINDOWS = struct( ...
    'name', {'Default'}, ...
    'type', {'state'}, ...
    'align_state', {2}, ...
    't_start_s', {-0.5}, ...
    't_end_s', {1.0});

cfg.EPOCHS = struct( ...
    'name',        {'INI',  'Facq', 'Fhol', 'Cue',  'Del',  'PreS',  'PeriS', 'PostS', 'PreR',  'PeriR', 'PostR', 'Thol'}, ...
    'align_state', {2,      3,      6,      6,      4,      60,      60,      61,      62,      62,      63,      20}, ...
    't_start_s',   {-0.4,   -0.4,   -0.3,   0.06,   -0.3,   -0.22,   -0.02,   0.05,    -0.4,    -0.05,   0.1,     -0.3}, ...
    't_end_s',     {-0.1,   -0.1,   0,      0.12,   0,      -0.02,   0.08,    0.2,     -0.1,    0.25,    0.4,     0});

cfg.CONDITIONS = struct( ...
    'name', {'Ipsi', 'Contra'}, ...
    'color', {[200 55 12], [100 55 22]}, ...
    'parameters', num2cell(struct('choice', {0, 0}, 'hemifield', {-1, 1})));

cfg.movements.interpolated_SR = 1000;
cfg.movements.downsampling = 1;
cfg.movements.smoothing_samples = 12;
cfg.movements.sac_ini_t = 200;
cfg.movements.sac_end_t = 50;
cfg.movements.sac_min_dur = 0.03;
cfg.movements.sac_min_amp = 2;
cfg.movements.sac_max_off = 50;
cfg.movements.nsacc_max = 20;
cfg.movements.saccade_definition = 'closest_big_enough';
cfg.movements.reach_definition = 'first_touch_in_target';
cfg.movements.correct_offset = 1;
cfg.movements.enable_cleaning = 1;

cfg.psth.bin_size_s = 0.01;
cfg.psth.smoothing_kernel = 'gaussian';
cfg.psth.smoothing_width_s = 0.03;
cfg.psth.condition_subplots = {};

cfg.population_psth.stat_comparisons = { '' };  % '' = all units per group; add cmp names to stratify
cfg.population_psth.groups = { 'all', 'all'; };
cfg.population_psth.normalization = {};

cfg.statistics.alpha = 0.05;
cfg.statistics.within_epoch = { ...
    'PreSpace',  'PreR', [1 2], [3 4], {'pos', 'neg'}; ...
    'PeriSpace', 'PeriR', [1 2], [3 4], {'pos', 'neg'}; ...
    };
cfg.statistics.across_epochs = { ...
    'Cue_vs_INI',  'Cue',   [1 2], 'INI', {'pos', 'neg'}; ...
    'PeriR_vs_INI','PeriR', [1 2], 'INI', {'pos', 'neg'}; ...
    };
cfg.statistics.within_epoch_test = 'unpaired_ttest';
cfg.statistics.across_epochs_test = 'paired_ttest';
cfg.statistics.multiple_correction.method = '';
cfg.statistics.multiple_correction.families = { 'all_epoch_comparisons', {}; };
cfg.statistics.combined = { };

cfg.plot.export_format = {'png'};