# ephys-pipe

Streamlined electrophysiology pipeline (started 2026): align MonkeyPsych behavior with TDT ephys blocks, attach UltraSort spike times, build event-aligned rasters, and plot condition-split PSTHs.

---

## Expected inputs

Everything the pipeline needs falls into four groups. Paths below use default roots from `epp_general_settings.m` (`Y:\...` on the lab machine); override via `cfg.roots.*` in project settings.

### 1. Settings

Project and version configuration live in this repo:

```
settings/
  <project>/
    general_project_settings.m    ← monkeys, datasets, WINDOWS, CONDITIONS, …
    <version>.m                   ← optional version overrides (e.g. version_a.m)
```

Loaded by `epp_load_cfg(project, version)` before any stage runs. See [Configuration](#configuration).

### 2. Metadata — electrode depths

One MATLAB script per monkey, co-located with the sorting table:

```
<cfg.roots.sorting_tables>/<monkey>/Electrode_depths_<Mon>.m
```

Example: `Y:\Data\Sorting_tables\Flaffus\Electrode_depths_Fla.m`

Executed with `run()`. Must define workspace variables:

| Variable | Meaning |
|----------|---------|
| `Session` | Session date(s) — scalar or array (`YYYYMMDD`) |
| `block` | Ephys block number(s) for each depth entry |
| `channels` | Channel number(s) at that depth |
| `z` | Electrode depth(s) in µm (same length as `channels` per entry) |

Used by `epp_update_sorting_table` to assign `Blocks` and `Filenumber` per channel. `channels` and `z` must match in length per entry.

### 3. Data

Raw recordings and spike-sorting outputs on disk (assumed present before preprocessing).

**TDT ephys blocks**

```
<cfg.roots.ephys_tanks>/<monkey>_phys/<YYYYMMDD>/Block-<N>/
```

Read with `TDTbin2mat_working` (epocs: `SVal`, `Tnum`, `RunN`, `Sess`). Run numbers for behavior matching: `unique(ephys_data.epocs.RunN.data)`.

**MonkeyPsych behavior**

```
<cfg.roots.behavior>/<monkey>/<YYYYMMDD>/<Mon>YYYY-MM-DD_<RR>.mat
```

`<Mon>` = first three characters of monkey name (`Flaffus` → `Fla`). `<RR>` = zero-padded run number (`01`, `02`, …), must match ephys `RunN` for that block. Variable required: `trial` (struct array).

Example: `Y:\Data\Flaffus\20180525\Fla2018-05-25_03.mat`

**UltraSort spike files (sortcode information)**

```
<cfg.roots.ephys_tanks>/<monkey>_phys/<YYYYMMDD>/dataspikes_rb<FFF>_ch<CCC>_negthr.mat
```

`<FFF>` = file number (3 digits), `<CCC>` = channel (3 digits). Variables: `cluster_class` (col 1 = sort code, col 2 = spike time in **ms**), `par.segmentends`, `par.sr`.

### 4. Sorting table (Excel) — separate from raw data

Curated unit list; **not** generated entirely by the pipeline. Lives next to the electrode-depths script:

```
<cfg.roots.sorting_tables>/<monkey>/<Mon>_UltraSort.xlsx
```

Example: `Y:\Data\Sorting_tables\Flaffus\Fla_UltraSort.xlsx`

The pipeline reads and writes sheet **`automatic_sorting`** only (`epp_sorting_table_to_units`, `epp_update_sorting_table`). Each update first copies the workbook to `<Mon>_UltraSort_backup_yyyymmdd_HHMMSS.xlsx` in the same folder, then replaces the live file with that one sheet.

**Columns filled automatically** (from spikes + electrode depths): `Session`, `Filenumber`, `Blocks`, `Channel`, `z`, `Unit`, `N_spk`, `Neuron_ID`, `Site_ID`, …

**Columns you maintain manually** — preserved across updates when session/site/unit match:

| Column | Why it matters |
|--------|------------------|
| **`Dataset`** | Numeric study/dataset ID. Filtered by `cfg.datasets` in project settings (e.g. `cfg.datasets = [3]`). Rows not in that list are skipped. **Set this before running the pipeline.** |
| **`Hemisphere`** | Recorded hemisphere per unit (`L` / `R`, case-insensitive). **Required** — `epp_load_unit_combined` errors if missing or invalid. Used to flip lateral trial variables (see [Trial enrichment](#trial-enrichment-stage-2)). |
| **`Perturbation`** | Perturbation per block, **same pipe format as `Blocks`** (e.g. blocks `\|2\|5\|` → perturbation `\|0\|1\|`). Set on `trial.perturbation` during block alignment. Scalar or empty → same value / `0` for all blocks. |
| `SNR`, stability, ranking | Quality / inclusion criteria |
| Grid-hole / anatomical fields | Any extra columns you use for curation |

**Other columns the pipeline depends on:**

| Column | Use |
|--------|-----|
| `Session` | Recording date (`YYYYMMDD`) |
| `Blocks` | Ephys blocks for this unit, e.g. `\|2\|5\|7\|` |
| `Channel`, `Filenumber`, `Unit` | Spike file lookup and sort code |
| `Neuron_ID` | Output filenames for rasters / PSTHs |

Rows with `Unit == 0` are dropped.

---

## Before running the pipeline

Assuming TDT blocks and behavioral `.mat` files are already on disk:

### 1. Create the electrode depths file

Write `Electrode_depths_<Mon>.m` for each monkey (see [Metadata](#2-metadata--electrode-depths)). One script per monkey; can cover many sessions/blocks.

### 2. Run UltraSort

Sort spikes and export `dataspikes_rb<FFF>_ch<CCC>_negthr.mat` into the session folder under `<monkey>_phys/<YYYYMMDD>/`.

### 3. Update the UltraSort table

```matlab
epp_update_sorting_table('Flaffus');                          % all sessions in source folder
epp_update_sorting_table('Flaffus', [20160608, 20160609]);    % specific dates only
```

This step is part of the ephys-pipe workflow but **not** called by `epp_initiation`.

**What it does:**

1. Copies `<Mon>_UltraSort.xlsx` to a timestamped backup, then reads sheet `automatic_sorting` only
2. Loads `Electrode_depths_<Mon>.m`
3. Scans UltraSort spike `.mat` files per session; assigns `Filenumber` from depth steps (>50 µm → new file), `Blocks` from electrode depths, sort codes from `cluster_class`
4. Merges with existing manual columns (SNR, stability, **`Dataset`**, etc.) where session/site/unit match
5. Replaces the workbook with a single sheet, **`automatic_sorting`**

**Spike source for updates:** merge-data folder on the lab server (`.../spikesorting/testdata/merge_data_structure/TDTbrain/<YYYYMMDD>/dataspikes*negthr.mat`). Align that path with your tanks or adjust `epp_update_sorting_table` if your layout differs.

### 4. Review and promote → ready to go

1. Open `<Mon>_UltraSort.xlsx`, sheet `automatic_sorting`
2. Fill or correct **manual columns**, especially **`Dataset`**, **`Hemisphere`**, and **`Perturbation`**
3. Confirm `cfg.datasets` and `cfg.monkeys` in project settings match the rows you kept

You are ready when `automatic_sorting` reflects the units you want and paths in [Expected inputs](#expected-inputs) resolve on your machine. The pre-update backup is the previous workbook.

---

## Running the pipeline

Add this repository to your MATLAB path, then:

```matlab
epp_initiation('project_tdt_brain', 'version_a');
```

`project` and `version` select settings under `settings/<project>/`. Stages can also be run individually:

```matlab
cfg = epp_load_cfg('project_tdt_brain', 'version_a');
epp_prepare_blocks(cfg);
loaded_units = load(cfg.unit_info_file, 'unit_info');
unit_info = loaded_units.unit_info;
processed_blocks = epp_load_saved_processed_blocks(cfg.roots.processed_trials);
unit_statistics = repmat(struct('Neuron_ID', '', 'comparisons', struct()), numel(unit_info), 1);
for u = 1:numel(unit_info)
    epp_build_rasters(cfg, unit_info(u), processed_blocks);
    unit_statistics(u) = epp_compute_statistics(cfg, unit_info(u));
    epp_plot_psth(cfg, unit_info(u));
end
epp_save_unit_statistics(cfg, unit_statistics);
epp_plot_population_psth(cfg);
```

### What `epp_initiation` does

Loads `cfg` once via `epp_load_cfg`, runs stage 1, loads `unit_info` once, then for each unit runs raster, statistics, and PSTH before writing the statistics table and the population PSTH:

#### Stage 1 — `epp_prepare_blocks`

1. Read `automatic_sorting` → build `unit_info`
2. For each relevant `(session, block)` from unit rows:
   - Load TDT ephys block
   - For each run in `epocs.RunN`: load matching behavior `.mat`, enrich trials (`MP_add_saccades_and_reaches`), synchronize (`epp_synchronization`), concatenate runs
   - Save one `block_payload` per block
3. Save `unit_info.mat` and `prepare_blocks_report.txt`

Behavior is mapped into ephys block time using state 2 as the trial anchor.

#### Stage 2 — `epp_build_rasters`

1. `epp_initiation` has already loaded `unit_info` and the block payloads; this call is one unit
2. **`epp_load_unit_combined`** loads the spike file, offsets behavioral timestamps by block segment start (`par.segmentends`), concatenates blocks
3. That loader tags `trial.block` and `trial.perturbation`, then **`epp_enrich_trials_for_unit`** flips lateral fields by `Hemisphere` (see below)
4. Per `cfg.WINDOWS` entry: align spikes to state events, bin, attach trial metadata
5. Per `cfg.EPOCHS` entry: one firing rate (spikes/s) per align event, plus `trial_n` (`raster_data.epochs`). Save `<Neuron_ID>_raster.mat`

#### Stage 3 — `epp_compute_statistics`

1. Load this unit's `<Neuron_ID>_raster.mat` field `epochs` (no spike reload) and return that unit's comparisons. Paired tests match on `trial_n`
2. Unpaired tests use those per-event rates after the condition mask. Paired tests (`across_epochs`) keep a trial only when both epochs have the same number of events from it, matched in time
3. Comparisons come from `cfg.statistics.comparisons` (built in `epp_load_cfg` from the two settings tables below)
4. After the unit loop, `epp_finalize_epoch_statistics` assigns `direction_label` (and later MC / combined contrasts)
5. `epp_save_unit_statistics` writes `unit_statistics.mat` and `unit_statistics.xlsx`

#### Trial enrichment (stage 2)

`epp_enrich_trials_for_unit(trials, unit_row)` runs inside `epp_load_unit_combined` after that unit's blocks are concatenated (stage 2). Sorting-table columns (exact header names):

| Excel column | Trial field | Rule |
|--------------|-------------|------|
| `Perturbation` | `perturbation` | Set per block during alignment (`\|0\|1\|` aligned with `Blocks`); default `0` |
| `Hemisphere` | — | `L`/`l` → multiplier **+1**, `R`/`r` → **−1**; **error** if neither |

**Lateral flip** (multiply by hemisphere multiplier):

- **Target positions and `hemifield`** (`tar_pos`, `nct_pos`, `fix_pos`, `reach_tar_pos_closest`, `saccade_tar_pos_closest`, `hemifield`): `real` part `*= multiplier`, `imag` unchanged; real-only fields stay real
- **Hands** (`demanded_hand`, `used_hand`, `reach_hand` if present): `1 → −1`, `2 → +1`, then `*= multiplier`

**Settings input (cell tables in project/general settings):**

| Field | Columns |
|-------|---------|
| `cfg.statistics.within_epoch` | `name \| epoch \| conditions_a \| conditions_b \| sign_labels` |
| `cfg.statistics.across_epochs` | `name \| epoch \| conditions \| baseline_epoch \| sign_labels` |
| `cfg.statistics.within_epoch_test` | `unpaired_ttest` or `unpaired_ranksum` (Wilcoxon rank-sum) |
| `cfg.statistics.across_epochs_test` | `paired_ttest` or `paired_signrank` (Wilcoxon signed-rank) |
| `cfg.statistics.alpha` | p-value cutoff for `direction_label` (default `0.05`) |
| `cfg.statistics.multiple_correction.method` | `''`, `bonferroni`, or `fdr_bh` |
| `cfg.statistics.multiple_correction.families` | `{family_id, {comparison names}}` per row; `cmp.name`; `{}` names = all comparisons on that unit |
| `cfg.statistics.combined` | `{name, {source names}, OR\|AND\|COMBINE}`; sources by `cmp.name`; order allows combining prior combined rows |

MC runs per `Neuron_ID` inside each family. Primary `direction_label` uses `p_adj` when method is set. **Combined** rows are built after that: **OR** (one direction with rest `-`), **AND** (all must match, no `-` unless all `-`), **COMBINE** (concat labels, all `-` → `-`). Missing source → `-`. Conflicts → `incongruent`.

`sign_labels` is `{label_if_mean_a_gt_mean_b, label_if_mean_a_lt_mean_b}` (typically `{'pos','neg'}`) when `p < alpha`; otherwise `direction_label` is `'-'`.

Condition indices refer to rows in `cfg.CONDITIONS`.

#### Stage 4 — `epp_plot_psth`

1. Load this unit's raster file
2. For each window, split aligned events (trials) by `cfg.CONDITIONS` — see [Condition parameters](#condition-parameters-cfgconditions)
3. Smooth raster rates, rebin to PSTH bins, plot PSTH + condition-colored raster
4. Save `<Neuron_ID>_psth.png` and `<Neuron_ID>_psth.mat`

#### Stage 5 — `epp_plot_population_psth`

1. Load `*_raster.mat` under `roots.raster` (same PSTH path as per-unit plots).
2. If `population_psth.stat_comparisons` is empty: one population mean ± SEM (`population_psth.png`).
3. Else: filter by `unit_statistics` (`name` + `direction_label`) and `population_psth.groups` (`{id,'all'}` or `{id, unit_info_field, value}`); one PNG + MAT per (comparison × label × group).
4. Optional `population_psth.normalization`: `{epoch_name, baseline|divisive|signalchange, {cond_groups}}` — group-mean epoch FR per condition group; trials require a matching norm-epoch event (`unit_trial_idx` on rasters).

### Outputs

Written under `cfg.roots.project_version` (default `Y:\Projects\<project>\<version>/`):

| Stage | Folder (`cfg.roots.*`) | Main files |
|-------|------------------------|------------|
| 1 | `processed_trials` (`.../behavior/`) | `<monkey>_<YYYYMMDD>_Block-<NNN>.mat`, `unit_info.mat`, `prepare_blocks_report.txt` |
| 2 | `raster` (`.../unit_rasters/`) | `<Neuron_ID>_raster.mat` |
| 3 | `statistics` (`.../statistics/`) | `unit_statistics.mat`, `unit_statistics.xlsx` |
| 4 | `psth` (`.../unit_psth/`) | `<Neuron_ID>_psth.png`, `<Neuron_ID>_psth.mat` |
| 5 | `population_psth` (`.../population_psth/`) | `population_psth.png` or `population_psth_<comparison>_<label>_<group>.png` |

`prepare_blocks_report.txt` lines: `ephys_block - behavior_file - run=N - messages` (sync reports, missing files, empty trials, etc.).

---

## Configuration

`epp_load_cfg(project, version)` builds `cfg` in this order:

| Step | File | Required |
|------|------|----------|
| 1 | `ephys-pipe/epp_general_settings.m` | yes |
| 2 | `settings/<project>/general_project_settings.m` | warned if missing |
| 3 | `settings/<project>/<version>.m` | warned if missing |

Each script is `run()` in the MATLAB workspace and assigns fields to `cfg` (override only what you need). `epp_load_cfg` creates any missing output root folders.

### `cfg.roots`

| Field | Default role |
|-------|----------------|
| `settings` | `settings/<project>/` |
| `sorting_tables` | UltraSort Excel + electrode-depth scripts |
| `ephys_tanks` | TDT tanks + spike `.mat` files |
| `behavior` | MonkeyPsych `.mat` files |
| `project_version` | `Y:\Projects\<project>\<version>/` |
| `processed_trials` | `.../behavior/` |
| `raster` | `.../unit_rasters/` |
| `psth` | `.../unit_psth/` |
| `population_psth` | `.../population_psth/` |
| `statistics` | `.../statistics/` |

`cfg.unit_info_file` is the `unit_info.mat` path (default `.../behavior/unit_info.mat`), not a folder root. `cfg.sorting_sheet` (default `automatic_sorting`) is the UltraSort sheet. `cfg.spike_threshold` (default `negthr`) is the token in `dataspikes_rbFFF_chCCC_<threshold>.mat`.

### Analysis parameters (typical project overrides)

- `cfg.monkeys` — e.g. `{'TDTbrain'}`
- `cfg.datasets` — numeric filter on sorting-table **`Dataset`** column
- `cfg.WINDOWS` — struct array: `name`, `align_state`, `t_start_s`, `t_end_s`
- `cfg.CONDITIONS` — PSTH / raster grouping by behavioral trial fields (see below)
- `cfg.raster_bin_size_s` — raster bin width (default 1 ms)
- `cfg.psth.bin_size_s`, `cfg.psth.smoothing_kernel`, `cfg.psth.smoothing_width_s`
- `cfg.EPOCHS` — cell table in settings (`name | state | start | end`); struct array after `epp_load_cfg`
- `cfg.statistics.within_epoch` / `cfg.statistics.across_epochs` — comparison cell tables (see stage 3)
- `cfg.statistics.within_epoch_test` / `cfg.statistics.across_epochs_test` — default tests per table

### Condition parameters (`cfg.CONDITIONS`)

Used in stage 4 (`epp_plot_psth`). Each aligned event carries the behavioral `trial` struct active at align time (from stage 2). Conditions select which events go into each PSTH curve and raster stripe color.

**Struct fields per condition:**

| Field | Meaning |
|-------|---------|
| `name` | Label in legend and saved `psth_data` |
| `color` | RGB line / raster-dot color (`0–1` or `0–255`) |
| `parameters` | Struct of trial-field filters (see matching rules below) |

**Example** (left vs right target, from `general_project_settings.m`):

```matlab
cfg.CONDITIONS = struct( ...
    'name', {'Left', 'Right'}, ...
    'color', {[200 55 12], [100 55 22]}, ...
    'parameters', num2cell(struct('choice', {0, 0}, 'hemifield', {-1, 1})));
```

Here `Left` keeps events whose trial has `choice == 0` **and** `hemifield == -1`; `Right` uses `choice == 0` **and** `hemifield == 1`.

#### Matching rules

For each condition, `epp_plot_psth` builds a boolean mask over aligned events:

1. **Field names** in `parameters` must match fields on the behavioral `trial` struct (e.g. `choice`, `hemifield`, `target`, `correct`, … — whatever MonkeyPsych wrote into `trial`).
2. **Within one field** — the value in settings is a scalar or vector. An event matches if its trial value is **any** of the listed values (`ismember`).  
   Example: `'choice', [0 1]` pools correct and error trials into one condition.
3. **Across fields** — all listed fields must match (**AND**).  
   Example: `'choice', 0, 'hemifield', [-1 1]` → `choice == 0` and hemifield is either −1 or +1.
4. **No fixed schema** — add or omit fields freely; only the fields you list are checked. Omitted trial variables are not filtered on.

So conditions are flexible: you define arbitrary trial-field combinations, and each field accepts one or many allowed values without writing separate code paths.

#### Overlap between conditions

- **PSTH curves** — masks are computed independently. The same event can contribute to **multiple** conditions if it satisfies more than one definition (overlap is allowed).
- **Raster panel** — each event is colored by the **first** condition in `cfg.CONDITIONS` order that matches; events matching none are drawn in gray.

`n_trials` saved per condition is the number of events passing that condition’s mask (after overlap, counts need not sum to total events).

---

## Main functions

| Function | Role |
|----------|------|
| `epp_update_sorting_table` | Preprocessing: regenerate `automatic_sorting` from spikes + electrode depths |
| `epp_initiation` | Run all five pipeline stages |
| `epp_load_cfg` | Build `cfg` from settings hierarchy |
| `epp_prepare_blocks` | Stage 1: sync behavior ↔ ephys, save blocks |
| `epp_build_rasters` | Stage 2: rasters plus per-event epoch firing rates |
| `epp_load_unit_combined` | Align one unit's spikes to its blocks (stage 2) |
| `epp_compute_statistics` | Stage 3: per-unit tests on saved epoch rates (raw `p`, no labels) |
| `epp_finalize_epoch_statistics` | Batch: `direction_label` and future MC / combined stats |
| `epp_save_unit_statistics` | Write `unit_statistics.mat` / `.xlsx` after finalize |
| `epp_enrich_trials_for_unit` | Flip lateral trials by `Hemisphere` (called from the unit loader) |
| `epp_plot_psth` | Stage 4: condition-split PSTHs |
| `epp_plot_population_psth` | Stage 5: population PSTH across units |
| `epp_synchronization` | Align one behavioral run to one ephys block |
| `MP_add_saccades_and_reaches` | Enrich trials with movement timing and targets |
| `epp_sorting_table_to_units` | Parse `automatic_sorting` into unit structs |
