%RUN_ALL One-touch full reproduction: tests -> offline -> experiments E1..E7.
% Usage:  "$MATLAB_BIN" -batch "cd matlab; run_all"
% All figures land in paper/figures, tables in paper/tables, raw logs in results/.

t_all = tic;
setup_paths();
cfg = default_config();

fprintf('=== [1/3] Unit tests ===\n');
res = runtests(fullfile(fileparts(mfilename('fullpath')), 'tests'));
% allow filtered tests (e.g. the MPT3 cross-check skipped when MPT3 is absent)
assert(all([res.Passed] | [res.Incomplete]), 'run_all: unit tests failed, aborting.');
fprintf('  unit tests: %d passed, %d filtered\n', sum([res.Passed]), sum([res.Incomplete]));

fprintf('=== [2/3] Offline computations ===\n');
offline_all(cfg);   % tubes, terminal sets, constants table

fprintf('=== [3/3] Experiments E1..E7 ===\n');
E1_feasibility_stress(cfg);
E2_imperfection_ablation(cfg);
E3_learning_on_off(cfg);
E4_suboptimality_vs_sweeps(cfg);
E5_quantization_sweep(cfg);
E6_bit_budget(cfg);
E7_baseline_table(cfg);
make_static_figures(cfg);   % F1 schematic, F3 trajectory-with-tube

fprintf('run_all completed in %.1f minutes.\n', toc(t_all)/60);
