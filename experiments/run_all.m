%RUN_ALL  Execute the full CSRCR2026-13 open-source experiment suite.
%   Run from the repository root:  run('experiments/run_all.m')

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
setup_mole();

t0 = tic;
run(fullfile(root, 'experiments', 'exp1_paper_mms.m'));
fprintf('\n');
run(fullfile(root, 'experiments', 'exp2_physics_plates.m'));
fprintf('\n');
run(fullfile(root, 'experiments', 'exp3_stress_tests.m'));
fprintf('\nAll experiments completed in %.1f seconds.\n', toc(t0));
