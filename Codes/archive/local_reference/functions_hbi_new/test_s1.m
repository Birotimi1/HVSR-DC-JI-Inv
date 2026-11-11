clear; clc; close all;
fprintf('\nTesting S1: Synthetic Data Generator\n\n');

fprintf('Test 1: Thin sediment, independent noise\n');
[syn_data_thin, true_thin] = s1_generate_synthetic_data('thin_sed', 'independent');
fprintf('\nTest 1 PASSED\n\n');

fprintf('Test 2: Moderate sediment, correlated noise\n');
[syn_data_mod, true_mod] = s1_generate_synthetic_data('moderate_sed', 'correlated');
fprintf('\nTest 2 PASSED\n\n');

fprintf('Test 3: Thick sediment, correlated + outliers\n');
[syn_data_thick, true_thick] = s1_generate_synthetic_data('thick_sed', 'correlated_outliers');
fprintf('\nTest 3 PASSED\n\n');

fprintf('All S1 tests passed.\n');
