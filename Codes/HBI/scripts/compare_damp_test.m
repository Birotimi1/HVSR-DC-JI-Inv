% Packaging update (2026-11-11): compare tags in the configured results root.
addpath(fileparts(fileparts(mfilename('fullpath'))));
paths = setup_hbi_paths(false);
base = paths.results_dir;

for sta_cell = {'E02', 'W02', 'E06', 'E31', 'W13'}
    sta = sta_cell{1};
    for ch = 1:10
        f1_path = fullfile(base, sprintf('%s_cyclic_damp/chain%02d/hbi_uncorr_%s_cyclic_damp_chain%02d.mat', sta, ch, sta, ch));
        f2_path = fullfile(base, sprintf('%s_damp_v2/chain%02d/hbi_uncorr_%s_damp_v2_chain%02d.mat', sta, ch, sta, ch));
        if exist(f1_path,'file') && exist(f2_path,'file')
            f1 = load(f1_path); f2 = load(f2_path);
            r1 = f1.results; r2 = f2.results;
            p1 = r1.prior;
            th1 = r1.samples_theta; th2 = r2.samples_theta;
            idx_vs = p1.idx.vs; idx_h = p1.idx.h;
            med_vs1 = median(th1(:,idx_vs)); med_vs2 = median(th2(:,idx_vs));
            med_h1 = median(th1(:,idx_h)); med_h2 = median(th2(:,idx_h));
            z1 = [0 cumsum(med_h1)]; z2 = [0 cumsum(med_h2)];
            fprintf('\n=== %s chain %02d ===\n', sta, ch);
            fprintf('logL cyclic_damp=%.2f damp_v2=%.2f diff=%+.2f\n', r1.best_logL, r2.best_logL, r2.best_logL-r1.best_logL);
            for il = 1:length(med_vs1)
                fprintf('L%d z=%.2f/%.2f Vs=%.4f/%.4f diff=%+.4f\n', il, z1(il), z2(il), med_vs1(il), med_vs2(il), med_vs2(il)-med_vs1(il));
            end
            fprintf('Sigma cyclic_damp: '); fprintf('%.2f ', median(r1.samples_sigma)); fprintf('\n');
            fprintf('Sigma damp_v2:   '); fprintf('%.2f ', median(r2.samples_sigma)); fprintf('\n');
            break
        end
    end
end
