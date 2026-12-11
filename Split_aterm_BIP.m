%% SPLIT_ATERM_BIP  Equivalent PR of jL3 for C1-nC5, C1-nC8, C1-nC10 on EF2 (54 nm, 20 degC)
% Double check of the Python calculation behind the "why do the two models agree"
% slides. For each binary it prints:
%   - c_i/a_i and Omega_a,i' = Omega_a (1 - c_i/a_i)      (thermo.EquivalentPR)
%   - TIP_ij from the frozen jL3 correlation and BIN'_ij
%   - the model bulk and confined dew points (DewPointRunner, FWI-Only)
% and writes results/aterm_bip_split/equivalent_PR_EF2_54nm.csv.
% Nothing is fitted. Fluids F4, F7 and F5 from the Mix_Props sheet (EF2 rows).

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'src'));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated_psia.xlsx");
cfg.preset      = "jL3";
cfg.rock        = "EF2";
cfg.r           = 54e-9;
cfg.T           = 293.15;
cfg.fluids      = ["F4", "F7", "F5"];
cfg.outDir      = fullfile(scriptDir, "results", "aterm_bip_split");
if ~isfile(cfg.mixtureFile)
    error('split:NoWorkbook', 'Workbook not found (config/ is local only): %s', cfg.mixtureFile);
end
if ~isfolder(cfg.outDir), mkdir(cfg.outDir); end

psi = entities.DewPointDataset.psi2Pa;
tip = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
fprintf('%s\n\n', tip.summary());
runner = solvers.DewPointRunner(cfg.mixtureFile, containers.Map({'EF2', 'B1'}, {cfg.r, 11.25e-9}), ...
                                'maxShift_psi', Inf);
runner.setFWI(tip.k, tip.p, tip.lambda);

ds = entities.DewPointDataset.loadFromWorkbook(cfg.mixtureFile, 'Sheet', "Mix_Props", ...
                                               'PressureBasis', "absolute");
mt = readtable(cfg.mixtureFile, 'Sheet', "Mix_Props", 'VariableNamingRule', 'preserve', 'TextType', 'string');

rows = {};
for f = cfg.fluids
    i = find(mt.Fluid_ID == f & mt.Rock == cfg.rock, 1);
    c = ds.getCase(i);
    eng = runner.engine(c.Mixture, c.Rock);
    eos = eng.eos;
    tip.applyTo(eos);
    K   = tip.matrix(eos.Fluid, c.Rock, c.T);
    eos.kijc = (K + K.') / 2;
    eq  = thermo.EquivalentPR.fromEOS(eos, c.T, cfg.r, f);
    res = runner.solve(c, "FWIOnly", K, 'r', cfg.r);
    fprintf(['%s %-8s c/a = %.4f%% / %.4f%%  Omega'' = %.10f / %.10f  BIP %.6f  TIP %+.6f  BIN'' %.10f\n' ...
             '            bulk %.2f psia  confined %.2f psia  shift %+.1f psi  (measured %.0f-%.0f psia)\n'], ...
            f, c.Mixture, 100*eq.CoverA(1), 100*eq.CoverA(2), eq.OmegaA(1), eq.OmegaA(2), ...
            eos.Fluid.BIPMatrix(1,2), K(1,2), eq.BIP(1,2), res.PdewBulkModel/psi, res.P/psi, res.shift_psi, ...
            ds.ConfLower_psi(i), ds.ConfUpper_psi(i));
    rows(end+1, :) = {f, c.Mixture, eq.CoverA(1), eq.CoverA(2), eq.OmegaA(1), eq.OmegaA(2), ...
        eos.Fluid.BIPMatrix(1,2), K(1,2), eq.BIP(1,2), res.PdewBulkModel/psi, res.P/psi, res.shift_psi, ...
        ds.ConfLower_psi(i), ds.ConfUpper_psi(i)}; %#ok<AGROW>
end
out = cell2table(rows, 'VariableNames', {'Fluid','Mixture','cOverA_1','cOverA_2','OmegaA_1','OmegaA_2', ...
    'BIP_bulk','TIP','BIN_equiv','Pdew_bulk_psia','Pdew_conf_psia','shift_psi','meas_lo_psia','meas_hi_psia'});
writetable(out, fullfile(cfg.outDir, "equivalent_PR_EF2_54nm.csv"));
fprintf('\nWritten %s\n', fullfile(cfg.outDir, "equivalent_PR_EF2_54nm.csv"));
