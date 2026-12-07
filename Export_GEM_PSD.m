%% EXPORT_GEM_PSD  GEM EOS sets for C1-nC8 on EF2 over a ladder of pore radii
%
% Starting files for the pore-size-distribution case (Chapter 5, item 3). The matrix
% will be split into regions, each carrying the EOS set of its pore radius, weighted by
% the EF2 pore-size distribution. The bins are not fixed yet, so this script exports a
% ladder of radii wide enough for any binning (5-150 nm) and the bulk set. The deck is
% assembled from the per-radius files afterwards.
%
% For every radius it writes
%   results/gem_psd/C1-nC8_GEM_EOS_r<r>nm.inc   two sets: EF2 at r first, bulk last
%   results/gem_psd/EF2_r<r>nm-20C.csv          the equivalent PR parameters
%   results/gem_psd/cce_EF2_r<r>nm_20C.csv      CCE liquid fraction (MATLAB reference)
% and once
%   results/gem_psd/C1-nC8_GEM_EOS_all.inc      every converged radius, bulk last
%   results/gem_psd/dewpoints.csv               Pdew, shift and max SL against radius
%
% Nothing is fitted: jL3 as calibrated (k, p, lambda and the TIP correlation frozen),
% 20 degC, F7 composition. Radii below 7.9 nm lie outside the calibrated range.
% Needs the local workbook (config/ is not in the repo).

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(fullfile(scriptDir, "src"));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated psia.xlsx");
cfg.preset  = "jL3";
cfg.rock    = "EF2";
cfg.T_C     = 20;
cfg.z       = [0.923; 0.077];                       % F7, C1-nC8
cfg.r_nm    = [5 7.9 10 12.5 15 17.5 20 25 30 38 45 49 54 75 100 150];
cfg.Pguess_psi = 4300;
cfg.gemVc   = struct('C1', 0.0986, 'nC8', 0.492);   % as in the validated decks
cfg.cceP_psi = (6500:-25:1000).';
cfg.dir     = fullfile(scriptDir, "results", "gem_psd");

psi = entities.DewPointDataset.psi2Pa;
if ~isfile(cfg.mixtureFile)
    error('gemPSD:NoWorkbook', 'Workbook not found (config/ is local only): %s', cfg.mixtureFile);
end
if ~isfolder(cfg.dir), mkdir(cfg.dir); end

runner = solvers.DewPointRunner(cfg.mixtureFile, containers.Map({'EF2', 'B1'}, {54e-9, 11.25e-9}));
tip = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
runner.setFWI(tip.k, tip.p, tip.lambda);
T = cfg.T_C + 273.15;

eng = runner.engine("C1-nC8", cfg.rock);
eos = eng.eos;
tip.applyTo(eos);
eos.kijc = tip.matrix(eos.Fluid, cfg.rock, T);
stab = solvers.PhaseStability(eos);
sat  = solvers.SaturationSolver(eos, 'Stability', stab);
pt   = solvers.PTFlash(eos, 'Stability', stab);

% bulk first: it is the reference for every shift and the last set of every file
[bulkSet, bulkRow] = oneSet(Inf, "bulk", cfg, eos, sat, pt, T, psi, cfg.Pguess_psi);
fprintf('bulk          Pdew = %8.2f psia   max SL = %.4f\n', bulkRow.Pdew_psia, bulkRow.maxSL);

dew = struct2table(bulkRow);
allSets = thermo.EquivalentPR.empty(1, 0);
Pg = bulkRow.Pdew_psia + 150;                       % confined dew points lie above bulk
for r = sort(cfg.r_nm, 'descend')                    % large to small: each seeds the next
    tag = sprintf("EF2_r%gnm", r);
    try
        [s, row] = oneSet(r * 1e-9, tag, cfg, eos, sat, pt, T, psi, Pg);
    catch err
        warning('gemPSD:Radius', 'r = %g nm skipped: %s', r, err.message);
        continue
    end
    row.shift_psi = row.Pdew_psia - bulkRow.Pdew_psia;
    dew = [dew; struct2table(row)]; %#ok<AGROW>
    fprintf('r = %6.2f nm  Pdew = %8.2f psia   shift = %+7.2f psi   max SL = %.4f\n', ...
            r, row.Pdew_psia, row.shift_psi, row.maxSL);
    if row.converged
        Pg = row.Pdew_psia;
        allSets(end+1) = s; %#ok<SAGROW>
        thermo.EquivalentPR.writeGEM([s, bulkSet], ...
            fullfile(cfg.dir, sprintf("C1-nC8_GEM_EOS_r%gnm.inc", r)), 'VcOverride', cfg.gemVc);
        s.writeTable(fullfile(cfg.dir, s.Label + ".csv"));
    end
end
bulkSet.writeTable(fullfile(cfg.dir, bulkSet.Label + ".csv"));
thermo.EquivalentPR.writeGEM([allSets, bulkSet], fullfile(cfg.dir, "C1-nC8_GEM_EOS_all.inc"), ...
                             'VcOverride', cfg.gemVc);
writetable(dew, fullfile(cfg.dir, "dewpoints.csv"));
fprintf('\n%d of %d radii exported. Written: %s\n', numel(allSets), numel(cfg.r_nm), cfg.dir);

function [s, row] = oneSet(r, tag, cfg, eos, sat, pt, T, psi, PguessPsi)
    d = sat.solve("dew", T, PguessPsi * psi, cfg.z, r);
    if ~d.converged
        warning('gemPSD:Dew', '%s: dew point not converged (%s)', tag, d.reason);
    end
    P = cfg.cceP_psi(cfg.cceP_psi < d.P / psi);
    SL = nan(numel(P), 1);  K = d.K;
    for i = 1:numel(P)
        f = pt.solve(P(i) * psi, T, cfg.z, r, 'K_seed', K);
        if f.converged
            if f.phases == 2, SL(i) = f.SL; K = f.K; else, SL(i) = 0; end
        end
    end
    writetable(table(P, SL, 'VariableNames', {'P_psia', 'SL'}), ...
               fullfile(cfg.dir, sprintf("cce_%s_%dC.csv", tag, cfg.T_C)));
    s = thermo.EquivalentPR.fromEOS(eos, T, r, sprintf("%s-%dC", tag, cfg.T_C));
    rnm = r * 1e9;  if isinf(r), rnm = Inf; end
    row = struct('set', tag, 'r_nm', rnm, 'Pdew_psia', d.P / psi, 'shift_psi', 0, ...
                 'maxSL', max(SL), 'converged', logical(d.converged), 'route', string(d.route));
end
