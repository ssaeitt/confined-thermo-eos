%% EXPORT_GEM_C1NC4NC8  jL3 applied to the Sanaei et al. (2014) fluid, C1/nC4/nC8 80/10/10
%
% Starting files for the multicomponent case (Chapter 5, item 4). The point is the
% integration argument: nothing about this fluid is fitted. The pure-component
% parameters come from the workbook, the pair TIPs come from the frozen rock-offset
% correlation (descriptor inv_wbar, omega only), and k, p, lambda stay as calibrated.
%
% Two temperatures: 20 degC (inside the validated 20-60 degC range) and 180 degF
% = 82.22 degC (Sanaei's reservoir temperature, an extrapolation). Radii: bulk and
% Sanaei's region midpoints on EF2 (54, 35, 17.5, 12.5, 7.9 nm).
%
% Before running, the workbook needs:
%   Comp_Props : a row for nC4 with every column the other rows have (Tc, Pc, omega,
%                Mw, Vc, parachor, Zrackett, SE, LJ_Size, LJ_Energy), from the same
%                sources as the other alkanes;
%   BIP        : nC4 in the row and column labels (C1-nC4, nC4-nC8 values). The script
%                prints the BIPs it uses; set cfg.bip below to override them.
%
% Writes, per temperature, results/gem_c1nc4nc8/C1-nC4-nC8_GEM_EOS_<T>C.inc (EF2 sets
% from 54 nm down, bulk last), the CCE of each set, saturation.csv and tips.csv.
% Saturation type is checked: a bubble-point fluid is reported as such and written
% with PHASEID DEN instead of GAS.

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(fullfile(scriptDir, "src"));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated psia.xlsx");
cfg.preset  = "jL3";
cfg.rock    = "EF2";
cfg.mix     = "C1-nC4-nC8";
cfg.z       = [0.80; 0.10; 0.10];                    % Sanaei et al. (2014), Table 2
cfg.T_C     = [20, (180 - 32) / 1.8];
cfg.r_nm    = [54 35 17.5 12.5 7.9];
cfg.Pguess_psi = [4500, 3600];                       % per temperature (Sanaei: Pdew 3600 psia at 180 F)
cfg.bip     = struct('pair', {}, 'value', {});       % e.g. struct('pair', {"C1|nC4"}, 'value', {0.0})
cfg.gemVc   = struct('C1', 0.0986, 'nC8', 0.492);
cfg.cceP_psi = (7000:-25:500).';
cfg.dir     = fullfile(scriptDir, "results", "gem_c1nc4nc8");

psi = entities.DewPointDataset.psi2Pa;
if ~isfile(cfg.mixtureFile)
    error('gem4:NoWorkbook', 'Workbook not found (config/ is local only): %s', cfg.mixtureFile);
end
if ~isfolder(cfg.dir), mkdir(cfg.dir); end

runner = solvers.DewPointRunner(cfg.mixtureFile, containers.Map({'EF2', 'B1'}, {54e-9, 11.25e-9}));
for b = cfg.bip
    ab = split(b.pair, "|");
    runner.setBIP(ab(1), ab(2), b.value);
end
tip = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
runner.setFWI(tip.k, tip.p, tip.lambda);

try
    eng = runner.engine(cfg.mix, cfg.rock);
catch err
    error('gem4:Workbook', ['Could not build %s from the workbook (%s). Add nC4 to Comp_Props ' ...
          'and to the BIP sheet, then run again.'], cfg.mix, err.message);
end
eos = eng.eos;
tip.applyTo(eos);
fl = eos.Fluid;
fprintf('Components: %s\n', strjoin(fl.ComponentNames, ', '));
disp('Bulk BIP matrix used:'); disp(fl.BIPMatrix);

% descriptor range: the correlation was fitted on C1-nC5, C1-nC8, C1-nC10 (EF2) and C1-nC8 (B1)
w = fl.omega(:);
wbar = 0.5 * (w + w.');
fprintf('Pair wbar of this fluid: C1-nC4 %.3f, C1-nC8 %.3f, nC4-nC8 %.3f (calibrated groups span about 0.13-0.25)\n', ...
        wbar(1, 2), wbar(1, 3), wbar(2, 3));

satRows = table('Size', [0 7], 'VariableTypes', {'double', 'string', 'double', 'string', 'double', 'double', 'logical'}, ...
                'VariableNames', {'T_C', 'set', 'r_nm', 'type', 'Psat_psia', 'maxSL', 'converged'});
tipRows = table('Size', [0 4], 'VariableTypes', {'double', 'double', 'double', 'double'}, ...
                'VariableNames', {'T_C', 'TIP_C1_nC4', 'TIP_C1_nC8', 'TIP_nC4_nC8'});

for it = 1:numel(cfg.T_C)
    TC = cfg.T_C(it);  T = TC + 273.15;
    eos.kijc = tip.matrix(fl, cfg.rock, T);
    K0 = eos.kijc;
    tipRows(end+1, :) = {TC, K0(1, 2), K0(1, 3), K0(2, 3)}; %#ok<SAGROW>
    stab = solvers.PhaseStability(eos);
    sat  = solvers.SaturationSolver(eos, 'Stability', stab);
    pt   = solvers.PTFlash(eos, 'Stability', stab);

    grp = thermo.EquivalentPR.empty(1, 0);
    radii = [cfg.r_nm, Inf];                          % bulk last, as GEM needs it at the separator
    Pg = cfg.Pguess_psi(it);
    kinds = strings(0, 1);
    for r = radii
        rm = r * 1e-9;  tag = sprintf("EF2_r%gnm", r);
        if isinf(r), rm = Inf; tag = "bulk"; end
        [Psat, type, ok, K] = saturation(sat, T, Pg * psi, cfg.z, rm);
        Psat = Psat / psi;
        P = cfg.cceP_psi(cfg.cceP_psi < Psat);
        SL = nan(numel(P), 1);
        for i = 1:numel(P)
            f = pt.solve(P(i) * psi, T, cfg.z, rm, 'K_seed', K);
            if f.converged
                if f.phases == 2, SL(i) = f.SL; K = f.K; else, SL(i) = 0; end
            end
        end
        writetable(table(P, SL, 'VariableNames', {'P_psia', 'SL'}), ...
                   fullfile(cfg.dir, sprintf("cce_%s_%dC.csv", tag, round(TC))));
        satRows(end+1, :) = {TC, tag, r, type, Psat, max(SL), ok}; %#ok<SAGROW>
        fprintf('%5.1f C  %-12s %-6s Psat = %8.2f psia  max SL = %.4f  %s\n', TC, tag, type, Psat, max(SL), ...
                string(ok));
        if ok
            Pg = Psat;
            kinds(end+1) = type; %#ok<SAGROW>
            grp(end+1) = thermo.EquivalentPR.fromEOS(eos, T, rm, sprintf("%s-%dC", tag, round(TC))); %#ok<SAGROW>
            grp(end).writeTable(fullfile(cfg.dir, grp(end).Label + ".csv"));
        end
    end
    phase = "GAS";
    if any(kinds == "bubble"), phase = "DEN"; end
    thermo.EquivalentPR.writeGEM(grp, fullfile(cfg.dir, sprintf("C1-nC4-nC8_GEM_EOS_%dC.inc", round(TC))), ...
                                 'VcOverride', cfg.gemVc, 'PhaseID', phase);
end
writetable(satRows, fullfile(cfg.dir, "saturation.csv"));
writetable(tipRows, fullfile(cfg.dir, "tips.csv"));
fprintf('\nWritten: %s\n', cfg.dir);

function [P, type, ok, K] = saturation(sat, T, Pguess, z, r)
    % dew point first; if it does not converge, the fluid may be a bubble-point fluid
    d = sat.solve("dew", T, Pguess, z, r);
    if d.converged
        P = d.P;  type = "dew";  ok = true;  K = d.K;  return
    end
    b = sat.solve("bubble", T, Pguess, z, r);
    P = b.P;  type = "bubble";  ok = logical(b.converged);  K = b.K;
    if ~ok, type = "none"; end
end
