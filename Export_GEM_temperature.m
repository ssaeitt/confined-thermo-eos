%% EXPORT_GEM_TEMPERATURE  GEM EOS sets for C1-nC8 at 20, 40 and 60 degC
%
% The equivalent PR parameters (OMEGA, BIN) are exact only at the temperature they
% are built for, so a GEM run at 40 or 60 degC needs its own EOS block. This script
% writes one GEM include file per temperature with two sets, EF2 at the nominal
% radius first and bulk (r_p = Inf) last, as in the validated Fractured Well decks.
% It also reports the MATLAB dew points and a CCE at each temperature, which are the
% reference for the GEM no-flow check at 40 and 60 degC.
%
% Nothing is fitted here. Needs the local workbook (config/ is not in the repo).

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(fullfile(scriptDir, "src"));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated psia.xlsx");
cfg.preset  = "jL3";
cfg.T_C     = [20, 40, 60];                % Doryani Table 4.9 temperatures
cfg.z       = [0.923; 0.077];              % F7, C1-nC8
cfg.Pguess_psi = 4300;
cfg.gemVc   = struct('C1', 0.0986, 'nC8', 0.492);   % as in the validated decks
cfg.cceP_psi = (6500:-25:1000).';
cfg.dir     = fullfile(scriptDir, "results", "gem_temperature");
sets = struct('tag', {"EF2_54", "bulk"}, 'Rock', {"EF2", "EF2"}, 'r', {54e-9, Inf});

psi = entities.DewPointDataset.psi2Pa;
if ~isfile(cfg.mixtureFile)
    error('gemT:NoWorkbook', 'Workbook not found (config/ is local only): %s', cfg.mixtureFile);
end
if ~isfolder(cfg.dir), mkdir(cfg.dir); end

runner = solvers.DewPointRunner(cfg.mixtureFile, containers.Map({'EF2', 'B1'}, {54e-9, 11.25e-9}));
tip = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
runner.setFWI(tip.k, tip.p, tip.lambda);

dew = table('Size', [0 5], 'VariableTypes', {'double', 'string', 'double', 'double', 'string'}, ...
            'VariableNames', {'T_C', 'set', 'Pdew_psia', 'MLDO_SL', 'route'});
for TC = cfg.T_C
    T = TC + 273.15;
    grp = thermo.EquivalentPR.empty(1, 0);
    for s = sets
        eng = runner.engine("C1-nC8", s.Rock);
        eos = eng.eos;
        tip.applyTo(eos);
        eos.kijc = tip.matrix(eos.Fluid, s.Rock, T);
        stab = solvers.PhaseStability(eos);
        sat  = solvers.SaturationSolver(eos, 'Stability', stab);
        pt   = solvers.PTFlash(eos, 'Stability', stab);

        d = sat.solve("dew", T, cfg.Pguess_psi * psi, cfg.z, s.r);
        if ~d.converged, warning('gemT:Dew', '%g C %s: dew point not converged (%s)', TC, s.tag, d.reason); end

        % CCE below the dew point (liquid volume fraction of the cell)
        P = cfg.cceP_psi(cfg.cceP_psi < d.P / psi);
        SL = nan(numel(P), 1);  K = d.K;
        for i = 1:numel(P)
            f = pt.solve(P(i) * psi, T, cfg.z, s.r, 'K_seed', K);
            if f.converged
                if f.phases == 2, SL(i) = f.SL; K = f.K; else, SL(i) = 0; end
            end
        end
        writetable(table(P, SL, 'VariableNames', {'P_psia', 'SL'}), ...
                   fullfile(cfg.dir, sprintf("cce_%s_%dC.csv", s.tag, TC)));
        dew(end+1, :) = {TC, s.tag, d.P / psi, max(SL), string(d.route)}; %#ok<SAGROW>
        fprintf('%2d C  %-7s Pdew = %8.2f psia   max SL = %.4f\n', TC, s.tag, d.P / psi, max(SL));

        grp(end+1) = thermo.EquivalentPR.fromEOS(eos, T, s.r, sprintf("%s-%dC", s.tag, TC)); %#ok<SAGROW>
    end
    thermo.EquivalentPR.writeGEM(grp, fullfile(cfg.dir, sprintf("C1-nC8_GEM_EOS_%dC.inc", TC)), ...
                                 'VcOverride', cfg.gemVc);
    for k = 1:numel(grp)
        grp(k).writeTable(fullfile(cfg.dir, grp(k).Label + ".csv"));
    end
end
writetable(dew, fullfile(cfg.dir, "dewpoints.csv"));
fprintf('\nWritten: %s\n', cfg.dir);
