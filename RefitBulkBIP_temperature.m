%% REFITBULKBIP_TEMPERATURE  Bulk C1-nC8 BIP refitted to the measured bulk Pdew at each T
%
% The frozen jL3 model keeps one C1-nC8 BIP (fitted at 20 degC). At 60 degC its bulk
% dew point is 62 psi (1.5 %) below the measured value, and the confined dew point
% inherits that error. This script refits ONLY the bulk C1-nC8 BIP at each temperature
% so the bulk dew point matches the measurement (Doryani Table 4.9, sheet Mix_Props_T),
% keeps every confinement parameter frozen (k, p, lambda, TIP), and re-evaluates:
%   - confined dew point and shift (still a blind prediction at 40 and 60 degC),
%   - bulk and confined maximum liquid dropout (bulk vs measured MLDO),
%   - GEM EOS sets at each temperature (EF2 54 nm first, bulk last).
% Two BIP options are reported:
%   "pointwise" : exact fit at each temperature (used for the GEM export)
%   "linear"    : least-squares line k(T) = a + b (T - 293.15) through the pointwise
%                 values, as a smooth alternative; its bulk Pdew misfit is reported.
% Needs the local workbook (config/ is not in the repo).

clear; clc;
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(fullfile(scriptDir, "src"));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated psia.xlsx");
cfg.preset      = "jL3";
cfg.sheet       = "Mix_Props_T";
cfg.poreRadius  = containers.Map({'EF2', 'B1'}, {54e-9, 11.25e-9});
cfg.bipBracket  = [0.0, 0.06];            % search interval for the C1-nC8 BIP
cfg.PminFrac    = 0.10;
cfg.gemVc       = struct('C1', 0.0986, 'nC8', 0.492);
cfg.cceP_psi    = (6500:-25:1000).';
cfg.dir         = fullfile(scriptDir, "results", "bip_refit_temperature");

psi = entities.DewPointDataset.psi2Pa;
if ~isfile(cfg.mixtureFile)
    error('bipT:NoWorkbook', 'Workbook not found (config/ is local only): %s', cfg.mixtureFile);
end
if ~isfolder(cfg.dir), mkdir(cfg.dir); end
dpT = entities.DewPointDataset.loadFromWorkbook(cfg.mixtureFile, 'Sheet', cfg.sheet, 'PressureBasis', "absolute");
mt  = readtable(cfg.mixtureFile, 'Sheet', cfg.sheet, 'VariableNamingRule', 'preserve');

tip    = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
runner = solvers.DewPointRunner(cfg.mixtureFile, cfg.poreRadius, 'maxShift_psi', Inf);
runner.setFWI(tip.k, tip.p, tip.lambda);
fprintf('%s\n\n', tip.summary());

c0  = dpT.getCase(1);
fl0 = runner.engine(c0.Mixture, c0.Rock).eos.Fluid;
names = fl0.ComponentNames;
iC1 = find(contains(names, "C1"), 1);  iC8 = find(contains(names, "C8"), 1);
k20 = fl0.BIPMatrix(iC1, iC8);
fprintf('Components %s / %s, workbook BIP %.10f\n\n', names(iC1), names(iC8), k20);

%% 1. Pointwise refit ----------------------------------------------------------------
n = dpT.NumCases;
kFit = nan(n, 1);  Tk = dpT.T(:);
for i = 1:n
    c = dpT.getCase(i);
    f = @(k) bulkPdew(runner, c, names(iC1), names(iC8), k) / psi - dpT.BulkPdew_psi(i);
    kFit(i) = fzero(f, cfg.bipBracket, optimset('TolX', 1e-10));
    fprintf('%4.0f C: BIP %.10f (workbook %.10f), measured bulk %.1f psia\n', ...
            c.T - 273.15, kFit(i), k20, dpT.BulkPdew_psi(i));
end
pl = polyfit(Tk - 293.15, kFit, 1);
kLin = polyval(pl, Tk - 293.15);
fprintf('\nLinear k(T) = %.6e + %.6e (T - 293.15)\n\n', pl(2), pl(1));

%% 2. Re-evaluate with each option -------------------------------------------------------
rows = {};
for opt = ["pointwise", "linear"]
    kUse = kFit;  if opt == "linear", kUse = kLin; end
    for i = 1:n
        c = dpT.getCase(i);  r = cfg.poreRadius(char(c.Rock));
        runner.setBIP(names(iC1), names(iC8), kUse(i));
        eng = runner.engine(c.Mixture, c.Rock);
        K   = tip.matrix(eng.eos.Fluid, c.Rock, c.T);
        res = runner.solve(c, "FWIOnly", K, 'r', r);
        [mB, pB, mC, pC] = deal(NaN);
        if res.ok
            pvt = solvers.PVTExperiments(solvers.PTFlash(eng.eos));
            Pb  = res.PdewBulkModel;
            cB  = pvt.cce(c.T, c.z, Inf, Pb, solvers.PVTExperiments.pressureGrid(Pb, cfg.PminFrac * Pb, 40));
            cC  = pvt.cce(c.T, c.z, r, res.P, solvers.PVTExperiments.pressureGrid(res.P, cfg.PminFrac * res.P, 40));
            [mB, pB] = solvers.PVTExperiments.mldo(cB);
            [mC, pC] = solvers.PVTExperiments.mldo(cC);
        end
        Pc = res.P / psi;  Pbm = res.PdewBulkModel / psi;
        lo = dpT.ConfLower_psi(i);  up = dpT.ConfUpper_psi(i);  be = dpT.BulkPdew_psi(i);
        rows(end+1, :) = {opt, c.T - 273.15, kUse(i), be, Pbm, Pbm - be, lo, up, Pc, ...
            Pc >= lo && Pc <= up, 100 * (Pc / (0.5 * (lo + up)) - 1), Pc - Pbm, lo - be, up - be, ...
            mt.MLDO_pct(i), mB, pB, mC, pC, string(res.reason)}; %#ok<AGROW>
        fprintf(['%-9s %4.0f C: BIP %.5f | bulk %7.1f (exp %6.1f) | conf %7.1f (exp %6.1f-%6.1f) ' ...
                 '| shift %+6.1f (exp %+4.0f to %+4.0f) | MLDO bulk %4.1f (exp %2.0f) conf %4.1f\n'], ...
                opt, c.T - 273.15, kUse(i), Pbm, be, Pc, lo, up, Pc - Pbm, lo - be, up - be, mB, mt.MLDO_pct(i), mC);
    end
end
R = cell2table(rows, 'VariableNames', {'Option', 'T_C', 'BIP_C1_C8', 'Bulk_exp_psi', 'Bulk_model_psi', ...
    'Bulk_err_psi', 'Conf_exp_lo_psi', 'Conf_exp_up_psi', 'Conf_model_psi', 'Conf_in_range', ...
    'Conf_err_vs_mid_pct', 'Shift_model_psi', 'Shift_exp_lo_psi', 'Shift_exp_up_psi', ...
    'MLDO_exp_bulk_pct', 'MLDO_model_bulk_pct', 'P_MLDO_bulk_psi', 'MLDO_model_conf_pct', ...
    'P_MLDO_conf_psi', 'Reason'});
disp(R);
writetable(R, fullfile(cfg.dir, "bip_refit_temperature.csv"));

%% 3. GEM export with the pointwise BIPs (EF2 54 nm first, bulk last) --------------------------
for i = 1:n
    c = dpT.getCase(i);  T = c.T;  TC = round(T - 273.15);
    runner.setBIP(names(iC1), names(iC8), kFit(i));
    grp = thermo.EquivalentPR.empty(1, 0);
    for s = struct('tag', {"EF2_54", "bulk"}, 'r', {54e-9, Inf})
        eng = runner.engine(c.Mixture, c.Rock);
        eos = eng.eos;
        tip.applyTo(eos);
        eos.kijc = tip.matrix(eos.Fluid, c.Rock, T);
        grp(end+1) = thermo.EquivalentPR.fromEOS(eos, T, s.r, sprintf("%s-%dC-bipT", s.tag, TC)); %#ok<SAGROW>

        % CCE on the export grid, for the GEM no-flow check
        stab = solvers.PhaseStability(eos);
        sat  = solvers.SaturationSolver(eos, 'Stability', stab);
        pt   = solvers.PTFlash(eos, 'Stability', stab);
        d = sat.solve("dew", T, 4300 * psi, c.z, s.r);
        P = cfg.cceP_psi(cfg.cceP_psi < d.P / psi);  SL = nan(numel(P), 1);  Kq = d.K;
        for q = 1:numel(P)
            f = pt.solve(P(q) * psi, T, c.z, s.r, 'K_seed', Kq);
            if f.converged
                if f.phases == 2, SL(q) = f.SL; Kq = f.K; else, SL(q) = 0; end
            end
        end
        writetable(table(P, SL, 'VariableNames', {'P_psia', 'SL'}), ...
                   fullfile(cfg.dir, sprintf("cce_%s_%dC_bipT.csv", s.tag, TC)));
        fprintf('GEM set %-7s %2d C: Pdew %.2f psia\n', s.tag, TC, d.P / psi);
    end
    thermo.EquivalentPR.writeGEM(grp, fullfile(cfg.dir, sprintf("C1-nC8_GEM_EOS_%dC_bipT.inc", TC)), ...
                                 'VcOverride', cfg.gemVc);
    for k = 1:numel(grp), grp(k).writeTable(fullfile(cfg.dir, grp(k).Label + ".csv")); end
end
runner.clearBIP();
fprintf('\nWritten: %s\n', cfg.dir);

%% ---------------------------------------------------------------------------------------
function P = bulkPdew(runner, c, a, b, k)
    runner.setBIP(a, b, k);
    [P, ~, ok] = runner.bulk(c);
    if ~ok, P = NaN; end
end
