function Export_GEM_PSD_refit(detectFrac)
%% EXPORT_GEM_PSD_REFIT  PSD-consistent EF2 rock offset, then the GEM ladder (item 3, case B)
%
% Export_GEM_PSD_refit()      detection fraction 0.05, writes results/gem_psd_refit/
% Export_GEM_PSD_refit(0.02)  writes results/gem_psd_refit_f02/  (and 0.10 -> _f10)
% Each call is independent, so two MATLAB sessions can run two fractions at once.
%
% jL3 fits the EF2 rock offset alpha_EF2 with the whole core at one radius, 54 nm.
% Split into its pore-size distribution (Nazari Moghadam: normal, mean 54 nm, sd 21 nm),
% the same alpha puts the small pores far above the measured confined dew point. Case B
% keeps every jL3 parameter (k, p, lambda, alpha_B1, slope B) and refits alpha_EF2 alone,
% for this case only, so that the distribution reproduces the measurement under one rule:
%
%   the core shows liquid once the pores holding the smallest cfg.detectFrac of the pore
%   volume hold liquid, i.e. Pdew(r_detect) = measured confined Pdew of F7 on EF2.
%
% Changing alpha by d multiplies every EF2 TIP by exp(d) (TIP = -exp(alpha + B x)), so
% the refit scales tip.matrix by a factor f = exp(d) found with fzero. The fit is done to
% the lower end, middle and upper end of the measured range; the middle one is exported.
%
% Writes results/gem_psd_refit/ : refit.csv, dewpoints.csv, one include per radius
% ([r, bulk]), C1-nC8_GEM_EOS_all.inc and the CCEs, as Export_GEM_PSD.m.

if nargin < 1 || isempty(detectFrac), detectFrac = 0.05; end
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end
addpath(fullfile(scriptDir, "src"));

cfg.mixtureFile = fullfile(scriptDir, "config", "MixtureData - Recalibrated psia.xlsx");
cfg.preset  = "jL3";
cfg.rock    = "EF2";
cfg.T_C     = 20;
cfg.z       = [0.923; 0.077];
cfg.psd     = struct('mu_nm', 54, 'sd_nm', 21);          % Nazari Moghadam, Table 3.3
cfg.detectFrac = detectFrac;
cfg.Pmeas_psia = [4196, 4208, 4220];                     % F7 on EF2, 500 psi net stress (lo, mid, hi)
cfg.r_nm    = [10 12.5 15 17.5 20 25 30 38 45 49 54 75 100 150];
cfg.gemVc   = struct('C1', 0.0986, 'nC8', 0.492);
cfg.cceP_psi = (6500:-25:1000).';
cfg.dir     = fullfile(scriptDir, "results", "gem_psd_refit");
if abs(cfg.detectFrac - 0.05) > 1e-12
    cfg.dir = cfg.dir + sprintf("_f%02d", round(100 * cfg.detectFrac));
end

psi = entities.DewPointDataset.psi2Pa;
if ~isfile(cfg.mixtureFile), error('psdB:NoWorkbook', 'Workbook not found: %s', cfg.mixtureFile); end
if ~isfolder(cfg.dir), mkdir(cfg.dir); end

% radius below which cfg.detectFrac of the pore volume lies (normal truncated at r > 0)
m = cfg.psd.mu_nm;  s = cfg.psd.sd_nm;
Phi = @(x) 0.5 * erfc(-(x - m) / (s * sqrt(2)));
cdfT = @(r) (Phi(r) - Phi(0)) / (1 - Phi(0));
r_det = fzero(@(r) cdfT(r) - cfg.detectFrac, [1, m]);
fprintf('Detection radius (%.0f%% of pore volume below it): %.2f nm\n', 100 * cfg.detectFrac, r_det);

runner = solvers.DewPointRunner(cfg.mixtureFile, containers.Map({'EF2', 'B1'}, {54e-9, 11.25e-9}));
tip = thermo.RockOffsetTIP.frozen(cfg.preset, cfg.mixtureFile);
runner.setFWI(tip.k, tip.p, tip.lambda);
T = cfg.T_C + 273.15;
eng = runner.engine("C1-nC8", cfg.rock);
eos = eng.eos;
tip.applyTo(eos);
K0 = tip.matrix(eos.Fluid, cfg.rock, T);
stab = solvers.PhaseStability(eos);
sat  = solvers.SaturationSolver(eos, 'Stability', stab);
pt   = solvers.PTFlash(eos, 'Stability', stab);

pdewAt = @(f, r_nm, Pg) pdewLocal(eos, sat, K0, f, r_nm, Pg, T, cfg.z, psi);

% jL3 as calibrated, for reference
P54 = pdewAt(1, 54, 4300);  Pdet0 = pdewAt(1, r_det, 4600);
fprintf('jL3 (f = 1): Pdew(54 nm) = %.1f, Pdew(%.1f nm) = %.1f psia\n', P54, r_det, Pdet0);

fit = table('Size', [0 5], 'VariableTypes', repmat({'double'}, 1, 5), ...
            'VariableNames', {'Pmeas_psia', 'factor', 'dAlpha', 'Pdew_rdet_psia', 'Pdew_54nm_psia'});
for Pm = cfg.Pmeas_psia
    g = @(lf) pdewAt(exp(lf), r_det, Pm) - Pm;           % search in ln f: alpha shift
    % bracket in ln f: start near the 5% fit and step until the sign changes. Large f at small
    % radii can stop the dew-point solver converging (NaN), so the bracket stays tight.
    lo = -0.82;  hi = -0.82;
    while g(lo) > 0, lo = lo - 0.25; end
    while g(hi) < 0, hi = hi + 0.1; end
    lf = fzero(g, [lo, hi]);                              % smaller |TIP| -> lower dew point
    f = exp(lf);
    fit(end+1, :) = {Pm, f, lf, pdewAt(f, r_det, Pm), pdewAt(f, 54, Pm)}; %#ok<AGROW>
    fprintf('target %.0f psia: f = %.4f (d alpha = %+.4f), Pdew(54 nm) = %.1f psia\n', Pm, f, lf, fit.Pdew_54nm_psia(end));
end
writetable(fit, fullfile(cfg.dir, "refit.csv"));
fMid = fit.factor(2);

% export the ladder with the middle refit, bulk first for the shifts
eos.kijc = fMid * K0;
dB = sat.solve("dew", T, 4100 * psi, cfg.z, Inf);
bulkSet = thermo.EquivalentPR.fromEOS(eos, T, Inf, "bulk-20C");
dew = table("bulk", Inf, dB.P / psi, 0, logical(dB.converged), 'VariableNames', {'set', 'r_nm', 'Pdew_psia', 'shift_psi', 'converged'});
allSets = thermo.EquivalentPR.empty(1, 0);
Pg = dB.P / psi + 100;
for r = sort(cfg.r_nm, 'descend')
    tag = sprintf("EF2B_r%gnm", r);
    d = sat.solve("dew", T, Pg * psi, cfg.z, r * 1e-9);
    ok = logical(d.converged);
    dew(end+1, :) = {tag, r, d.P / psi, d.P / psi - dB.P / psi, ok}; %#ok<AGROW>
    fprintf('r = %6.2f nm  Pdew = %8.2f psia  shift = %+8.2f psi  %s\n', r, d.P / psi, d.P / psi - dB.P / psi, string(ok));
    if ~ok, continue, end
    Pg = d.P / psi;
    P = cfg.cceP_psi(cfg.cceP_psi < d.P / psi);  SL = nan(numel(P), 1);  K = d.K;
    for i = 1:numel(P)
        fl = pt.solve(P(i) * psi, T, cfg.z, r * 1e-9, 'K_seed', K);
        if fl.converged, if fl.phases == 2, SL(i) = fl.SL; K = fl.K; else, SL(i) = 0; end, end
    end
    writetable(table(P, SL, 'VariableNames', {'P_psia', 'SL'}), fullfile(cfg.dir, sprintf("cce_%s_20C.csv", tag)));
    st = thermo.EquivalentPR.fromEOS(eos, T, r * 1e-9, tag + "-20C");
    allSets(end+1) = st; %#ok<AGROW>
    thermo.EquivalentPR.writeGEM([st, bulkSet], fullfile(cfg.dir, sprintf("C1-nC8_GEM_EOS_B_r%gnm.inc", r)), 'VcOverride', cfg.gemVc);
    st.writeTable(fullfile(cfg.dir, st.Label + ".csv"));
end
thermo.EquivalentPR.writeGEM([allSets, bulkSet], fullfile(cfg.dir, "C1-nC8_GEM_EOS_B_all.inc"), 'VcOverride', cfg.gemVc);
writetable(dew, fullfile(cfg.dir, "dewpoints.csv"));
fprintf('\nWritten: %s\n', cfg.dir);
end

function P = pdewLocal(eos, sat, K0, f, r_nm, Pg, T, z, psi)
    % eos is a handle: the scaled TIP matrix stays set after the call
    eos.kijc = f * K0;
    d = sat.solve("dew", T, Pg * psi, z, r_nm * 1e-9);
    if ~d.converged, P = NaN; else, P = d.P / psi; end
end
