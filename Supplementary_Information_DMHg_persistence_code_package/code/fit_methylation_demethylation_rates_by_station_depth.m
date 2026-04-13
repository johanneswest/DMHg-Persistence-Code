%% make_mdm_summary_table.m
% -------------------------------------------------------------------------
% PURPOSE
% -------------------------------------------------------------------------
% This script estimates dimethylmercury (DMHg) formation and demethylation
% rate constants from incubation time-series data.
%
% For each Station × Depth_m group, the script:
%   1. Fits a kinetic model to replicate time-series data
%   2. Estimates formation (k_form) and demethylation (k_dem) rates (d^-1)
%   3. Computes 95% confidence intervals using bootstrap resampling
%   4. Tests whether slopes differ significantly from zero (p-values)
%
% -------------------------------------------------------------------------
% INPUT
% -------------------------------------------------------------------------
% File: data/mdm_input_data.xlsx
%
% Required columns:
%   - Station
%   - Depth_m  (can be numeric or ranges, e.g., "120-800")
%   - Time_h   (time in hours)
%
% Replicate columns:
%   - DM198_meth_rep#       (methylation experiment)
%   - DM200Hg_demeth_rep#   (demethylation experiment)
%
% -------------------------------------------------------------------------
% OUTPUT
% -------------------------------------------------------------------------
% File: output/dmhg_rate_summary_for_manuscript.csv
%
% Contains:
%   - Formation and demethylation rates (×10^-3 d^-1)
%   - 95% confidence intervals (bootstrap)
%   - p-values for slope ≠ 0
%
% -------------------------------------------------------------------------
% HOW TO RUN
% -------------------------------------------------------------------------
% 1. Place this script in the "code" folder
% 2. Place input file in the "data" folder
% 3. Run the script in MATLAB
%
% The script automatically:
%   - reads from /data/
%   - writes results to /output/
%
% -------------------------------------------------------------------------
% NOTES
% -------------------------------------------------------------------------
% - Bootstrap confidence intervals are computed with a fixed random seed
%   for reproducibility.
% - The same fitting approach is used for different precursor experiments;
%   the pathway is determined by the input data.
% -------------------------------------------------------------------------

close all; clear; clc;
rng(1, 'twister');   % reproducible bootstrap

disp('Running DMHg rate estimation (formation + demethylation)...');

% --------------------------------------------------
% Locate package folders relative to this script
% --------------------------------------------------
scriptDir  = fileparts(mfilename('fullpath'));   % .../code
packageDir = fileparts(scriptDir);               % package root
dataDir    = fullfile(packageDir, 'data');
outputDir  = fullfile(packageDir, 'output');

% Create output folder if needed
if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

% --------------------------------------------------
% Input / Output files
% --------------------------------------------------
inputFile  = 'mdm_input_data.xlsx';
outputFile = 'dmhg_rate_summary_for_manuscript.csv';

fname   = fullfile(dataDir, inputFile);
outpath = fullfile(outputDir, outputFile);

if ~isfile(fname)
    error('Input file not found: %s', fname);
end

% Bootstrap settings
NBOOT = 1000;

%% -------------------- LOAD & CLEAN TABLE --------------------
optsImport = detectImportOptions(fname, 'TextType', 'string');

% Force these columns to be read as text/string
optsImport = setvartype(optsImport, 'Station', 'string');
optsImport = setvartype(optsImport, 'Depth_m', 'string');

T = readtable(fname, optsImport);

% normalize Station/Depth_m (trim normal & non-breaking spaces)
nb = char(160);
T.Station = categorical(strtrim(erase(T.Station, nb)));
T.Depth_m = categorical(strtrim(erase(T.Depth_m, nb)));

% force Time_h to numeric (strings -> double)
if ~isnumeric(T.Time_h)
    T.Time_h = str2double(strtrim(erase(string(T.Time_h), nb)));
end

% detect replicate columns
methCols = findRepCols(T, 'DM198_meth_rep');
demCols  = findRepCols(T, 'DM200Hg_demeth_rep');
if isempty(methCols), methCols = findRepColsLoose(T, 'DM198_meth'); end
if isempty(demCols),  demCols  = findRepColsLoose(T, 'DM200Hg_demeth'); end

assert(~isempty(methCols) && ~isempty(demCols), ...
    'No meth/demeth replicate columns found.');

% drop rows that are completely empty (no time & no replicate data)
allRepCols = [methCols demCols];
emptyRow = isnan(T.Time_h);
for c = allRepCols
    emptyRow = emptyRow & ~isfinite(T{:,c});
end
T(emptyRow, :) = [];
T = T(~ismissing(T.Station) & ~ismissing(T.Depth_m), :);

% build groups AFTER cleaning
groups = unique(T(:, {'Station','Depth_m'}), 'rows', 'stable');

fprintf('Groups found: %d\n', height(groups));
for k = 1:height(groups)
    s = string(groups.Station(k)); if ismissing(s), s = "(missing)"; end
    d = string(groups.Depth_m(k)); if ismissing(d), d = "(missing)"; end
    fprintf('  %s × %s\n', char(s), char(d));
end

%% -------------------- RESULTS TABLE --------------------
RES = table('Size', [0 13], ...
    'VariableTypes', {'categorical','categorical', ...
                      'double','double','double', ...
                      'double','double','double', ...
                      'double','double','double', ...
                      'double','double'}, ...
    'VariableNames', {'Station','Depth_m', ...
                      'Nt','nRepsMeth','nRepsDem', ...
                      'kForm_d','kDem_d', ...
                      'kForm_d_lo','kForm_d_hi', ...
                      'kDem_d_lo','kDem_d_hi', ...
                      'p_slope_meth','p_slope_dem'});

optsFit = optimset('Display','off', ...
                   'MaxFunEvals',4000, ...
                   'MaxIter',4000, ...
                   'TolX',1e-12, ...
                   'TolFun',1e-12);

% Initial pools (pM)
hg_meth_0_pM   = 1.0;   % methylation run MM at t0
hg_demeth_0_pM = 0.0;   % demethylation run MM at t0

%% -------------------- MAIN LOOP --------------------
for g = 1:height(groups)
    mask = (T.Station == groups.Station(g)) & (T.Depth_m == groups.Depth_m(g));
    sub  = T(mask, :);
    if isempty(sub), continue; end

    % sort & extract arrays
    sub = sortrows(sub, 'Time_h');
    t_hours = sub.Time_h(:);

    DM_F = sub{:, methCols};   % [Nt x Rf] methylation replicates
    DM_D = sub{:, demCols};    % [Nt x Rd] demethylation replicates

    % ICs (first row; fallback to column mean)
    DM0_F = firstRowOrMean(DM_F);
    DM0_D = firstRowOrMean(DM_D);

    % drop empty replicate columns
    [DM_F, DM0_F] = dropEmptyReplicates(DM_F, DM0_F);
    [DM_D, DM0_D] = dropEmptyReplicates(DM_D, DM0_D);

    Nt = numel(t_hours);
    Rf = size(DM_F, 2);
    Rd = size(DM_D, 2);

    if Nt < 2 || Rf == 0 || Rd == 0
        fprintf('Skipping Station %s, Depth %s | Nt=%d, Rm=%d, Rd=%d\n', ...
            char(string(groups.Station(g))), ...
            char(string(groups.Depth_m(g))), Nt, Rf, Rd);
        continue;
    end

    % coarse grid -> fminsearch (per hour)
    grid = logspace(-6, -1, 60);
    best = [NaN NaN];
    bestSSE = Inf;

    obj = @(kf,kd) sse_pair_reps(t_hours, DM_F, DM_D, kf, kd, ...
                                 DM0_F, hg_meth_0_pM, ...
                                 DM0_D, hg_demeth_0_pM);

    for a = 1:numel(grid)
        for b = 1:numel(grid)
            S = obj(grid(a), grid(b));
            if S < bestSSE
                bestSSE = S;
                best = [grid(a) grid(b)];
            end
        end
    end

    [p_hat, ~] = fminsearch(@(p) obj(abs(p(1)), abs(p(2))), best, optsFit);
    kf_h = max(abs(p_hat(1)), eps);
    kd_h = max(abs(p_hat(2)), eps);

    % convert to per day
    kf_d = 24 * kf_h;
    kd_d = 24 * kd_h;

    % slope tests
    [pm, ~] = slope_pval(t_hours, DM_F);   % methylation
    [pd, ~] = slope_pval(t_hours, DM_D);   % demethylation

    % bootstrap 95% CI (per day)
    kf_loD = NaN; kf_hiD = NaN;
    kd_loD = NaN; kd_hiD = NaN;

    if NBOOT > 0
        % Re-seed bootstrap for this group so CIs are identical across runs
        rng(1000 + g, 'twister');

        tRel = t_hours - t_hours(1);

        DM_F_fit = predict_by_replicate(tRel, kf_h, kd_h, DM0_F, hg_meth_0_pM);
        DM_D_fit = predict_by_replicate(tRel, kf_h, kd_h, DM0_D, hg_demeth_0_pM);

        resF = DM_F - DM_F_fit; resF = resF(isfinite(resF));
        resD = DM_D - DM_D_fit; resD = resD(isfinite(resD));

        kf_boot = NaN(NBOOT,1);
        kd_boot = NaN(NBOOT,1);

        for b = 1:NBOOT
            yF = DM_F_fit;
            yD = DM_D_fit;

            if ~isempty(resF)
                idxF = isfinite(yF);
                yF(idxF) = yF(idxF) + resF(randi(numel(resF), nnz(idxF), 1));
            end
            if ~isempty(resD)
                idxD = isfinite(yD);
                yD(idxD) = yD(idxD) + resD(randi(numel(resD), nnz(idxD), 1));
            end

            [p_b, ~] = fminsearch(@(p) sse_pair_reps(t_hours, yF, yD, ...
                                       abs(p(1)), abs(p(2)), ...
                                       DM0_F, hg_meth_0_pM, ...
                                       DM0_D, hg_demeth_0_pM), ...
                                  [kf_h kd_h], optsFit);

            kf_boot(b) = max(abs(p_b(1)), eps);
            kd_boot(b) = max(abs(p_b(2)), eps);
        end

        kf_loD = 24 * prctile(kf_boot, 2.5);
        kf_hiD = 24 * prctile(kf_boot, 97.5);
        kd_loD = 24 * prctile(kd_boot, 2.5);
        kd_hiD = 24 * prctile(kd_boot, 97.5);
    end

    % append to results
    RES = [RES; {groups.Station(g), groups.Depth_m(g), ...
                 Nt, Rf, Rd, ...
                 kf_d, kd_d, ...
                 kf_loD, kf_hiD, ...
                 kd_loD, kd_hiD, ...
                 pm, pd}]; %#ok<AGROW>

    fprintf('Station %s | Depth %s -> k_form = %.3g d^-1, k_dem = %.3g d^-1\n', ...
        char(string(groups.Station(g))), ...
        char(string(groups.Depth_m(g))), ...
        kf_d, kd_d);
end

%% -------------------- CLEAN PAPER SUMMARY TABLE --------------------
SUMMARY = table;
SUMMARY.Station = RES.Station;
SUMMARY.Depth_m = RES.Depth_m;

% report as x10^-3 d^-1 to match manuscript table style
SUMMARY.k_form_x1e3_d1 = 1e3 * RES.kForm_d;
SUMMARY.k_form_CI95 = compose('[%.3g, %.3g]', ...
    1e3 * RES.kForm_d_lo, 1e3 * RES.kForm_d_hi);
SUMMARY.p_form_slope_ne_0 = RES.p_slope_meth;

SUMMARY.k_dem_x1e3_d1 = 1e3 * RES.kDem_d;
SUMMARY.k_dem_CI95 = compose('[%.3g, %.3g]', ...
    1e3 * RES.kDem_d_lo, 1e3 * RES.kDem_d_hi);
SUMMARY.p_dem_slope_ne_0 = RES.p_slope_dem;

% sort by Station, then Depth label (no numeric conversion)
SUMMARY = sortrows(SUMMARY, {'Station','Depth_m'});

disp('=== SUMMARY TABLE FOR PAPER ===');
disp(SUMMARY);

writetable(SUMMARY, outpath);
disp(['Wrote ' outpath]);

%% ================== LOCAL FUNCTIONS (MUST BE AT END) ====================

function cols = findRepCols(T, prefix)
    names = T.Properties.VariableNames;
    cols = [];

    for i = 1:numel(names)
        nm = names{i};
        if startsWith(nm, prefix, 'IgnoreCase', true)
            sfx = erase(lower(nm), lower(prefix));
            if ~isempty(sfx) && all(isstrprop(sfx, 'digit'))
                cols(end+1) = i; %#ok<AGROW>
            end
        end
    end

    if ~isempty(cols)
        suf = zeros(numel(cols),1);
        for k = 1:numel(cols)
            suf(k) = str2double(erase(lower(names{cols(k)}), lower(prefix)));
        end
        [~, ord] = sort(suf);
        cols = cols(ord);
    end
end

function cols = findRepColsLoose(T, basePrefix)
    names = T.Properties.VariableNames;
    cols = find(startsWith(names, basePrefix, 'IgnoreCase', true));
end

function DM = dm_pred(tRel, kf, kd, DM0, MM0)
    s = kf + kd;
    C = DM0 + MM0;
    DM_inf = (kf ./ s) .* C;
    DM = DM_inf + (DM0 - DM_inf) .* exp(-s .* tRel);
end

function sse = sse_pair_reps(tH, DM_F, DM_D, kf, kd, DM0_F, MM0_F, DM0_D, MM0_D)
    if ~(isfinite(kf) && isfinite(kd)) || kf <= 0 || kd <= 0 || kf > 1 || kd > 1
        sse = 1e300;
        return;
    end

    tRel = tH - tH(1);
    DM_F_pred = predict_by_replicate(tRel, kf, kd, DM0_F, MM0_F);
    DM_D_pred = predict_by_replicate(tRel, kf, kd, DM0_D, MM0_D);

    rF = DM_F_pred - DM_F; rF = rF(isfinite(rF));
    rD = DM_D_pred - DM_D; rD = rD(isfinite(rD));

    sse = sum(rF.^2) + sum(rD.^2);
    if ~isfinite(sse)
        sse = 1e300;
    end
end

function DM_pred_mat = predict_by_replicate(tRel, kf, kd, DM0_vec, MM0_scalar)
    R = numel(DM0_vec);
    DM_pred_mat = zeros(numel(tRel), R);
    for r = 1:R
        DM_pred_mat(:,r) = dm_pred(tRel, kf, kd, DM0_vec(r), MM0_scalar);
    end
end

function v = firstRowOrMean(M)
    % Return first row (t=0); if missing values exist there, fill them using
    % the mean of available t=0 replicates. If all t=0 values are missing,
    % fall back to overall column means.

    if isempty(M)
        v = [];
        return;
    end

    v = M(1, :);
    need = isnan(v);

    if any(need)
        row_vals = v(~isnan(v));

        if ~isempty(row_vals)
            fill_val = mean(row_vals);
            v(need) = fill_val;
        else
            colMean = mean(M, 1, 'omitnan');
            v(:) = mean(colMean, 'omitnan');
        end
    end
end

function [M, v] = dropEmptyReplicates(M, v)
    if isempty(M)
        v = [];
        return;
    end

    keep = ~all(~isfinite(M), 1);
    M = M(:, keep);
    if ~isempty(v)
        v = v(:, keep);
    end
end

function [pval, slope, lm] = slope_pval(t_hours, Y)
    % Test slope ~= 0 using a linear model across replicates.
    % Y is [Nt x R] with replicates in columns.

    if isempty(Y)
        pval = NaN;
        slope = NaN;
        lm = [];
        return;
    end

    t = repmat(t_hours(:), 1, size(Y,2));
    y = Y;

    m = isfinite(t) & isfinite(y);
    t = t(m);
    y = y(m);

    if numel(y) < 3 || numel(unique(t)) < 2
        pval = NaN;
        slope = NaN;
        lm = [];
        return;
    end

    tbl = table(t, y);
    lm = fitlm(tbl, 'y ~ t');   % Statistics and Machine Learning Toolbox

    slope = lm.Coefficients.Estimate(2);
    pval  = lm.Coefficients.pValue(2);
end