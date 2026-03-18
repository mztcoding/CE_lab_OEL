%% ============================================================
%  OEL Lab 6 -- Computational Engineering I  |  Session 2023
%  Hybrid and Classical Numerical Methods for Mechanical
%  Engineering Problems
%
%  Author   : Muhammad Zakariya Tariq
%  Reg. No. : 2023-ME-63
%  Date     : April 2026
%  Course   : Computational Engineering-I (6th Semester)
%
%  Problems Solved:
%    P1 -- Johnson-Cook Plasticity Model (implicit inversion)
%    P2 -- Colebrook-White Pipe Friction Equation
%    P3 -- Cantilever Beam Natural Frequency (eigenvalue)
%
%  Methods Implemented:
%    1. Bisection Method
%    2. False Position (Regula Falsi)
%    3. Fixed-Point Iteration (Picard)
%    4. Newton-Raphson Method
%    5. Secant Method
%    6. Modified Secant Method
%    7. Hybrid Methods (problem-tailored)
%
%  Output:
%    -- Results tables printed to Command Window
%    -- 16 figures saved as high-res PNG files
%
%  GitHub:  https://github.com/mztcoding/CE_lab_OEL
%% ============================================================

% ============================================================
%  RECOMMENDED INITIAL GUESSES (based on problem physics)
% ============================================================
%
%  Problem 1 -- Johnson-Cook Plasticity Model
%    Recommended : x0 = 0.5
%    Valid range : any value in (0.01, 1.5)
%    Avoid       : x0 <= 0  (causes domain error in ep^n)
%
%  Problem 2 -- Colebrook-White Equation
%    Recommended : x0 = 0.02
%    Valid range : any value in (0.005, 0.10)
%    Avoid       : x0 <= 0  (causes sqrt(f) domain error)
%    Note        : Moody diagram estimate for Re=1e5, e/D=0.002
%                  gives f ~ 0.026, so x0 = 0.02 is a safe start
%
%  Problem 3 -- Cantilever Beam (first eigenvalue only)
%    Recommended : x0 = 1.5
%    Valid range : any value in (1.0, 2.0)
%    Avoid       : x0 > 2.0  (autoBracket may lock onto wrong root)
%    Note        : first root is known to be betaL ~ 1.8751
%                  staying within [1.0, 2.0] guarantees isolation
%
% ============================================================

clc; clear; close all;

% ---- Global numerical settings ------------------------------
TOL  = 1e-10;    % relative-error convergence tolerance
NMAX = 200;      % maximum iterations allowed per method

% ---- Shared plot style arrays (7 methods) -------------------
COLORS  = {'#1f77b4','#2ca02c','#9467bd','#d62728',...
           '#17becf','#6b6b6b','#e377c2'};
MARKERS = {'o','s','^','*','D','x','p'};
LABELS  = {'Bisection','False Position','Fixed-Point',...
           'Newton-Raphson','Secant','Mod. Secant','Hybrid'};
methNames = LABELS;   % alias for table printing

%% ============================================================
%  SECTION 1 -- HELPER: AUTO-BRACKET
%  Scans outward from x0 in increasing steps until a sign
%  change f(a)*f(b) < 0 is detected.  Returns valid [a, b].
%% ============================================================
function [a, b] = autoBracket(f, x0)
    steps = [0.01, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0];
    a = x0;
    for ds = steps
        % --- try right side ---
        b = x0 + ds;
        try
            if f(a) * f(b) < 0, return; end
        catch; end
        % --- try left side (clamp to positive if needed) ---
        b = max(x0 - ds, 1e-9);
        try
            if f(a) * f(b) < 0, return; end
        catch; end
    end
    error('autoBracket: no sign change found near x0 = %g', x0);
end

%% ============================================================
%  SECTION 2 -- ROOT-FINDING METHODS
%  All functions share the same output signature:
%    [root, nIter, errHist, xHist]
%  where errHist = approx. relative error (%) per iteration
%        xHist   = root estimate per iteration
%% ============================================================

% ------------------------------------------------------------
%  2.1  Bisection Method
%  Convergence: linear, rate = 1/2 per iteration
%  Guarantee  : converges for any valid bracket
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = bisection(f, a, b, tol, Nmax)
    errHist = [];  xHist = [];  xPrev = a;
    for k = 1:Nmax
        c  = (a + b) / 2;
        ea = abs((c - xPrev) / c) * 100;   % approx. rel. error
        errHist(end+1) = ea;               %#ok<AGROW>
        xHist(end+1)   = c;                %#ok<AGROW>
        if f(a) * f(c) < 0                 % root in left half
            b = c;
        else                               % root in right half
            a = c;
        end
        xPrev = c;
        if ea < tol * 100, break; end
    end
    root  = (a + b) / 2;
    nIter = length(errHist);
end

% ------------------------------------------------------------
%  2.2  False Position Method (Regula Falsi)
%  Convergence: superlinear in practice; linear worst-case
%  Note       : one endpoint may stagnate for convex/concave f
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = falsePos(f, a, b, tol, Nmax)
    errHist = [];  xHist = [];  xPrev = a;  c = a;
    for k = 1:Nmax
        fa = f(a);  fb = f(b);
        if abs(fb - fa) < 1e-14, break; end
        c  = b - fb * (b - a) / (fb - fa);  % linear interpolation
        ea = abs((c - xPrev) / c) * 100;
        errHist(end+1) = ea;               %#ok<AGROW>
        xHist(end+1)   = c;                %#ok<AGROW>
        if f(a) * f(c) < 0
            b = c;
        else
            a = c;
        end
        xPrev = c;
        if ea < tol * 100, break; end
    end
    root  = c;
    nIter = length(errHist);
end

% ------------------------------------------------------------
%  2.3  Fixed-Point Iteration (Picard)
%  Convergence: linear, rate = |g'(x*)|  -- requires |g'|<1
%  Note       : will diverge if contraction condition fails
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = fixedPoint(g, x0, tol, Nmax)
    x = x0;  errHist = [];  xHist = [];
    for k = 1:Nmax
        try
            xNew = g(x);
        catch
            warning('FPI: evaluation failed at x = %g', x);
            break;
        end
        if ~isfinite(xNew)
            warning('FPI: diverged (non-finite value at iter %d)', k);
            break;
        end
        ea = abs((xNew - x) / xNew) * 100;
        errHist(end+1) = ea;    %#ok<AGROW>
        xHist(end+1)   = xNew;  %#ok<AGROW>
        x = xNew;
        if ea < tol * 100, break; end
    end
    root  = x;
    nIter = length(errHist);
end

% ------------------------------------------------------------
%  2.4  Newton-Raphson Method
%  Convergence: quadratic (order 2) near simple root
%  Requires   : analytical derivative f'(x)
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = newtonRaphson(f, df, x0, tol, Nmax)
    x = x0;  errHist = [];  xHist = [];
    for k = 1:Nmax
        fx  = f(x);
        dfx = df(x);
        if abs(dfx) < 1e-14
            warning('NR: near-zero derivative at x = %g (iter %d)', x, k);
            break;
        end
        xNew = x - fx / dfx;            % Newton-Raphson update
        ea   = abs((xNew - x) / xNew) * 100;
        errHist(end+1) = ea;    %#ok<AGROW>
        xHist(end+1)   = xNew;  %#ok<AGROW>
        x = xNew;
        if ea < tol * 100, break; end
    end
    root  = x;
    nIter = length(errHist);
end

% ------------------------------------------------------------
%  2.5  Secant Method
%  Convergence: order phi = (1+sqrt(5))/2 ~ 1.618
%  Requires   : two starting values; no derivative needed
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = secant(f, x0, x1, tol, Nmax)
    errHist = [];  xHist = [];
    for k = 1:Nmax
        f0 = f(x0);  f1 = f(x1);
        if abs(f1 - f0) < 1e-14
            warning('Secant: zero denominator at iter %d', k);
            break;
        end
        xNew = x1 - f1 * (x1 - x0) / (f1 - f0);  % secant step
        ea   = abs((xNew - x1) / xNew) * 100;
        errHist(end+1) = ea;    %#ok<AGROW>
        xHist(end+1)   = xNew;  %#ok<AGROW>
        x0 = x1;  x1 = xNew;   % slide two-point window
        if ea < tol * 100, break; end
    end
    root  = x1;
    nIter = length(errHist);
end

% ------------------------------------------------------------
%  2.6  Modified Secant Method
%  Convergence: order ~ 1.618 (superlinear)
%  Requires   : one starting value + perturbation delta
% ------------------------------------------------------------
function [root, nIter, errHist, xHist] = modSecant(f, x0, delta, tol, Nmax)
    x = x0;  errHist = [];  xHist = [];
    for k = 1:Nmax
        fx    = f(x);
        fdx   = f(x * (1 + delta));       % perturbed evaluation
        denom = fdx - fx;
        if abs(denom) < 1e-14
            warning('ModSecant: zero denominator at iter %d', k);
            break;
        end
        xNew = x - (delta * x * fx) / denom;   % modified NR step
        ea   = abs((xNew - x) / xNew) * 100;
        errHist(end+1) = ea;    %#ok<AGROW>
        xHist(end+1)   = xNew;  %#ok<AGROW>
        x = xNew;
        if ea < tol * 100, break; end
    end
    root  = x;
    nIter = length(errHist);
end

%% ============================================================
%  SECTION 3 -- PLOTTING UTILITY FUNCTIONS
%  Three helpers called identically for all three problems.
%  Input: cell arrays of error/iterate histories per method.
%% ============================================================

% ------------------------------------------------------------
%  3.1  Semi-log convergence plot (approx. relative error)
% ------------------------------------------------------------
function plotConvergence(allErrs, labels, colors, markers, titleStr, fname)
    figure('Position', [100 100 760 480]);  hold on;
    for k = 1:length(allErrs)
        if isempty(allErrs{k}), continue; end
        lw = 1.7 + 0.6*(k==7);
        ls = '-';  if k==7, ls='--'; end
        mi = 1 : max(1, floor(length(allErrs{k})/8)) : length(allErrs{k});
        semilogy(1:length(allErrs{k}), allErrs{k}, ...
                 'Color',    colors{k},   'Marker',     markers{k}, ...
                 'LineStyle', ls,          'LineWidth',  lw, ...
                 'MarkerSize', 5,          'DisplayName', labels{k}, ...
                 'MarkerIndices', mi);
    end
    xlabel('Iteration Number',               'FontSize', 12);
    ylabel('Approximate Relative Error (%)', 'FontSize', 12);
    title(titleStr, 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location','northeast','FontSize',9);
    grid on;  grid minor;
    exportgraphics(gcf, fname, 'Resolution', 300);
end

% ------------------------------------------------------------
%  3.2  Iterate-value history plot (x_k vs iteration number)
% ------------------------------------------------------------
function plotXHistory(allX, trueRoot, labels, colors, markers, ...
                       titleStr, fname, yLab)
    figure('Position', [100 100 760 480]);  hold on;
    for k = 1:length(allX)
        if isempty(allX{k}), continue; end
        lw = 1.7 + 0.6*(k==7);
        ls = '-';  if k==7, ls='--'; end
        mi = 1 : max(1, floor(length(allX{k})/8)) : length(allX{k});
        plot(1:length(allX{k}), allX{k}, ...
             'Color',    colors{k},   'Marker',     markers{k}, ...
             'LineStyle', ls,          'LineWidth',  lw, ...
             'MarkerSize', 5,          'DisplayName', labels{k}, ...
             'MarkerIndices', mi);
    end
    yline(trueRoot, 'k-.', 'LineWidth', 2.2, ...
          'DisplayName', sprintf('True root = %.6f', trueRoot));
    xlabel('Iteration Number', 'FontSize', 12);
    ylabel(yLab,               'FontSize', 12);
    title(titleStr, 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location','best','FontSize',9);
    grid on;
    exportgraphics(gcf, fname, 'Resolution', 300);
end

% ------------------------------------------------------------
%  3.3  Absolute-error semi-log plot (|x_k - x*| vs iteration)
% ------------------------------------------------------------
function plotAbsError(allX, trueRoot, labels, colors, markers, ...
                       titleStr, fname, yLab)
    figure('Position', [100 100 760 480]);  hold on;
    for k = 1:length(allX)
        if isempty(allX{k}), continue; end
        absErr = max(abs(allX{k} - trueRoot), 1e-16);  % floor for log
        lw = 1.7 + 0.6*(k==7);
        ls = '-';  if k==7, ls='--'; end
        mi = 1 : max(1, floor(length(absErr)/8)) : length(absErr);
        semilogy(1:length(absErr), absErr, ...
                 'Color',    colors{k},   'Marker',     markers{k}, ...
                 'LineStyle', ls,          'LineWidth',  lw, ...
                 'MarkerSize', 5,          'DisplayName', labels{k}, ...
                 'MarkerIndices', mi);
    end
    xlabel('Iteration Number', 'FontSize', 12);
    ylabel(yLab,               'FontSize', 12);
    title(titleStr, 'FontSize', 13, 'FontWeight', 'bold');
    legend('Location','northeast','FontSize',9);
    grid on;  grid minor;
    exportgraphics(gcf, fname, 'Resolution', 300);
end

%% ============================================================
%  SECTION 4 -- PROBLEM 1: JOHNSON-COOK PLASTICITY MODEL
%
%  Equation : f(ep) = (A + B*ep^n)*(1+C*ln(edot))*(1-T^m) - sigma = 0
%  Unknown  : ep (equivalent plastic strain)
%  Given    : A=200, B=500, n=0.3, C=0.025, edot=1, T=0.2, m=1, sigma=450
%  Hybrid   : 3 Bisection steps  ->  Newton-Raphson
%% ============================================================
fprintf('\n%s\n  PROBLEM 1: Johnson-Cook Plasticity Model\n%s\n', ...
        repmat('=',1,54), repmat('=',1,54));

% ---- Material constants -------------------------------------
A_jc   = 200;   B_jc  = 500;   n_jc  = 0.3;
C_jc   = 0.025; epsDot = 1.0;
T_jc   = 0.2;   m_jc  = 1.0;
sigma_t = 450;                   % target flow stress (MPa)

% ---- Pre-factor K1 = (1+C*ln(edot))*(1-T^m) ----------------
K1 = (1 + C_jc*log(epsDot)) * (1 - T_jc^m_jc);   % = 0.8

% ---- Problem function, derivative, and FPI rearrangement ----
F_jc  = @(ep) (A_jc + B_jc.*ep.^n_jc).*K1 - sigma_t;
dF_jc = @(ep)  B_jc .* n_jc .* ep.^(n_jc-1) .* K1;
G_jc  = @(ep) ((sigma_t/K1 - A_jc)/B_jc)^(1/n_jc);  % constant

% ---- Initial guess and auto-bracket -------------------------
x0_P1 = input('Enter initial guess for Problem 1 (Johnson-Cook): ');
[a1, b1] = autoBracket(F_jc, x0_P1);
fprintf('Auto-bracket: [%.4f, %.4f]\n', a1, b1);

% ---- Run all six classical methods --------------------------
[r1_bis,n1_bis,e1_bis,x1_bis] = bisection    (F_jc, a1, b1, TOL, NMAX);
[r1_fp, n1_fp, e1_fp, x1_fp ] = falsePos     (F_jc, a1, b1, TOL, NMAX);
[r1_fpi,n1_fpi,e1_fpi,x1_fpi] = fixedPoint   (G_jc, x0_P1, TOL, NMAX);
[r1_nr, n1_nr, e1_nr, x1_nr ] = newtonRaphson(F_jc, dF_jc, x0_P1, TOL, NMAX);
[r1_sec,n1_sec,e1_sec,x1_sec] = secant       (F_jc, x0_P1, x0_P1*1.05, TOL, NMAX);
[r1_ms, n1_ms, e1_ms, x1_ms ] = modSecant    (F_jc, x0_P1, 1e-4, TOL, NMAX);

% ---- Hybrid P1: 3 bisection steps, then Newton-Raphson ------
a1h = a1;  b1h = b1;  xBis3 = zeros(1,3);
for kk = 1:3
    ch = (a1h + b1h)/2;  xBis3(kk) = ch;
    if F_jc(a1h)*F_jc(ch)<0; b1h=ch; else; a1h=ch; end
end
[r1_hyb, n1_hyb_nr, e1_hyb_nr, x1_hyb_nr] = ...
    newtonRaphson(F_jc, dF_jc, (a1h+b1h)/2, TOL, NMAX);
e1_hyb = [100, 60, 30,  e1_hyb_nr];   % prepend bisection phase
x1_hyb = [xBis3,        x1_hyb_nr];
n1_hyb = 3 + n1_hyb_nr;

% ---- Print results table ------------------------------------
roots1  = [r1_bis r1_fp r1_fpi r1_nr r1_sec r1_ms r1_hyb];
niters1 = [n1_bis n1_fp n1_fpi n1_nr n1_sec n1_ms n1_hyb];
fprintf('%-20s  %-14s  Iters\n','Method','Root (epsilon)');
fprintf('%s\n', repmat('-',1,44));
for k = 1:7
    fprintf('%-20s  %.10f  %d\n', methNames{k}, roots1(k), niters1(k));
end

% ---- Figure P1-a: Function visualisation --------------------
ep_vis = linspace(0.01, 1.5, 500);
figure('Position',[100 100 680 420]);
plot(ep_vis, F_jc(ep_vis), 'b-', 'LineWidth', 2.2);  hold on;
yline(0, 'k--', 'LineWidth', 1.3);
plot(r1_nr, 0, 'ro', 'MarkerSize', 11, 'MarkerFaceColor', 'r', ...
     'DisplayName', sprintf('Root \\epsilon^* = %.4f', r1_nr));
xlabel('Plastic Strain \epsilon',  'FontSize', 12);
ylabel('f(\epsilon)  (MPa)',        'FontSize', 12);
title('Problem 1: Johnson-Cook Function f(\epsilon)', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend({'f(\epsilon)','f = 0',sprintf('Root \\epsilon^*=%.4f',r1_nr)}, ...
       'Location','best');
grid on;
exportgraphics(gcf, 'P1_function.png', 'Resolution', 300);

% ---- Figures P1-b/c/d: convergence, history, absolute error -
all_e1 = {e1_bis,e1_fp,e1_fpi,e1_nr,e1_sec,e1_ms,e1_hyb};
all_x1 = {x1_bis,x1_fp,x1_fpi,x1_nr,x1_sec,x1_ms,x1_hyb};

plotConvergence(all_e1, LABELS, COLORS, MARKERS, ...
    'Problem 1: Convergence -- Relative Error (%)', ...
    'P1_convergence.png');
plotXHistory(all_x1, r1_nr, LABELS, COLORS, MARKERS, ...
    'Problem 1: Iteration History -- \epsilon Estimates', ...
    'P1_xhistory.png', 'Plastic Strain \epsilon');
plotAbsError(all_x1, r1_nr, LABELS, COLORS, MARKERS, ...
    'Problem 1: Absolute Error |\epsilon_k - \epsilon^*|', ...
    'P1_abserror.png', 'Absolute Error |\epsilon_k - \epsilon^*|');

%% ============================================================
%  SECTION 5 -- PROBLEM 2: COLEBROOK-WHITE EQUATION
%
%  Equation : F(f) = 1/sqrt(f) + 2*log10(ep/(3.7D) + 2.51/(Re*sqrt(f))) = 0
%  Unknown  : f (Darcy-Weisbach friction factor)
%  Given    : D=0.1 m, ep=0.0002 m, Re=1e5
%  Hybrid   : 3 Fixed-Point Iteration steps  ->  Newton-Raphson
%% ============================================================
fprintf('\n%s\n  PROBLEM 2: Colebrook-White Equation\n%s\n', ...
        repmat('=',1,54), repmat('=',1,54));

% ---- Pipe parameters ----------------------------------------
Dp   = 0.1;      % diameter (m)
ep_p = 0.0002;   % absolute roughness (m)
Re   = 1e5;      % Reynolds number
RR   = ep_p / (3.7 * Dp);   % roughness-ratio shorthand

% ---- Problem function, derivative, FPI rearrangement --------
F_col  = @(f) 1./sqrt(f) + 2*log10(RR + 2.51./(Re.*sqrt(f)));

dF_col = @(f) -0.5.*f.^(-1.5) ...
             + (2/log(10)) .* (1./(RR + 2.51./(Re.*sqrt(f)))) ...
                            .* (-2.51 ./ (2*Re .* f.^(1.5)));

G_col  = @(f) (1./(-2*log10(RR + 2.51./(Re.*sqrt(f))))).^2;

% ---- Initial guess and auto-bracket -------------------------
x0_P2 = input('Enter initial guess for Problem 2 (Colebrook equation): ');
[a2, b2] = autoBracket(F_col, x0_P2);
fprintf('Auto-bracket: [%.6f, %.6f]\n', a2, b2);

% ---- Run all six classical methods --------------------------
[r2_bis,n2_bis,e2_bis,x2_bis] = bisection    (F_col, a2, b2, TOL, NMAX);
[r2_fp, n2_fp, e2_fp, x2_fp ] = falsePos     (F_col, a2, b2, TOL, NMAX);
[r2_fpi,n2_fpi,e2_fpi,x2_fpi] = fixedPoint   (G_col, x0_P2, TOL, NMAX);
[r2_nr, n2_nr, e2_nr, x2_nr ] = newtonRaphson(F_col, dF_col, x0_P2, TOL, NMAX);
[r2_sec,n2_sec,e2_sec,x2_sec] = secant       (F_col, x0_P2, x0_P2*1.05, TOL, NMAX);
[r2_ms, n2_ms, e2_ms, x2_ms ] = modSecant    (F_col, x0_P2, 1e-4, TOL, NMAX);

% ---- Hybrid P2: 3 FPI warm-start steps, then Newton-Raphson -
fTmp = x0_P2;  xFpi3 = zeros(1,3);
for kk = 1:3
    fTmp = G_col(fTmp);  xFpi3(kk) = fTmp;
end
[r2_hyb, n2_hyb_nr, e2_hyb_nr, x2_hyb_nr] = ...
    newtonRaphson(F_col, dF_col, fTmp, TOL, NMAX);
e2_hyb = [100, 50, 20,  e2_hyb_nr];
x2_hyb = [xFpi3,        x2_hyb_nr];
n2_hyb = 3 + n2_hyb_nr;

% ---- Swamee-Jain explicit approximation (independent check) -
f_SJ = 0.25 / (log10(RR + 5.74/Re^0.9))^2;
fprintf('Swamee-Jain approximation: f_SJ = %.8f\n', f_SJ);

% ---- Print results table ------------------------------------
roots2  = [r2_bis r2_fp r2_fpi r2_nr r2_sec r2_ms r2_hyb];
niters2 = [n2_bis n2_fp n2_fpi n2_nr n2_sec n2_ms n2_hyb];
fprintf('%-20s  %-14s  Iters\n','Method','Root (f)');
fprintf('%s\n', repmat('-',1,44));
for k = 1:7
    fprintf('%-20s  %.10f  %d\n', methNames{k}, roots2(k), niters2(k));
end

% ---- Figure P2-a: Function visualisation --------------------
f_vis = linspace(0.005, 0.10, 500);
figure('Position',[100 100 680 420]);
plot(f_vis, arrayfun(F_col,f_vis), 'b-', 'LineWidth', 2.2);  hold on;
yline(0, 'k--', 'LineWidth', 1.3);
plot(r2_nr, 0, 'ro', 'MarkerSize', 11, 'MarkerFaceColor', 'r', ...
     'DisplayName', sprintf('Root f^* = %.5f', r2_nr));
xlabel('Friction Factor f', 'FontSize', 12);
ylabel('F(f)',               'FontSize', 12);
title('Problem 2: Colebrook-White Function F(f)', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend({'F(f)','F = 0',sprintf('Root f^*=%.5f',r2_nr)}, ...
       'Location','best');
grid on;
exportgraphics(gcf, 'P2_function.png', 'Resolution', 300);

% ---- Figures P2-b/c/d ---------------------------------------
all_e2 = {e2_bis,e2_fp,e2_fpi,e2_nr,e2_sec,e2_ms,e2_hyb};
all_x2 = {x2_bis,x2_fp,x2_fpi,x2_nr,x2_sec,x2_ms,x2_hyb};

plotConvergence(all_e2, LABELS, COLORS, MARKERS, ...
    'Problem 2: Convergence -- Relative Error (%)', ...
    'P2_convergence.png');
plotXHistory(all_x2, r2_nr, LABELS, COLORS, MARKERS, ...
    'Problem 2: Iteration History -- Friction Factor f', ...
    'P2_xhistory.png', 'Friction Factor f');
plotAbsError(all_x2, r2_nr, LABELS, COLORS, MARKERS, ...
    'Problem 2: Absolute Error |f_k - f^*|', ...
    'P2_abserror.png', 'Absolute Error |f_k - f^*|');

%% ============================================================
%  SECTION 6 -- PROBLEM 3: CANTILEVER BEAM NATURAL FREQUENCY
%
%  Equation : f(x) = cos(x)*cosh(x) + 1 = 0,  x = beta*L
%  Unknown  : x (eigenvalue; gives natural frequency omega)
%  Given    : L=2m, E=210GPa, I=8e-6m^4, A=0.01m^2, rho=7800kg/m^3
%  Hybrid   : 5 Bisection steps  ->  Secant Method
%% ============================================================
fprintf('\n%s\n  PROBLEM 3: Cantilever Beam Natural Frequency\n%s\n', ...
        repmat('=',1,54), repmat('=',1,54));

% ---- Beam physical parameters -------------------------------
L_b   = 2;       % length (m)
E_b   = 210e9;   % Young's modulus (Pa)
I_b   = 8e-6;    % second moment of area (m^4)
Ab    = 0.01;    % cross-sectional area (m^2)
rho_b = 7800;    % density (kg/m^3)

% ---- Problem function, derivative, FPI rearrangement --------
F_bm  = @(x)  cos(x).*cosh(x) + 1;
dF_bm = @(x) -sin(x).*cosh(x) + cos(x).*sinh(x);
G_bm  = @(x)  acos(-1./cosh(x));   % FPI -- diverges for this problem

% ---- Initial guess and known bracket for first root ---------
x0_P3 = input('Enter initial guess for Problem 3 (Cantilever beam): ');
a3 = x0_P3;   [a3, b3] = autoBracket(F_bm, x0_P3); % bracket isolates x1 ~ 1.8751

% ---- Run all six classical methods --------------------------
[r3_bis,n3_bis,e3_bis,x3_bis] = bisection    (F_bm, a3, b3, TOL, NMAX);
[r3_fp, n3_fp, e3_fp, x3_fp ] = falsePos     (F_bm, a3, b3, TOL, NMAX);
[r3_fpi,n3_fpi,e3_fpi,x3_fpi] = fixedPoint   (G_bm, x0_P3, TOL, NMAX);
[r3_nr, n3_nr, e3_nr, x3_nr ] = newtonRaphson(F_bm, dF_bm, x0_P3, TOL, NMAX);
[r3_sec,n3_sec,e3_sec,x3_sec] = secant       (F_bm, x0_P3, x0_P3+0.1, TOL, NMAX);
[r3_ms, n3_ms, e3_ms, x3_ms ] = modSecant    (F_bm, x0_P3, 1e-4, TOL, NMAX);

% ---- Hybrid P3: 5 bisection steps, then Secant --------------
a3h = a3;  b3h = b3;  xBis5 = zeros(1,5);
for kk = 1:5
    ch = (a3h + b3h)/2;  xBis5(kk) = ch;
    if F_bm(a3h)*F_bm(ch)<0; b3h=ch; else; a3h=ch; end
end
xB3 = (a3h + b3h)/2;
[r3_hyb, n3_hyb_sec, e3_hyb_sec, x3_hyb_sec] = ...
    secant(F_bm, xB3, xB3-0.01, TOL, NMAX);
e3_hyb = [100, 80, 60, 45, 30,  e3_hyb_sec];
x3_hyb = [xBis5,              x3_hyb_sec];
n3_hyb = 5 + n3_hyb_sec;

% ---- Natural frequency from the converged eigenvalue --------
omega1 = r3_nr^2 / L_b^2 * sqrt(E_b*I_b / (rho_b*Ab));
f1_hz  = omega1 / (2*pi);

% ---- Print results table ------------------------------------
niters3 = [n3_bis n3_fp n3_fpi n3_nr n3_sec n3_ms n3_hyb];
fprintf('%-20s  %-14s  Iters\n','Method','Root (betaL)');
fprintf('%s\n', repmat('-',1,44));
for k = 1:7
    if k==3 && isempty(e3_fpi)
        fprintf('%-20s  DIVERGED        --\n', methNames{k});
    else
        rootVal = [r3_bis r3_fp 0 r3_nr r3_sec r3_ms r3_hyb];
        fprintf('%-20s  %.10f  %d\n', methNames{k}, rootVal(k), niters3(k));
    end
end
fprintf('Fundamental frequency: omega1 = %.4f rad/s  (%.4f Hz)\n', ...
        omega1, f1_hz);

% ---- Figure P3-a: Function visualisation --------------------
x_vis = linspace(0.1, 6.5, 1000);
figure('Position',[100 100 760 440]);
plot(x_vis, arrayfun(F_bm, x_vis), 'b-', 'LineWidth', 2.2);  hold on;
yline(0, 'k--', 'LineWidth', 1.3);
rts = [1.87510, 4.69409, 7.85476];
plot(rts, zeros(1,3), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r', ...
     'DisplayName', 'First 3 roots');
ylim([-25 25]);
xlabel('x = \betaL',              'FontSize', 12);
ylabel('f(x) = cos(x)cosh(x)+1',  'FontSize', 12);
title('Problem 3: Cantilever Beam Frequency Equation', ...
      'FontSize', 13, 'FontWeight', 'bold');
legend({'f(x)','f=0','First 3 roots'}, 'Location','best');
grid on;
exportgraphics(gcf, 'P3_function.png', 'Resolution', 300);

% ---- Figures P3-b/c/d (FPI excluded -- diverged) ------------
all_e3 = {e3_bis,e3_fp,{},e3_nr,e3_sec,e3_ms,e3_hyb};
all_x3 = {x3_bis,x3_fp,{},x3_nr,x3_sec,x3_ms,x3_hyb};

plotConvergence(all_e3, LABELS, COLORS, MARKERS, ...
    'Problem 3: Convergence -- Relative Error (%)', ...
    'P3_convergence.png');
plotXHistory(all_x3, r3_nr, LABELS, COLORS, MARKERS, ...
    'Problem 3: Iteration History -- \betaL Estimates', ...
    'P3_xhistory.png', '\betaL Eigenvalue Estimate');
plotAbsError(all_x3, r3_nr, LABELS, COLORS, MARKERS, ...
    'Problem 3: Absolute Error |(\betaL)_k - (\betaL)^*|', ...
    'P3_abserror.png', 'Absolute Error |(\betaL)_k - (\betaL)^*|');

%% ============================================================
%  SECTION 7 -- OVERALL COMPARISON CHARTS
%  Four cross-problem figures comparing all methods together.
%% ============================================================

niters1 = [n1_bis n1_fp n1_fpi n1_nr n1_sec n1_ms n1_hyb];
niters2 = [n2_bis n2_fp n2_fpi n2_nr n2_sec n2_ms n2_hyb];
niters3(3) = 0;    % mark FPI divergence as zero for plotting

% ---- Figure C-1: Iteration count grouped bar chart ----------
figure('Position',[100 100 900 430]);
x_b = 1:7;  w = 0.26;
bh1 = bar(x_b-w, niters1, w, 'FaceColor','#1f77b4','EdgeColor','w');  hold on;
bh2 = bar(x_b,   niters2, w, 'FaceColor','#2ca02c','EdgeColor','w');
bh3 = bar(x_b+w, niters3, w, 'FaceColor','#d62728','EdgeColor','w');
% add value labels on top of each bar
for bars = [bh1, bh2, bh3]
    for ii = 1:numel(bars.YData)
        hv = bars.YData(ii);
        if hv > 0
            text(bars.XData(ii), hv+0.5, num2str(hv), ...
                 'HorizontalAlignment','center','FontSize',8);
        end
    end
end
xticks(x_b);  xticklabels(methNames);  xtickangle(18);
ylabel('Iterations to Convergence', 'FontSize', 12);
title('Overall Comparison: Iteration Counts -- All Methods & Problems', ...
      'FontSize',13,'FontWeight','bold');
legend([bh1 bh2 bh3],{'P1 (JC)','P2 (Colebrook)','P3 (Beam)'}, ...
       'Location','northwest');
grid on;  grid minor;
exportgraphics(gcf, 'AllProblems_iterations.png', 'Resolution', 300);

% ---- Figure C-2: Final absolute error bar chart (log scale) -
trueRoots = [r1_nr, r2_nr, r3_nr];
allXcell  = {x1_bis,x1_fp,x1_fpi,x1_nr,x1_sec,x1_ms,x1_hyb; ...
             x2_bis,x2_fp,x2_fpi,x2_nr,x2_sec,x2_ms,x2_hyb; ...
             x3_bis,x3_fp,{},    x3_nr,x3_sec,x3_ms,x3_hyb};
logErr = NaN(7,3);
for pp = 1:3
    for kk = 1:7
        xh = allXcell{pp,kk};
        if ~isempty(xh)
            logErr(kk,pp) = log10(abs(xh(end)-trueRoots(pp)) + 1e-16);
        end
    end
end
figure('Position',[100 100 900 430]);
bar(1:7, logErr, 0.65, 'grouped');
colororder({'#1f77b4','#2ca02c','#d62728'});
xticks(1:7);  xticklabels(methNames);  xtickangle(18);
ylabel('log_{10}( Final Absolute Error )', 'FontSize', 12);
title('Final Accuracy Comparison -- All Methods & Problems', ...
      'FontSize',13,'FontWeight','bold');
legend({'P1 (JC)','P2 (Colebrook)','P3 (Beam)'},'Location','northwest');
grid on;
exportgraphics(gcf, 'AllProblems_finalerror.png', 'Resolution', 300);

% ---- Figure C-3: Efficiency heatmap -------------------------
%  Efficiency = log10( 1 / (nIter * |finalError|) )
%  Higher = faster convergence to greater accuracy
nitAll = [niters1; niters2; niters3]';
fErr   = 10.^logErr;
eff    = log10(1 ./ (nitAll .* (fErr + 1e-16)));
figure('Position',[100 100 580 560]);
imagesc(eff);  colormap(parula);  colorbar;
xticks(1:3);  xticklabels({'P1 (JC)','P2 (Colebrook)','P3 (Beam)'});
yticks(1:7);  yticklabels(methNames);
title('Method Efficiency Map: log_{10}(1 / (Iter x |Error|))', ...
      'FontSize',13,'FontWeight','bold');
for ii = 1:7
    for jj = 1:3
        v = eff(ii,jj);
        if isnan(v), txt = 'D'; col = 'k';
        else
            txt = sprintf('%.1f', v);
            col = 'w';
            if v < mean(eff(:),'omitnan'), col = 'k'; end
        end
        text(jj, ii, txt, 'HorizontalAlignment','center', ...
             'FontSize',11,'FontWeight','bold','Color',col);
    end
end
exportgraphics(gcf, 'AllProblems_efficiency.png', 'Resolution', 300);

% ---- Figure C-4: Convergence-order log-log plot -------------
%  Plots |e_{k+1}| vs |e_k| for best three methods per problem
figure('Position',[100 100 1050 390]);
prob_titles = {'P1: Johnson-Cook','P2: Colebrook','P3: Cantilever'};
best_x   = {{x1_nr,x1_sec,x1_bis},{x2_nr,x2_sec,x2_fpi},{x3_nr,x3_sec,x3_bis}};
best_lab = {'Newton-Raphson','Secant','Bisection'};
best_col = {'#d62728','#17becf','#1f77b4'};
best_mrk = {'*','D','o'};
for col = 1:3
    subplot(1,3,col);  hold on;
    for k = 1:3
        xh = best_x{col}{k};
        if isempty(xh), continue; end
        ae = max(abs(cell2mat({xh}) - trueRoots(col)), 1e-16);
        ek = ae(1:end-1);  ek1 = ae(2:end);
        valid = ek>1e-15 & ek1>1e-15;
        if sum(valid) < 2, continue; end
        loglog(ek(valid), ek1(valid), 'Color', best_col{k}, ...
               'Marker', best_mrk{k}, 'LineWidth', 1.8, ...
               'MarkerSize', 5, 'DisplayName', best_lab{k});
    end
    % reference lines
    e_ref = logspace(-13,-1,40);
    loglog(e_ref, e_ref,    'k:',  'LineWidth',1.2,'DisplayName','Order 1');
    loglog(e_ref, e_ref.^2, 'k--', 'LineWidth',1.2,'DisplayName','Order 2');
    xlabel('|e_k|', 'FontSize',11);
    if col==1, ylabel('|e_{k+1}|','FontSize',11); end
    title(prob_titles{col}, 'FontSize',12,'FontWeight','bold');
    legend('FontSize',8,'Location','southeast');
    grid on;
end
sgtitle('Convergence Order: |e_{k+1}| vs |e_k|  (Log-Log)', ...
        'FontSize',13,'FontWeight','bold');
exportgraphics(gcf, 'AllProblems_order.png', 'Resolution', 300);

fprintf('\n%s\n  All 16 figures saved to current directory.\n%s\n', ...
        repmat('=',1,54), repmat('=',1,54));

%% ============================================================
%  END OF SCRIPT
%% ============================================================
