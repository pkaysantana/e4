% make_lnA_plots.m
% Experiment 4: Kinetics of the reaction of toluidine blue with sulfite
% Plots ln A vs time for each mixture and fits a straight line over the
% initial linear region (first 600 s, A > 0) to extract k' = -slope.

clear; clc; close all

files = {'data/Mixture1.TimeSeries', 'data/Mixture2.TimeSeries', ...
         'data/Mixture 3.TimeSeries', 'data/Mixture 4.TimeSeries', ...
         'data/Mixture 5.TimeSeries', 'data/sol6.TimeSeries', ...
         'data/Mixture 7.TimeSeries', 'data/mixture8.TimeSeries'};

% Mixture number -> solution identity (lab manual)
soln   = {'I','II','III','IV','V','VI','VII','VIII'};
so3    = [0.04 0.06 0.08 0.10 0.02 0.02 0.02 0.02];   % mol dm^-3
I      = [0.30 0.30 0.30 0.30 0.06 0.09 0.12 0.15];   % mol dm^-3
lambda = [495.15 594.15 594.15 594.15 594.15 594.15 594.15 594.15]; % nm

tfit = 600;   % upper limit of initial linear region (s)
outdir = 'plots';
if ~exist(outdir,'dir'), mkdir(outdir); end

results = zeros(8,4);   % k', SE(k'), R^2, n

for m = 1:8
    % Read data (5 header lines: 3 info lines, marker line, column titles)
    T = readtable(files{m}, 'FileType','text', 'NumHeaderLines',5, ...
                  'Delimiter','\t', 'VariableNamingRule','preserve');
    t = T{:,2};
    A = T{:,3};
    ok = isfinite(t) & isfinite(A);
    t = t(ok); A = A(ok);

    lnA = log(A(A>0));
    tA  = t(A>0);

    % Fit over the initial linear region
    fit = tA <= tfit;
    mdl = fitlm(tA(fit), lnA(fit));
    slope = mdl.Coefficients.Estimate(2);
    se    = mdl.Coefficients.SE(2);
    R2    = mdl.Rsquared.Ordinary;
    kp    = -slope;
    results(m,:) = [kp, se, R2, nnz(fit)];

    % Plot
    figure('Position',[100 100 640 480], 'Color','w')
    ax = axes;
    plot(tA, lnA, 'o', 'MarkerSize',4, 'MarkerFaceColor',[0.2 0.4 0.8], ...
         'MarkerEdgeColor','none')
    hold on
    xf = [0 tfit];
    plot(xf, polyval([slope mdl.Coefficients.Estimate(1)], xf), '-', ...
         'Color',[0.85 0.33 0.1], 'LineWidth',1.8)
    xlabel('Time / s')
    ylabel('ln {\itA}')
    title(sprintf('Mixture %d (Solution %s)', m, soln{m}), 'Color','k')
    set(ax, 'Color','w', 'XColor','k', 'YColor','k', 'LineWidth',1)
    box on
    xlim([0 max(tA)])
    exportgraphics(gcf, fullfile(outdir, sprintf('lnA_mixture%d.png', m)), 'Resolution',300)
    close
end

% Summary table
fprintf('\nMixture  Solution  [SO3^2-]  I      k''/s^-1      SE         R^2     n\n');
for m = 1:8
    fprintf('  %d        %3s      %.2f    %.2f   %.4e   %.1e   %.4f   %d\n', ...
        m, soln{m}, so3(m), I(m), results(m,1), results(m,2), results(m,3), results(m,4));
end
