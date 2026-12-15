function results = fox_threshold_vs_alpha1_alpha2(mode)
% FOX_THRESHOLD_VS_ALPHA1_ALPHA2
% Sensitivity of the fox extinction threshold gamma* to plant competition
% coefficients alpha1 and alpha2 in [0, 0.1], using vivi.m.
%
% Vertical layout:
%   - Top panel:    gamma* vs alpha1
%   - Bottom panel: gamma* vs alpha2
%
% Run full analysis:
%   results = fox_threshold_vs_alpha1_alpha2();
%
% Plot only from saved results:
%   results = fox_threshold_vs_alpha1_alpha2('plot');
%
% Force recomputation:
%   results = fox_threshold_vs_alpha1_alpha2('reset');

if nargin < 1
    mode = 'compute';
end

folder = fileparts(mfilename('fullpath'));

if exist(fullfile(folder,'vivi.m'),'file') == 2
    addpath(folder);
end

cacheFile = fullfile(folder,'fox_threshold_alpha1_alpha2_results.mat');

%% BASELINE PARAMETERS

r1 = 0.3; K1 = 1000;
r2 = 0.5; K2 = 1000;

a1 = 0.01; a2 = 0.025;
b1 = 0.02; b2 = 0.02;

alpha1 = 0.01;
alpha2 = 0.01;

p1 = 0.03; p2 = 0.03;
q1 = 0.05; q2 = 0.05;
s1 = 0.10; s2 = 0.10;

c1 = 0.05;
c2 = 0.15;

m1 = 0.15;
m2 = 0.15;
m3 = 0.15;

% Parameter vector for vivi.m
Pbase = [r1 K1 a1 b1 alpha1 ...
         r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 ...
         q1 q2 c2 m2 ...
         s1 s2 m3 0];

%% PARAMETER RANGES

% Exploratory ranges (not literature-derived bounds).
% Both grids include the baseline 0.01.
alpha1_values = linspace(0,0.10,21);
alpha2_values = linspace(0,0.10,21);

gamma_values = linspace(0,1,201);

gamma_tolerance = 1e-5;
fox_tolerance = 1e-6;

x0 = [1000 1000 3 20 0.2];
T = 50000;
tspan = [0 linspace(0.9*T,T,101)];

options = odeset( ...
    'RelTol',1e-8, ...
    'AbsTol',1e-10, ...
    'NonNegative',1:5);

settings = struct( ...
    'alpha1_values', alpha1_values, ...
    'alpha2_values', alpha2_values, ...
    'gamma_values', gamma_values, ...
    'gamma_tolerance', gamma_tolerance, ...
    'fox_tolerance', fox_tolerance, ...
    'x0', x0, ...
    'tspan', tspan, ...
    'Pbase', Pbase);

%% LOAD OR COMPUTE

if strcmpi(mode,'plot')
    assert(exist(cacheFile,'file') == 2, ...
        'Saved results file not found.');
    tmp = load(cacheFile);
    assert(isfield(tmp,'settings') && isequal(tmp.settings,settings), ...
        'Saved results correspond to a different range. Run with mode reset.');
    assert(isfield(tmp,'results'), 'Saved results are missing.');
    results = tmp.results;
    fprintf('Previously saved results loaded.\n');

else
    assert(exist('vivi','file') == 2, ...
        'vivi.m not found. Put vivi.m in the same folder.');

    if strcmpi(mode,'reset')
        if exist(cacheFile,'file') == 2
            delete(cacheFile);
        end
        results = struct();
    elseif exist(cacheFile,'file') == 2
        tmp = load(cacheFile);
        if isfield(tmp,'settings') && isequal(tmp.settings,settings) ...
                && isfield(tmp,'results')
            results = tmp.results;
            fprintf('Loaded compatible saved results.\n');
        else
            results = struct();
        end
    else
        results = struct();
    end

    names = {'alpha1','alpha2'};
    grids = {alpha1_values, alpha2_values};
    indices = [5 10]; % alpha1 = P(5), alpha2 = P(10)

    for group = 1:2
        name = names{group};
        paramValues = grids{group};

        if isfield(results,name) && height(results.(name)) == numel(paramValues)
            fprintf('Using saved results for %s.\n',name);
            continue;
        end

        n = numel(paramValues);
        gamma_persistence = nan(n,1);
        gamma_extinction = nan(n,1);
        n_transitions = zeros(n,1);
        status = cell(n,1);

        fprintf('\n=== Competition coefficient %s ===\n',name);

        for k = 1:n
            P = Pbase;
            P(indices(group)) = paramValues(k);

            fprintf('%s = %.4f (%d/%d)\n',name,paramValues(k),k,n);

            extinct = false(size(gamma_values));

            for j = 1:numel(gamma_values)
                extinct(j) = foxIsExtinct( ...
                    gamma_values(j),P,tspan,x0,options,fox_tolerance);
            end

            transitions = find(~extinct(1:end-1) & extinct(2:end));
            n_transitions(k) = numel(transitions);

            if all(extinct)
                status{k} = 'Extinct throughout the gamma range';

            elseif isempty(transitions)
                if any(extinct)
                    status{k} = 'No persistence-to-extinction crossing detected';
                else
                    status{k} = 'Persists throughout the gamma range';
                end

            else
                j = transitions(1);
                lo = gamma_values(j);
                hi = gamma_values(j+1);

                while hi-lo > gamma_tolerance
                    mid = (lo+hi)/2;

                    if foxIsExtinct(mid,P,tspan,x0,options,fox_tolerance)
                        hi = mid;
                    else
                        lo = mid;
                    end
                end

                gamma_persistence(k) = lo;
                gamma_extinction(k) = hi;

                if extinct(1)
                    status{k} = 'Crossing, but also extinct at gamma=0';
                elseif any(~extinct(j+2:end))
                    status{k} = 'Crossing followed by fox reappearance';
                else
                    status{k} = 'Persistence-to-extinction crossing';
                end
            end
        end

        results.(name) = table( ...
            paramValues(:), ...
            gamma_persistence, ...
            gamma_extinction, ...
            n_transitions, ...
            status, ...
            'VariableNames', ...
            {name,'gamma_persistence','gamma_extinction', ...
             'n_transitions','status'});

        save(cacheFile,'results','settings');
        fprintf('Saved results for %s to %s\n',name,cacheFile);
        disp(results.(name));
    end
end

%% PLOT: VERTICAL LAYOUT

assert(isfield(results,'alpha1') && isfield(results,'alpha2'), ...
    'Both alpha1 and alpha2 results must be available.');

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 19 25]);

names = {'alpha1','alpha2'};
baseVals = [alpha1 alpha2];
xlimits = {[0 0.10],[0 0.10]};

for j = 1:2
    ax = subplot(2,1,j);
    hold(ax,'on');

    thisTable = results.(names{j});
    gammaPlot = thisTable.gamma_extinction;

    % Replace NaN with zero only for plotting when the fox is extinct
    % throughout the entire gamma range.
    for k = 1:numel(gammaPlot)
        if isnan(gammaPlot(k)) && ...
           strcmp(thisTable.status{k}, ...
           'Extinct throughout the gamma range')
            gammaPlot(k) = 0;
        end
    end

    plot(ax,thisTable.(names{j}),gammaPlot, ...
        'ko-','LineWidth',2,'MarkerSize',6,'MarkerFaceColor','k');

    xline(ax,baseVals(j),'r--','LineWidth',1.5);

    xlim(ax,xlimits{j});

    xlabel(ax,'');
    ylabel(ax,'');

    set(ax,'FontSize',30, ...
        'FontName','Arial', ...
        'LineWidth',1.5);

    grid(ax,'on');
    box(ax,'on');
    hold(ax,'off');
end

%% EXPORT EPS
epsFile = fullfile(folder,'fox_threshold_vs_alpha1_alpha2.eps');

set(fig,'PaperPositionMode','auto');
fprintf('Exporting EPS...\n');
tic;
print(fig,epsFile,'-depsc','-painters');
fprintf('Saved %s (%.2f seconds)\n',epsFile,toc);

end

%% AUXILIARY FUNCTION
function extinct = foxIsExtinct(gamma,P,tspan,x0,options,threshold)

P(22) = gamma;

[t,y] = ode45(@(t,y) vivi(t,y,P),tspan,x0,options);

if t(end) < tspan(end) || any(~isfinite(y(:)))
    error('Numerical integration failed for gamma = %.6g',gamma);
end

extinct = max(y(2:end,5)) < threshold;

end
