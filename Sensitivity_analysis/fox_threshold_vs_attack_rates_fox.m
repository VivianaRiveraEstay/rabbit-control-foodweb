function results = fox_threshold_vs_attack_rates(mode)
% FOX_THRESHOLD_VS_ATTACK_RATES
% Sensitivity of the fox extinction threshold to attack rates c1 and c2.
% Uses the original linear functional response model (vivi.m).
%
% Default: calculate (or load cached) results and plot two panels.
%   results = fox_threshold_vs_attack_rates();
%
% Plot only, without solving any ODEs again:
%   results = fox_threshold_vs_attack_rates('plot');
%
% Sweep: c1 in [0, 0.07], c2 in [0, 0.7]. The other attack rate
% remains fixed at its baseline value in each sweep.
%
% Numerical extinction: max Z(t) in the last 10 percent of simulation
% is smaller than 1e-6. A NaN does NOT mean gamma*=0: no crossing
% was detected in the tested gamma range.

if nargin < 1
    mode = 'compute';
end

folder = fileparts(mfilename('fullpath'));
if exist(fullfile(folder,'vivi.m'),'file') == 2
    addpath(folder);
end
cacheFile = fullfile(folder,'fox_threshold_attack_rates_results.mat');

%% Baseline parameters in exact order required by vivi.m
r1=0.3; K1=1000; a1=0.01; b1=0.02; alpha1=0.01;
r2=0.5; K2=1000; a2=0.025; b2=0.02; alpha2=0.01;
p1=0.03; p2=0.03; c1=0.05; m1=0.15;
q1=0.05; q2=0.05; c2=0.15; m2=0.15;
s1=0.1; s2=0.1; m3=0.15;
Pbase = [r1 K1 a1 b1 alpha1 r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3 0];

%% Ranges and numerical settings
c1_values = linspace(0,0.07,15);
c2_values = linspace(0,0.70,15);
gamma_values = linspace(0,1,201);
gamma_tolerance = 1e-5;
fox_tolerance = 1e-6;
x0 = [1000 1000 3 20 0.2];
T = 50000;
tspan = [0 linspace(0.9*T,T,101)];
options = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

if strcmpi(mode,'plot')
    assert(exist(cacheFile,'file')==2, ...
        'Results file not found. Run fox_threshold_vs_attack_rates() first.');
    tmp = load(cacheFile,'results');
    results = tmp.results;
else
    assert(exist('vivi','file')==2, ...
        'vivi.m not found. Put it in the same folder as this file.');

    % Reuse previously calculated results when the saved settings agree.
    settings = struct('Pbase',Pbase,'c1_values',c1_values, ...
        'c2_values',c2_values,'gamma_values',gamma_values, ...
        'gamma_tolerance',gamma_tolerance,'fox_tolerance',fox_tolerance, ...
        'x0',x0,'tspan',tspan);
    results = struct();
    if exist(cacheFile,'file')==2
        tmp = load(cacheFile);
        if isfield(tmp,'settings') && isequal(tmp.settings,settings) ...
                && isfield(tmp,'results')
            results = tmp.results;
            fprintf('Loaded compatible saved results.\n');
        else
            fprintf('Saved settings differ; recalculating.\n');
        end
    end

    names = {'c1','c2'};
    grids = {c1_values,c2_values};
    indices = [13 17];

    for group = 1:2
        name = names{group};
        paramValues = grids{group};
        if isfield(results,name) && height(results.(name))==numel(paramValues)
            fprintf('Using cached results for %s.\n',name);
            continue;
        end

        n = numel(paramValues);
        gamma_persistence = nan(n,1);
        gamma_extinction = nan(n,1);
        n_transitions = zeros(n,1);
        status = cell(n,1);
        fprintf('\n=== Attack rate %s ===\n',name);

        for k = 1:n
            P = Pbase;
            P(indices(group)) = paramValues(k);
            fprintf('%s = %.4f (%d/%d)\n',name,paramValues(k),k,n);

            extinct = false(size(gamma_values));
            for j = 1:numel(gamma_values)
                extinct(j) = foxIsExtinct(gamma_values(j),P,tspan,x0, ...
                    options,fox_tolerance);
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
                j = transitions(1); % First persistence-to-extinction crossing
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

        results.(name) = table(paramValues(:),gamma_persistence, ...
            gamma_extinction,n_transitions,status, ...
            'VariableNames',{name,'gamma_persistence', ...
                'gamma_extinction','n_transitions','status'});
        save(cacheFile,'results','settings');
        fprintf('Saved results for %s to %s\n',name,cacheFile);
        disp(results.(name));
    end
end

%% Plot (no ODE solving in this section)
assert(isfield(results,'c1') && isfield(results,'c2'), ...
    'Both c1 and c2 results must be available to create the figure.');
fig = figure('Color','w','Units','centimeters', ...
             'Position',[2 2 28 12]);
plots = {results.c1,results.c2};
paramNames = {'c1','c2'};
baseValues = [c1 c2];
xranges = {[0 0.07],[0 0.7]};
for j = 1:2
    ax = subplot(1,2,j);
    hold(ax,'on');
    thisTable = plots{j};
    gammaStar = thisTable.gamma_extinction;

    % Display zero when the fox is already extinct at all tested gamma.
    % Preserve NaN in the stored results for all other missing crossings.
    for k = 1:numel(gammaStar)
        if isnan(gammaStar(k)) && ...
                strcmp(thisTable.status{k}, ...
                'Extinct throughout the gamma range')
            gammaStar(k) = 0;
        end
    end

    plot(ax,thisTable.(paramNames{j}),gammaStar, ...
        'ko-','LineWidth',2,'MarkerSize',6,'MarkerFaceColor','k');
    xline(ax,baseValues(j),'r--','LineWidth',1.5);
    xlim(ax,xranges{j});
    xlabel(ax,'');
    ylabel(ax,'');
    set(ax,'FontSize',30,'LineWidth',1.5,'FontName','Arial');
    grid(ax,'on');
    box(ax,'on');
    hold(ax,'off');
end

% EPS export is vectorial; no bitmap resolution setting is needed.
epsFile = fullfile(folder,'fox_threshold_attack_rates_c1_c2.eps');
set(fig,'PaperPositionMode','auto');
fprintf('Exporting EPS...\n');
tic;
print(fig,epsFile,'-depsc','-painters');
fprintf('Saved %s (%.2f seconds)\n',epsFile,toc);
end

function extinct = foxIsExtinct(gamma,P,tspan,x0,options,threshold)
P(22) = gamma;
[t,y] = ode45(@(t,y) vivi(t,y,P),tspan,x0,options);
if t(end) < tspan(end) || any(~isfinite(y(:)))
    error('Numerical integration failed for gamma=%.6g',gamma);
end
extinct = max(y(2:end,5)) < threshold;
end
