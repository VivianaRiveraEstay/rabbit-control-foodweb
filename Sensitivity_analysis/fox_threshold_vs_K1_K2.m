function results = fox_threshold_vs_K1_K2(mode)
% FOX_THRESHOLD_VS_K1_K2
% Sensitivity of the fox extinction threshold gamma* to the plant carrying
% capacities K1 (Quillay) and K2 (Vulpia), using the original vivi.m model.
%
%   results = fox_threshold_vs_K1_K2();        % compute/resume + plot
%   results = fox_threshold_vs_K1_K2('plot');  % use saved .mat, plot only
%   results = fox_threshold_vs_K1_K2('reset'); % recompute all + plot
%
% Output:
%   fox_threshold_K1_K2_results.mat
%   fox_threshold_vs_K1_K2.eps
%
% NaN: no positive persistence-to-extinction crossing was found.
% For display ONLY, NaN is replaced by zero if the fox is extinct at ALL
% tested gamma values. Cases with persistence at all gamma remain NaN.

if nargin < 1, mode = 'compute'; end
mode = lower(char(mode));
assert(any(strcmp(mode,{'compute','plot','reset'})), ...
    'Use ''compute'', ''plot'', or ''reset''.');

folder = fileparts(mfilename('fullpath'));
if exist(fullfile(folder,'vivi.m'),'file') == 2
    addpath(folder);
end
cacheFile = fullfile(folder,'fox_threshold_K1_K2_results.mat');
epsFile   = fullfile(folder,'fox_threshold_vs_K1_K2.eps');

%% BASELINE: original parameter order in vivi.m
r1=0.30; K1=1000; a1=0.01; b1=0.02; alpha1=0.01;
r2=0.50; K2=1000; a2=0.025; b2=0.02; alpha2=0.01;
p1=0.03; p2=0.03; c1=0.05; m1=0.15;
q1=0.05; q2=0.05; c2=0.15; m2=0.15;
s1=0.10; s2=0.10; m3=0.15;
Pbase = [r1 K1 a1 b1 alpha1 r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3 0];

%% CARRYING CAPACITY SENSITIVITY RANGES
% Exploratory interval (NOT an empirically established biological range).
% Use strictly positive K values because K is in a denominator in vivi.m.
% Both baseline values K1 = K2 = 1000 are included exactly.
K1_values = linspace(200,2000,19);
K2_values = linspace(200,2000,19);

%% NUMERICAL SETTINGS (same as previous fox threshold analyses)
gamma_values = linspace(0,1,201);
gamma_tolerance = 1e-5;
fox_tolerance = 1e-6;
x0 = [1000 1000 3 20 0.2];
T = 50000;
tspan = [0 linspace(0.9*T,T,101)];
options = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

settings = struct('Pbase',Pbase,'K1_values',K1_values, ...
    'K2_values',K2_values,'gamma_values',gamma_values, ...
    'gamma_tolerance',gamma_tolerance, ...
    'fox_tolerance',fox_tolerance,'x0',x0,'tspan',tspan, ...
    'RelTol',1e-8,'AbsTol',1e-10);

%% LOAD / CALCULATE
if strcmp(mode,'plot')
    assert(exist(cacheFile,'file')==2, ...
        'Missing .mat file. First run fox_threshold_vs_K1_K2().');
    tmp = load(cacheFile,'results','completed');
    results = tmp.results;
    assert(isfield(results,'K1') && isfield(results,'K2'), ...
        'Saved results are incomplete. Run fox_threshold_vs_K1_K2().');
    if isfield(tmp,'completed')
        assert(all(tmp.completed.K1) && all(tmp.completed.K2), ...
            'Some points are not yet computed. Run fox_threshold_vs_K1_K2().');
    end
else
    assert(exist('vivi','file')==2, ...
        'vivi.m not found. Place it in the same folder as this file.');
    results = struct();
    completed = struct();
    paramNames = {'K1','K2'};
    paramValues = {K1_values,K2_values};
    paramIndices = [2 7]; % P(2)=K1, P(7)=K2

    if strcmp(mode,'compute') && exist(cacheFile,'file') == 2
        tmp = load(cacheFile);
        if isfield(tmp,'settings') && isequal(tmp.settings,settings) && ...
                isfield(tmp,'results') && isfield(tmp,'completed')
            results = tmp.results;
            completed = tmp.completed;
            fprintf('Loaded compatible cached results.\n');
        end
    end

    for kGroup = 1:2
        name = paramNames{kGroup};
        values = paramValues{kGroup};
        n = numel(values);
        validSaved = isfield(results,name) && ...
            isfield(completed,name) && ...
            height(results.(name))==n && ...
            numel(completed.(name))==n && ...
            isequal(results.(name).(name),values(:));
        if validSaved
            tab = results.(name);
            done = completed.(name);
            fprintf('Resuming %s: %d/%d completed.\n',name,nnz(done),n);
        else
            tab = table(values(:),nan(n,1),nan(n,1),zeros(n,1), ...
                repmat({''},n,1), ...
                'VariableNames',{name,'gamma_persistence', ...
                'gamma_extinction','n_transitions','status'});
            done = false(n,1);
        end

        fprintf('\n=== Carrying capacity %s ===\n',name);
        for k=1:n
            if done(k), continue; end
            P = Pbase;
            P(paramIndices(kGroup)) = values(k);
            fprintf('%s = %.5f (%d/%d)\n',name,values(k),k,n);

            extinct = false(size(gamma_values));
            for j=1:numel(gamma_values)
                extinct(j) = foxExtinct(gamma_values(j),P,tspan, ...
                    x0,options,fox_tolerance);
            end
            crossings = find(~extinct(1:end-1) & extinct(2:end));
            tab.n_transitions(k) = numel(crossings);
            if all(extinct)
                tab.status{k} = 'Extinct throughout the gamma range';
            elseif isempty(crossings)
                if all(~extinct)
                    tab.status{k} = 'Persists throughout the gamma range';
                else
                    tab.status{k} = 'No persistence-to-extinction crossing detected';
                end
            else
                j = crossings(1);
                lo = gamma_values(j);
                hi = gamma_values(j+1);
                while hi-lo > gamma_tolerance
                    mid = (lo+hi)/2;
                    if foxExtinct(mid,P,tspan,x0,options,fox_tolerance)
                        hi = mid;
                    else
                        lo = mid;
                    end
                end
                tab.gamma_persistence(k) = lo;
                tab.gamma_extinction(k) = hi;
                if extinct(1)
                    tab.status{k} = 'Crossing, but extinct at gamma=0';
                elseif any(~extinct(j+2:end))
                    tab.status{k} = 'Crossing followed by fox reappearance';
                else
                    tab.status{k} = 'Persistence-to-extinction crossing';
                end
            end
            done(k) = true;
            results.(name) = tab;
            completed.(name) = done;
            save(cacheFile,'results','settings','completed');
        end
        results.(name) = tab;
        completed.(name) = done;
        fprintf('\nResults for %s:\n',name);
        disp(tab);
    end
end

%% TWO-PANEL PLOT: VERTICAL LAYOUT (K1 ABOVE K2)
fig = figure('Color','w','Units','centimeters','Position',[2 2 19 25]);
names = {'K1','K2'};
baseVals = [K1 K2];
xranges = {[200 2000],[200 2000]};
for j = 1:2
    ax = subplot(2,1,j); hold(ax,'on');
    thisTable = results.(names{j});
    gammaPlot = thisTable.gamma_extinction;
    for k=1:numel(gammaPlot)
        if isnan(gammaPlot(k)) && strcmp(thisTable.status{k}, ...
                'Extinct throughout the gamma range')
            gammaPlot(k) = 0; % Figure only; keep saved NaN untouched
        end
    end
    plot(ax,thisTable.(names{j}),gammaPlot,'ko-', ...
        'LineWidth',2,'MarkerSize',6,'MarkerFaceColor','k');
    xline(ax,baseVals(j),'r--','LineWidth',1.5);
    xlim(ax,xranges{j});
    xlabel(ax,''); ylabel(ax,'');
    set(ax,'FontSize',30,'FontName','Arial','LineWidth',1.5);
    grid(ax,'on'); box(ax,'on'); hold(ax,'off');
end
set(fig,'PaperPositionMode','auto');
print(fig,epsFile,'-depsc','-painters');
fprintf('\nFigure saved as %s\n',epsFile);
end

function extinct = foxExtinct(gamma,P,tspan,x0,options,fox_tolerance)
P(22) = gamma;
[t,y] = ode45(@(t,y) vivi(t,y,P),tspan,x0,options);
if t(end)<tspan(end) || any(~isfinite(y(:)))
    error('Integration failed for K1=%.6g, K2=%.6g, gamma=%.6g.', ...
        P(2),P(7),gamma);
end
extinct = max(y(2:end,5)) < fox_tolerance;
end
