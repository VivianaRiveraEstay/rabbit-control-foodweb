function results = fox_threshold_vs_m3(mode)
% FOX_THRESHOLD_VS_M3
% Sensitivity of the Culpeo fox extinction threshold gamma* to mortality m3.
% Original five-species model with linear functional responses: vivi.m
%
%   results = fox_threshold_vs_m3();        % calculate (or reuse) and plot
%   results = fox_threshold_vs_m3('plot');  % plot saved results only
%   results = fox_threshold_vs_m3('reset'); % recompute from scratch
%
% Results: fox_threshold_m3_results.mat
% Figure:  fox_threshold_vs_m3.eps
%
% Note: Missing positive thresholds are stored as NaN. Only cases in
% which the fox is extinct for EVERY tested gamma are plotted at zero.

if nargin < 1, mode = 'compute'; end
mode = lower(char(mode));
assert(any(strcmp(mode,{'compute','plot','reset'})), ...
    'Use mode ''compute'', ''plot'' or ''reset''.');

folder = fileparts(mfilename('fullpath'));
if exist(fullfile(folder,'vivi.m'),'file') == 2
    addpath(folder);
end
cacheFile = fullfile(folder,'fox_threshold_m3_results.mat');
epsFile = fullfile(folder,'fox_threshold_vs_m3.eps');

%% Baseline parameters: exact order used in vivi.m (22 entries)
r1=0.3; K1=1000; a1=0.01; b1=0.02; alpha1=0.01;
r2=0.5; K2=1000; a2=0.025; b2=0.02; alpha2=0.01;
p1=0.03; p2=0.03; c1=0.05; m1=0.15;
q1=0.05; q2=0.05; c2=0.15; m2=0.15;
s1=0.10; s2=0.10; m3_base=0.15;
Pbase = [r1 K1 a1 b1 alpha1 r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3_base 0];

%% Numerical settings
% Sweep from m3=0 to 0.50, including baseline m3=0.15 exactly.
m3_values = unique([linspace(0,0.50,26),m3_base]);
gamma_values = linspace(0,1,201);
gamma_tolerance = 1e-5;
fox_tolerance = 1e-6;
x0 = [1000 1000 3 20 0.2];
T = 50000;
tspan = [0 linspace(0.9*T,T,101)];
options = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

% These settings identify a compatible saved numerical analysis.
settings = struct('Pbase',Pbase,'m3_values',m3_values, ...
    'gamma_values',gamma_values,'gamma_tolerance',gamma_tolerance, ...
    'fox_tolerance',fox_tolerance,'x0',x0,'tspan',tspan, ...
    'RelTol',1e-8,'AbsTol',1e-10);

if strcmp(mode,'plot')
    assert(exist(cacheFile,'file')==2, ...
        'No saved .mat results found. Run fox_threshold_vs_m3() first.');
    tmp = load(cacheFile,'results');
    results = tmp.results;
else
    assert(exist('vivi','file')==2, ...
        'vivi.m not found. Place it in the same folder as this function.');
    n = numel(m3_values);
    gamma_persistence = nan(n,1);
    gamma_extinction = nan(n,1);
    n_transitions = zeros(n,1);
    status = repmat({''},n,1);
    completed = false(n,1);

    if strcmp(mode,'compute') && exist(cacheFile,'file')==2
        tmp = load(cacheFile);
        if isfield(tmp,'settings') && isequal(tmp.settings,settings) && ...
                isfield(tmp,'completed') && numel(tmp.completed)==n && ...
                isfield(tmp,'results')
            completed = tmp.completed;
            gamma_persistence = tmp.results.gamma_persistence;
            gamma_extinction = tmp.results.gamma_extinction;
            n_transitions = tmp.results.n_transitions;
            status = tmp.results.status;
            fprintf('Resuming saved analysis: %d/%d completed.\n',nnz(completed),n);
        end
    end

    for k=1:n
        if completed(k), continue; end
        m3 = m3_values(k);
        P = Pbase;
        P(21) = m3; % Fox intrinsic mortality in vivi.m
        fprintf('m3 = %.5f (%d/%d)\n',m3,k,n);

        extinct = false(size(gamma_values));
        for j=1:numel(gamma_values)
            extinct(j) = foxExtinct(gamma_values(j),P,tspan,x0, ...
                                    options,fox_tolerance);
        end
        crossings = find(~extinct(1:end-1) & extinct(2:end));
        n_transitions(k) = numel(crossings);
        if all(extinct)
            status{k} = 'Extinct throughout the gamma range';
        elseif isempty(crossings)
            if all(~extinct)
                status{k} = 'Persists throughout the gamma range';
            else
                status{k} = 'No persistence-to-extinction crossing detected';
            end
        else
            % Refine the FIRST crossing by bisection.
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
            gamma_persistence(k) = lo;
            gamma_extinction(k) = hi;
            if extinct(1)
                status{k} = 'First crossing; fox also extinct at gamma=0';
            elseif any(~extinct(j+2:end))
                status{k} = 'First crossing; fox reappears at larger gamma';
            else
                status{k} = 'Persistence-to-extinction crossing';
            end
        end
        completed(k)=true;
        results = table(m3_values(:),gamma_persistence,gamma_extinction, ...
            n_transitions,status, 'VariableNames', ...
            {'m3','gamma_persistence','gamma_extinction','n_transitions','status'});
        save(cacheFile,'results','settings','completed');
    end
end

fprintf('\nFox extinction threshold sensitivity to m3:\n');
disp(results);

%% Plot from saved or newly computed results, without altering the table.
gamma_plot = results.gamma_extinction;
for k=1:numel(gamma_plot)
    if isnan(gamma_plot(k)) && ...
            strcmp(results.status{k},'Extinct throughout the gamma range')
        gamma_plot(k) = 0;  % Visual convention, NOT a positive threshold
    end
end

fig = figure('Color','w','Units','centimeters','Position',[2 2 18 12]);
ax=axes('Parent',fig);
hold(ax,'on');
plot(ax,results.m3,gamma_plot,'ko-', ...
    'LineWidth',2,'MarkerSize',7,'MarkerFaceColor','k');
xline(ax,m3_base,'r--','LineWidth',1.8);
xlim(ax,[min(results.m3) max(results.m3)]);
xlabel(ax,'');  % No axis titles; retain numerical tick labels.
ylabel(ax,'');
set(ax,'FontSize',30,'FontName','Arial','LineWidth',1.5);
grid(ax,'on'); box(ax,'on'); hold(ax,'off');

fprintf('Exporting EPS...\n');
tic;
set(fig,'PaperPositionMode','auto');
print(fig,epsFile,'-depsc','-painters');
fprintf('Saved %s (%.2f seconds)\n',epsFile,toc);
end

function extinct = foxExtinct(gamma,P,tspan,x0,options,fox_tolerance)
P(22) = gamma; % Rabbit control intensity in vivi.m
[t,y] = ode45(@(t,y) vivi(t,y,P),tspan,x0,options);
if t(end) < tspan(end) || any(~isfinite(y(:)))
    error('Integration failed at m3=%.6g, gamma=%.6g.',P(21),gamma);
end
% Initial condition is output row 1; subsequent outputs cover last 10%.
extinct = max(y(2:end,5)) < fox_tolerance;
end
