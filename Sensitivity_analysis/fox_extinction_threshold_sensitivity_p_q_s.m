function results = fox_extinction_threshold_sensitivity()
% FOX_EXTINCTION_THRESHOLD_SENSITIVITY
% Sensitivity analysis of the fox extinction threshold (gamma*) to
% conversion efficiencies p, q, and s in the original linear model vivi.m.
%
% One parameter group is varied at a time:
%   p1 = p2 = p : native herbivore conversion efficiency
%   q1 = q2 = q : rabbit conversion efficiency
%   s1 = s2 = s : fox conversion efficiency
%
% Produces one figure with three panels and returns three result tables.
%
% Run:
%   results = fox_extinction_threshold_sensitivity();

clc;

% Find vivi.m next to this function (or anywhere on the MATLAB path).
scriptFolder = fileparts(mfilename('fullpath'));
if exist(fullfile(scriptFolder, 'vivi.m'), 'file') == 2
    addpath(scriptFolder);
end
assert(exist('vivi','file') == 2, ...
    'vivi.m not found. Put vivi.m in the same folder as this file.');

%% Baseline parameters (order matches vivi.m; 22 parameters)
r1 = 0.3; K1 = 1000;
r2 = 0.5; K2 = 1000;
a1 = 0.01; a2 = 0.025;
b1 = 0.02; b2 = 0.02;
alpha1 = 0.01; alpha2 = 0.01;
p1 = 0.03; p2 = 0.03;
c1 = 0.05; c2 = 0.15;
m1 = 0.15; m2 = 0.15; m3 = 0.15;
q1 = 0.05; q2 = 0.05;
s1 = 0.10; s2 = 0.10;

Pbase = [r1 K1 a1 b1 alpha1 ...
         r2 K2 a2 b2 alpha2 ...
         p1 p2 c1 m1 ...
         q1 q2 c2 m2 ...
         s1 s2 m3 0];

%% Sensitivity ranges (edit if needed)
p_values = linspace(0.01, 0.06, 11);
q_values = linspace(0.01, 0.06, 11);
s_values = linspace(0.05, 0.15, 11);

gamma_values = linspace(0, 1, 201);
gamma_tolerance = 1e-5;
fox_tolerance = 1e-6;

initialState = [1000 1000 3 20 0.2];  % [U V X Y Z]
T = 50000;
timePoints = [0 linspace(0.9*T, T, 101)];
odeOptions = odeset('RelTol',1e-8, ...
                    'AbsTol',1e-10, ...
                    'NonNegative',1:5);

names = {'p','q','s'};
values = {p_values, q_values, s_values};
positions = {[11 12], [15 16], [19 20]};
baseline = [p1 q1 s1];

results = struct();

%% Calculate the three sweeps
for group = 1:3
    name = names{group};
    parameterValues = values{group};
    idx = positions{group};
    n = numel(parameterValues);

    lowerThreshold = nan(n,1);
    upperThreshold = nan(n,1);
    transitionsCount = zeros(n,1);
    status = cell(n,1);

    fprintf('\n=== Conversion efficiency %s ===\n', name);
    for k = 1:n
        currentValue = parameterValues(k);
        P = Pbase;
        P(idx) = currentValue;

        fprintf('%s1=%s2=%.4f (%d/%d)\n',name,name,currentValue,k,n);

        extinct = false(size(gamma_values));
        for j = 1:numel(gamma_values)
            extinct(j) = isFoxExtinct(gamma_values(j), P, ...
                timePoints, initialState, odeOptions, fox_tolerance);
        end

        crossings = find(~extinct(1:end-1) & extinct(2:end));
        transitionsCount(k) = numel(crossings);

        if all(extinct)
            status{k} = 'Extinct for all tested gamma values';
        elseif isempty(crossings)
            if any(extinct)
                status{k} = 'No persistence-to-extinction crossing';
            else
                status{k} = 'Persists for all tested gamma values';
            end
        else
            % Refine the first persistence-to-extinction crossing.
            j = crossings(1);
            lo = gamma_values(j);
            hi = gamma_values(j+1);

            while hi - lo > gamma_tolerance
                mid = (lo + hi)/2;
                if isFoxExtinct(mid, P, timePoints, initialState, ...
                        odeOptions, fox_tolerance)
                    hi = mid;
                else
                    lo = mid;
                end
            end

            lowerThreshold(k) = lo;
            upperThreshold(k) = hi;

            if extinct(1)
                status{k} = 'First crossing; extinction also occurs at gamma=0';
            elseif any(~extinct(j+2:end))
                status{k} = 'First crossing; fox reappears at higher gamma';
            else
                status{k} = 'Persistence-to-extinction crossing';
            end
        end
    end

    results.(name) = table(parameterValues(:), lowerThreshold, ...
        upperThreshold, transitionsCount, status, ...
        'VariableNames',{name, 'gamma_persistence', ...
                         'gamma_extinction', 'n_transitions', 'status'});

    fprintf('\nResults for %s:\n', name);
    disp(results.(name));
end

%% Plot all three results in a single figure
figure('Color','w','Position',[100 100 1500 430]);

for group = 1:3
    name = names{group};
    parameterValues = values{group};
    gammaStar = results.(name).gamma_extinction;

    subplot(1,3,group);
    hold on;
    plot(parameterValues, gammaStar, 'ko-', ...
         'LineWidth',2,'MarkerSize',6,'MarkerFaceColor','k');

    % Mark the baseline parameter value without inventing a threshold.
    xline(baseline(group), 'r--', 'LineWidth',1.4);

    xlabel(['Conversion efficiency, ' name], 'FontSize',14);
    ylabel('Estimated extinction threshold, \gamma^*','FontSize',14);
    set(gca,'FontSize',12,'LineWidth',1.1);
    xlim([parameterValues(1) parameterValues(end)]);
    grid on;
    box on;
    hold off;
end

% Uncomment to export the figure:
% exportgraphics(gcf, 'fox_threshold_sensitivity_p_q_s.png', 'Resolution', 300);

end

function extinct = isFoxExtinct(gamma, P, timePoints, initialState, ...
                                odeOptions, foxTolerance)
P(22) = gamma;
[t, y] = ode45(@(t,y) vivi(t,y,P), timePoints, initialState, odeOptions);

if t(end) < timePoints(end) || any(~isfinite(y(:)))
    error('Incomplete numerical integration at gamma = %.6g.',gamma);
end

% The first output row is t=0. The remaining rows sample the final 10%.
extinct = max(y(2:end,5)) < foxTolerance;
end
