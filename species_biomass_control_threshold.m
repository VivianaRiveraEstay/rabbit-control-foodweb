clc
close all
clear
tic

format long

%% FINAL SPECIES BIOMASS ACROSS RABBIT CONTROL INTENSITY
%
% This script evaluates the final biomass of each species as a function
% of European rabbit control intensity (gamma).
%
% For each value of gamma, the food-web model defined in vivi.m is
% numerically integrated and the final biomass of each species is recorded.
%
% The vertical dashed line indicates the control threshold gamma* = 0.165,
% associated with a qualitative transition in the long-term ecological
% outcome.
%
% State variables:
%   U : Native plant resource (Quillaja saponaria)
%   V : Invasive plant resource (Vulpia spp.)
%   X : Native herbivore (Octodon degus)
%   Y : Invasive herbivore (Oryctolagus cuniculus)
%   Z : Native top predator (Lycalopex culpaeus)


%% FIXED MODEL PARAMETERS

% Native plant resource: Quillay
r1 = 0.3;          % Intrinsic growth rate
K1 = 1000;         % Carrying capacity

% Invasive plant resource: Vulpia
r2 = 0.5;          % Intrinsic growth rate
K2 = 1000;         % Carrying capacity

% Native herbivore consumption rates
% The parameters a1 and a2 are defined below for the selected case.

% European rabbit consumption rates
b1 = 0.02;         % Rabbit consumption rate on Quillay
b2 = 0.02;         % Rabbit consumption rate on Vulpia

% Interspecific competition between plant resources
alpha1 = 0.01;     % Effect of Vulpia on Quillay
alpha2 = 0.01;     % Effect of Quillay on Vulpia

% Native herbivore conversion efficiencies
p1 = 0.03;         % Conversion efficiency from Quillay biomass
p2 = 0.03;         % Conversion efficiency from Vulpia biomass

% Culpeo fox predation rates
c1 = 0.05;         % Predation rate on Degu
c2 = 0.15;         % Predation rate on European rabbit

% Mortality rates
m1 = 0.15;         % Degu mortality rate
m2 = 0.15;         % European rabbit mortality rate
m3 = 0.15;         % Culpeo fox mortality rate

% European rabbit conversion efficiencies
q1 = 0.05;         % Conversion efficiency from Quillay biomass
q2 = 0.05;         % Conversion efficiency from Vulpia biomass

% Culpeo fox conversion efficiencies
s1 = 0.1;          % Conversion efficiency from Degu biomass
s2 = 0.1;          % Conversion efficiency from rabbit biomass


%% INITIAL CONDITIONS AND NUMERICAL SETTINGS

% Initial state:
% [U V X Y Z]
x0 = [1000 1000 3 20 0.2];

% Simulation time
tspan = [0 50000];

% Effective extinction threshold
umbral = 1e-6;

% ODE solver settings
options = odeset( ...
    'RelTol', 1e-8, ...
    'AbsTol', 1e-10);


%% RABBIT CONTROL GRADIENT

% Number of gamma values
Ng = 201;

% Rabbit control intensity
gamma_vals = linspace(0, 1, Ng);


%% NATIVE HERBIVORE CONSUMPTION-RATE CASE

% Each row represents one combination:
%
% [a1, a2]
%
% where:
%   a1 = Degu consumption rate on Quillay
%   a2 = Degu consumption rate on Vulpia

casos = [
    0.01  0.025
];

nCasos = size(casos, 1);


%% MATRICES FOR FINAL BIOMASS VALUES

% Rows correspond to gamma values.
% Columns correspond to parameter cases.

U  = NaN(Ng, nCasos);     % Quillay
V  = NaN(Ng, nCasos);     % Vulpia
X  = NaN(Ng, nCasos);     % Degu
Y  = NaN(Ng, nCasos);     % European rabbit
Zz = NaN(Ng, nCasos);     % Culpeo fox


%% PARAMETER SWEEP OVER CONTROL INTENSITY

for c = 1:nCasos

    % Native herbivore consumption rates for the selected case
    a1 = casos(c,1);
    a2 = casos(c,2);

    for g = 1:Ng

        gamma = gamma_vals(g);

        % Parameter vector used by vivi.m:
        %
        % [r1 K1 a1 b1 alpha1 ...
        %  r2 K2 a2 b2 alpha2 ...
        %  p1 p2 c1 m1 ...
        %  q1 q2 c2 m2 ...
        %  s1 s2 m3 gamma]

        P = [r1 K1 a1 b1 alpha1 ...
             r2 K2 a2 b2 alpha2 ...
             p1 p2 c1 m1 ...
             q1 q2 c2 m2 ...
             s1 s2 m3 gamma];

        try

            % Solve the ODE system
            [~, Yv] = ode45( ...
                @(t,Y) vivi(t,Y,P), ...
                tspan, ...
                x0, ...
                options);

            % Final biomass values
            uF = Yv(end,1);
            vF = Yv(end,2);
            xF = Yv(end,3);
            yF = Yv(end,4);
            zF = Yv(end,5);

        catch

            % If the numerical solver fails, NaN values are retained.
            % This produces a gap in the corresponding curve.
            uF = NaN;
            vF = NaN;
            xF = NaN;
            yF = NaN;
            zF = NaN;

        end


        %% APPLY EFFECTIVE EXTINCTION THRESHOLD

        if ~isnan(uF) && uF < umbral
            uF = 0;
        end

        if ~isnan(vF) && vF < umbral
            vF = 0;
        end

        if ~isnan(xF) && xF < umbral
            xF = 0;
        end

        if ~isnan(yF) && yF < umbral
            yF = 0;
        end

        if ~isnan(zF) && zF < umbral
            zF = 0;
        end


        %% STORE FINAL BIOMASS VALUES

        U(g,c)  = uF;
        V(g,c)  = vF;
        X(g,c)  = xF;
        Y(g,c)  = yF;
        Zz(g,c) = zF;

    end
end


%% PLOT FINAL SPECIES BIOMASS AND CONTROL THRESHOLD

% Graphical settings
lineStyles = {'-', '--', ':'};

fs = 30;          % Font size
lw = 3;           % Line width

% Control threshold
gamma_threshold = 0.165;


%% QUILLAY

figure( ...
    'Name', 'Quillay (U) vs gamma', ...
    'Color', 'w', ...
    'Units', 'normalized', ...
    'Position', [0.05 0.55 0.4 0.35]);

hold on

for c = 1:nCasos

    plot( ...
        gamma_vals, ...
        U(:,c), ...
        lineStyles{c}, ...
        'Color', 'k', ...
        'LineWidth', lw);

end

xline( ...
    gamma_threshold, ...
    'r--', ...
    'LineWidth', 3);

ylim([0 400])

grid on
box on

xlabel('Control intensity, \gamma', ...
    'FontSize', fs);

ylabel('Final biomass of Quillay (U)', ...
    'FontSize', fs);

set(gca, ...
    'FontSize', fs, ...
    'LineWidth', 1.5)

hold off


%% VULPIA

figure( ...
    'Name', 'Vulpia (V) vs gamma', ...
    'Color', 'w', ...
    'Units', 'normalized', ...
    'Position', [0.55 0.55 0.4 0.35]);

hold on

for c = 1:nCasos

    plot( ...
        gamma_vals, ...
        V(:,c), ...
        lineStyles{c}, ...
        'Color', 'k', ...
        'LineWidth', lw);

end

xline( ...
    gamma_threshold, ...
    'r--', ...
    'LineWidth', 3);

ylim([0 400])

grid on
box on

xlabel('Control intensity, \gamma', ...
    'FontSize', fs);

ylabel('Final biomass of Vulpia (V)', ...
    'FontSize', fs);

set(gca, ...
    'FontSize', fs, ...
    'LineWidth', 1.5)

hold off


%% DEGU

figure( ...
    'Name', 'Degu (X) vs gamma', ...
    'Color', 'w', ...
    'Units', 'normalized', ...
    'Position', [0.05 0.1 0.4 0.35]);

hold on

for c = 1:nCasos

    plot( ...
        gamma_vals, ...
        X(:,c), ...
        lineStyles{c}, ...
        'Color', 'k', ...
        'LineWidth', lw);

end

xline( ...
    gamma_threshold, ...
    'r--', ...
    'LineWidth', 3);

ylim([0 20])

grid on
box on

xlabel('Control intensity, \gamma', ...
    'FontSize', fs);

ylabel('Final biomass of Degu (X)', ...
    'FontSize', fs);

set(gca, ...
    'FontSize', fs, ...
    'LineWidth', 1.5)

hold off


%% EUROPEAN RABBIT

figure( ...
    'Name', 'European rabbit (Y) vs gamma', ...
    'Color', 'w', ...
    'Units', 'normalized', ...
    'Position', [0.55 0.1 0.4 0.35]);

hold on

for c = 1:nCasos

    plot( ...
        gamma_vals, ...
        Y(:,c), ...
        lineStyles{c}, ...
        'Color', 'k', ...
        'LineWidth', lw);

end

xline( ...
    gamma_threshold, ...
    'r--', ...
    'LineWidth', 3);

ylim([0 10])

grid on
box on

xlabel('Control intensity, \gamma', ...
    'FontSize', fs);

ylabel('Final biomass of European rabbit (Y)', ...
    'FontSize', fs);

set(gca, ...
    'FontSize', fs, ...
    'LineWidth', 1.5)

hold off


%% CULPEO FOX

figure( ...
    'Name', 'Culpeo fox (Z) vs gamma', ...
    'Color', 'w', ...
    'Units', 'normalized', ...
    'Position', [0.3 0.02 0.4 0.25]);

hold on

for c = 1:nCasos

    plot( ...
        gamma_vals, ...
        Zz(:,c), ...
        lineStyles{c}, ...
        'Color', 'k', ...
        'LineWidth', lw);

end

xline( ...
    gamma_threshold, ...
    'r--', ...
    'LineWidth', 3);

ylim([0 5])

grid on
box on

xlabel('Control intensity, \gamma', ...
    'FontSize', fs);

ylabel('Final biomass of Culpeo fox (Z)', ...
    'FontSize', fs);

set(gca, ...
    'FontSize', fs, ...
    'LineWidth', 1.5)

hold off


%% COMPUTATION TIME

tiempo_transcurrido = toc;

fprintf( ...
    '\nTotal computation time: %.2f seconds.\n', ...
    tiempo_transcurrido);

