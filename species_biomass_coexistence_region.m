clc
close all
clear
tic

format long

%% SPECIES BIOMASS WITHIN THE COEXISTENCE REGION
%
% This script evaluates the final biomass of each species within the
% full-coexistence region of the food-web model.
%
% The native herbivore consumption rates a1 and a2 are varied across
% a two-dimensional parameter space for different values of European
% rabbit control intensity (gamma).
%
% For each parameter combination, the model defined in vivi.m is
% numerically integrated.
%
% Final biomass values are retained only when all five species persist.
% If at least one species falls below the persistence threshold, the
% entire parameter combination is assigned NaN and is subsequently shown
% as a non-coexistence region in the figures.
%
% State variables:
%   U : Native plant resource (Quillaja saponaria)
%   V : Invasive plant resource (Vulpia spp.)
%   X : Native herbivore (Octodon degus)
%   Y : Invasive herbivore (Oryctolagus cuniculus)
%   Z : Native top predator (Lycalopex culpaeus)


%% MODEL PARAMETERS

% Native plant resource: Quillay
r1 = 0.3;          % Intrinsic growth rate
K1 = 1000;         % Carrying capacity

% Degu consumption rate on Quillay
a1_start = 0.0;
a1_end   = 0.03;

% Invasive plant resource: Vulpia
r2 = 0.5;          % Intrinsic growth rate
K2 = 1000;         % Carrying capacity

% Degu consumption rate on Vulpia
a2_start = 0.0;
a2_end   = 0.03;

% European rabbit consumption rates
b1 = 0.02;         % Rabbit consumption rate on Quillay
b2 = 0.02;         % Rabbit consumption rate on Vulpia

% Interspecific competition between plant resources
alpha1 = 0.01;     % Effect of Vulpia on Quillay
alpha2 = 0.01;     % Effect of Quillay on Vulpia

% Degu conversion efficiencies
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


%% RABBIT CONTROL INTENSITY

gamma_vals = [0 0.25 0.5 0.75];

ng = numel(gamma_vals);


%% INITIAL CONDITIONS AND NUMERICAL SETTINGS

% Initial state:
% [U V X Y Z]

x1 = 1000;         % Quillay
x2 = 1000;         % Vulpia
x3 = 3;            % Degu
x4 = 20;           % European rabbit
x5 = 0.2;          % Culpeo fox

x0 = [x1 x2 x3 x4 x5];

% Simulation time
tspan = [0 50000];

% Effective extinction threshold
umbral = 1e-6;

% ODE solver settings
options = odeset( ...
    'RelTol', 1e-8, ...
    'AbsTol', 1e-10);


%% PARAMETER SWEEP OVER a1 AND a2

% Resolution of the parameter space
part1 = 200;
part2 = 200;

% Native herbivore consumption rates
a1 = linspace(a1_start, a1_end, part1);
a2 = linspace(a2_start, a2_end, part2);

n1 = numel(a1);
n2 = numel(a2);


%% MATRICES FOR FINAL SPECIES BIOMASS

% One matrix is stored for each value of gamma.

U  = cell(ng,1);       % Quillay
V  = cell(ng,1);       % Vulpia
X  = cell(ng,1);       % Degu
Yc = cell(ng,1);       % European rabbit
Z  = cell(ng,1);       % Culpeo fox


%% PARAMETER SWEEP

for k = 1:ng

    gamma = gamma_vals(k);

    % Temporary matrices for the current gamma value
    Uk = zeros(n1,n2);
    Vk = zeros(n1,n2);
    Xk = zeros(n1,n2);
    Yk = zeros(n1,n2);
    Zk = zeros(n1,n2);

    for i = 1:n1

        for j = 1:n2

            % Parameter vector used by vivi.m:
            %
            % [r1 K1 a1 b1 alpha1 ...
            %  r2 K2 a2 b2 alpha2 ...
            %  p1 p2 c1 m1 ...
            %  q1 q2 c2 m2 ...
            %  s1 s2 m3 gamma]

            P = [r1 K1 a1(i) b1 alpha1 ...
                 r2 K2 a2(j) b2 alpha2 ...
                 p1 p2 c1 m1 ...
                 q1 q2 c2 m2 ...
                 s1 s2 m3 gamma];


            %% SOLVE MODEL

            try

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

                % If the numerical solver fails, assign NaN.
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


            %% RETAIN ONLY FULL-COEXISTENCE OUTCOMES

            % If at least one species is effectively extinct,
            % remove the complete parameter combination from
            % the coexistence region.

            if any([uF vF xF yF zF] == 0)

                uF = NaN;
                vF = NaN;
                xF = NaN;
                yF = NaN;
                zF = NaN;

            end


            %% STORE FINAL BIOMASS VALUES

            Uk(i,j) = uF;
            Vk(i,j) = vF;
            Xk(i,j) = xF;
            Yk(i,j) = yF;
            Zk(i,j) = zF;

        end

    end


    %% STORE MATRICES FOR CURRENT gamma

    U{k}  = Uk;
    V{k}  = Vk;
    X{k}  = Xk;
    Yc{k} = Yk;
    Z{k}  = Zk;

end


%% GLOBAL BIOMASS SCALES

% Determine the minimum and maximum positive biomass values across
% all gamma values for each species.

[cmin_U, cmax_U] = clim_pos(U);
[cmin_V, cmax_V] = clim_pos(V);
[cmin_X, cmax_X] = clim_pos(X);
[cmin_Y, cmax_Y] = clim_pos(Yc);
[cmin_Z, cmax_Z] = clim_pos(Z);


%% PARAMETER-SPACE GRID

[A1, A2] = meshgrid(a1, a2);


%% 3D SPECIES BIOMASS WITHIN THE COEXISTENCE REGION

% Each horizontal plane corresponds to one value of gamma.
%
% Colored regions:
%   All five species coexist.
%
% Gray regions:
%   At least one species does not persist.

plotSpeciesPlanes3D_gray( ...
    'Quillay biomass within coexistence region', ...
    A1, A2, U, ...
    gamma_vals, ...
    [cmin_U, max(1e-12,cmax_U)], ...
    'Quillay (U)');

plotSpeciesPlanes3D_gray( ...
    'Vulpia biomass within coexistence region', ...
    A1, A2, V, ...
    gamma_vals, ...
    [cmin_V, max(1e-12,cmax_V)], ...
    'Vulpia (V)');

plotSpeciesPlanes3D_gray( ...
    'Degu biomass within coexistence region', ...
    A1, A2, X, ...
    gamma_vals, ...
    [cmin_X, max(1e-12,cmax_X)], ...
    'Degu (X)');

plotSpeciesPlanes3D_gray( ...
    'European rabbit biomass within coexistence region', ...
    A1, A2, Yc, ...
    gamma_vals, ...
    [cmin_Y, max(1e-12,cmax_Y)], ...
    'European rabbit (Y)');

plotSpeciesPlanes3D_gray( ...
    'Culpeo fox biomass within coexistence region', ...
    A1, A2, Z, ...
    gamma_vals, ...
    [cmin_Z, max(1e-12,cmax_Z)], ...
    'Culpeo fox (Z)');


%% COMPUTATION TIME

tiempo_transcurrido = toc;

fprintf( ...
    '\nTotal computation time: %.2f seconds.\n', ...
    tiempo_transcurrido);


%% LOCAL FUNCTIONS

function [cmin_pos, cmax_pos] = clim_pos(CellMats)

    % Determine the minimum and maximum positive biomass values
    % across all matrices stored in the cell array.

    vals = [];

    for kk = 1:numel(CellMats)

        v = CellMats{kk}(:);

        % Retain positive values only
        v = v(~isnan(v) & v > 0);

        vals = [vals; v]; %#ok<AGROW>

    end

    if isempty(vals)

        cmin_pos = 0;
        cmax_pos = 0;

    else

        cmin_pos = min(vals);
        cmax_pos = max(vals);

    end

end


function plotSpeciesPlanes3D_gray( ...
    figName, A1, A2, CellMats, gamma_vals, clim, speciesLabel)

    % Plot final species biomass on horizontal planes corresponding
    % to different rabbit control intensities.
    %
    % Colored regions indicate full coexistence.
    % Gray regions indicate parameter combinations outside
    % the full-coexistence region.

    fig = figure( ...
        'Name', figName, ...
        'Color', 'w', ...
        'Units', 'normalized', ...
        'Position', [0.05 0.05 0.55 0.8]);

    hold on

    ng = numel(gamma_vals);


    %% COLOR MAP

    % First color: gray for non-coexistence.
    % Remaining colors: biomass gradient.

    base = autumn(256);

    cmap = [ ...
        0.6 0.6 0.6;
        base];

    colormap(fig, cmap);


    %% COLOR SCALE

    cmin = clim(1);
    cmax = clim(2);

    if cmax <= cmin

        cmin = 0;
        cmax = 1;

    end

    caxis([cmin cmax]);


    %% PLOT gamma PLANES

    for k = 1:ng

        % Transpose matrix to match meshgrid orientation
        M = CellMats{k}';

        Cplot = M;

        % Non-coexistence points
        invalid = isnan(M) | ~(M > 0);

        % Assign a value below the biomass scale
        % to non-coexistence regions.
        sentinel = cmin - 1;

        Cplot(invalid) = sentinel;

        % Horizontal plane corresponding to gamma
        Zplane = gamma_vals(k) * ones(size(Cplot));

        surf( ...
            A1, ...
            A2, ...
            Zplane, ...
            Cplot, ...
            'EdgeColor', 'none');

    end


    %% AXES AND LABELS

    view(3)
    box on
    grid on

    xlabel('a_1 (Degu-Quillay)')
    ylabel('a_2 (Degu-Vulpia)')
    zlabel('\gamma')

    title( ...
        [speciesLabel ' - biomass within the coexistence region'], ...
        'FontWeight', 'bold');

    zlim([min(gamma_vals) max(gamma_vals)])


    %% COLOR BAR

    cb = colorbar;

    ylabel( ...
        cb, ...
        'Final biomass within coexistence region');


    hold off

end