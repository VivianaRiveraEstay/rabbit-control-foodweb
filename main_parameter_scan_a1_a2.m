%% FIGURE 2: ECOLOGICAL OUTCOMES ACROSS NATIVE HERBIVORE CONSUMPTION RATES
%
% This script explores the long-term ecological outcomes of the semi-arid
% food-web model across combinations of native herbivore consumption rates
% (a1, a2) and increasing levels of European rabbit control (gamma).
%
% The ecological outcomes are numbered according to Table 2 of:
%
% Rivera-Estay et al.
% "Coexistence and ecological collapse in a semi-arid food web model
% under varying levels of invasive European rabbit control"
%
% State variables:
%   U : Native plant resource (Quillaja saponaria)
%   V : Invasive plant resource (Vulpia spp.)
%   X : Native herbivore (Octodon degus)
%   Y : Invasive herbivore (Oryctolagus cuniculus)
%   Z : Native top predator (Lycalopex culpaeus)
%
% Required function:
%   vivi.m


clc
close all
clearvars
tic;

%% Model parameters

format long

r1 = 0.3;        % Intrinsic growth rate of the native resource, Quillay (0, 0.3]
K1 = 1000;       % Carrying capacity of the native resource [1000, 2500]

a1_start = 0.0;
a1_end = 0.03;

b1 = 0.02;       % Attack rate of the invasive herbivore on Quillay [0.0001, 0.07]
alpha1 = 0.01;  % Competition coefficient [0.01, 0.1, 0.5]

r2 = 0.5;        % Intrinsic growth rate of the invasive resource, Vulpia (0, 0.6]
K2 = 1000;       % Carrying capacity of the invasive resource [1000, 2000]

a2_start = 0.0;
a2_end = 0.03;

b2 = 0.02;       % Attack rate of the invasive herbivore on Vulpia [0.0001, 0.07]
alpha2 = 0.01;  % Competition coefficient

p1 = 0.03;       % Conversion rate of native resource into native herbivore biomass
p2 = 0.03;       % Conversion rate of invasive resource into native herbivore biomass

c1 = 0.05;       % Attack rate of the native predator on the native herbivore [0.01, 0.1]
m1 = 0.15;       % Mortality rate of the native herbivore [0.1, 0.2]

q1 = 0.05;       % Conversion rate of native resource into invasive herbivore biomass
q2 = 0.05;       % Conversion rate of invasive resource into invasive herbivore biomass

c2 = 0.15;       % Attack rate of the native predator on the invasive herbivore [0.2, 0.7]
m2 = 0.15;       % Mortality rate of the invasive herbivore [0.1, 0.2]

s1 = 0.1;        % Conversion rate of native herbivore into native predator biomass
s2 = 0.1;        % Conversion rate of invasive herbivore into native predator biomass
m3 = 0.15;       % Mortality rate of the native predator [0.09, 0.5]

gamma_vals = [0 0.25 0.5 0.75];   % Rabbit control intensity
ng = length(gamma_vals);

%% Initial conditions

x1 = 1000;   % Native resource, U
x2 = 1000;   % Invasive resource, V
x3 = 3;      % Native herbivore, X
x4 = 20;     % Invasive herbivore, Y
x5 = 0.2;    % Native predator, Z

x0 = [x1 x2 x3 x4 x5];

%% Numerical settings

tspan = [0 50000];      % Simulation time
threshold = 1e-06;      % Persistence threshold

part1 = 50;
part2 = 50;

a1 = linspace(a1_start, a1_end, part1);
a2 = linspace(a2_start, a2_end, part2);

n1 = length(a1);
n2 = length(a2);

R = cell(ng, 1);

options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

%% Parameter sweep

Rk = zeros(n1, n2);

for k = 1:ng

    gamma = gamma_vals(k);

    Rk = zeros(n1, n2); % Temporary matrix for the current gamma value

    for i = 1:n1
        for j = 1:n2

            P = [r1 K1 a1(i) b1 alpha1 ...
                 r2 K2 a2(j) b2 alpha2 ...
                 p1 p2 c1 m1 ...
                 q1 q2 c2 m2 ...
                 s1 s2 m3 gamma];

            % Solve the ODE system
            [tv, Yv] = ode45(@(t, Y) vivi(t, Y, P), tspan, x0, options);

            if Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 1;  % Full coexistence: U,V,X,Y,Z

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 2;  % Native resource extinction: V,X,Y,Z

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) > threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 3;  % Invasive resource extinction: U,X,Y,Z

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 4;  % Native herbivore extinction: U,V,Y,Z

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) > threshold
                Rk(i,j) = 5;  % Invasive herbivore extinction: U,V,X,Z

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 6;  % Native resource and native herbivore extinction: V,Y,Z

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) > threshold
                Rk(i,j) = 7;  % Native resource and invasive herbivore extinction: V,X,Z

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) > threshold
                Rk(i,j) = 8;  % Invasive resource and invasive herbivore extinction: U,X,Z

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) > threshold
                Rk(i,j) = 9;  % Invasive resource and native herbivore extinction: U,Y,Z

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) < threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 10; % Native resource persists: U

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 11; % Invasive resource persists: V

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 12; % Both resources persist: U,V

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 13; % Native resource and native herbivore persist: U,X

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 14; % Invasive resource and native herbivore persist: V,X

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) < threshold && Yv(end,5) < threshold
                Rk(i,j) = 15; % Both resources and native herbivore persist: U,V,X

            elseif Yv(end,1) > threshold && Yv(end,2) < threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) < threshold
                Rk(i,j) = 16; % Native resource and invasive herbivore persist: U,Y

            elseif Yv(end,1) < threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) < threshold
                Rk(i,j) = 17; % Invasive resource and invasive herbivore persist: V,Y

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) < threshold && Yv(end,4) > threshold && Yv(end,5) < threshold
                Rk(i,j) = 18; % Both resources and invasive herbivore persist: U,V,Y

            elseif Yv(end,1) > threshold && Yv(end,2) > threshold && Yv(end,3) > threshold && Yv(end,4) > threshold && Yv(end,5) < threshold
                Rk(i,j) = 19; % Both resources and both herbivores persist: U,V,X,Y

            else
                Rk(i,j) = -1; % Unclassified scenario
            end

        end
    end

    R{k} = Rk;

    if any(Rk(:) == -1)
        fprintf('Warning: gamma = %.2f produced unclassified scenarios.\n', gamma_vals(k));
    end
end

%% Custom color map for the 19 persistence scenarios

color_map_vibrant = [
    228, 26, 28;     % Strong red
    55, 126, 184;    % Blue
    77, 175, 74;     % Green
    152, 78, 163;    % Dark purple
    255, 127, 0;     % Strong orange
    255, 255, 51;    % Yellow
    166, 86, 40;     % Brown
    247, 129, 191;   % Strong pink
    153, 153, 153;   % Medium gray
    0, 0, 255;       % Pure blue
    0, 153, 0;       % Dark green
    255, 0, 255;     % Magenta
    255, 140, 0;     % Dark orange
    0, 206, 209;     % Turquoise
    75, 0, 130;      % Indigo
    139, 0, 0;       % Dark red
    0, 128, 128;     % Teal
    0, 0, 0;         % Black
    100, 149, 237    % Cornflower blue
];

color_map_vibrant = color_map_vibrant / 255;

labels = {'U,V,X,Y,Z', 'V,X,Y,Z', 'U,X,Y,Z', 'U,V,Y,Z', ...
          'U,V,X,Z', 'V,Y,Z', 'V,X,Z', 'U,X,Z', ...
          'U,Y,Z', 'U', 'V', 'U,V', ...
          'U,X', 'V,X', 'U,V,X', ...
          'U,Y', 'V,Y', 'U,V,Y', 'U,V,X,Y'};

%% Plot persistence scenarios

for k = 1:ng

    figure
    hold on

    Rk = R{k};

    [A1, A2] = meshgrid(a1, a2);

    contourf(A1, A2, Rk', 2000, 'LineStyle', 'none');

    colormap(color_map_vibrant)

    ax = gca;
    ax.FontSize = 20;

    xlim([a1_start, a1_end])
    ylim([a2_start, a2_end])
    axis square

    xlabel('a_1', 'FontSize', 40)
    ylabel('a_2', 'FontSize', 40)

    caxis([0.5 19.5])

    colorbar('Ticks', 1:19, ...
             'TickLabels', labels, ...
             'FontSize', 15)

    % Identify the scenarios present for the current gamma value
    presentScenarios = unique(Rk(:));
    presentScenarios = presentScenarios(presentScenarios >= 1 & presentScenarios <= 19);
    presentLabels = labels(presentScenarios);

    fprintf('gamma = %.2f:\n', gamma_vals(k));
    fprintf(['The parameters a_1 and a_2 were varied, corresponding to the attack rates\n' ...
             'of the native herbivore on the native and invasive resources, respectively.\n' ...
             'The following persistence scenarios were observed:\n']);

    title(['$\gamma = ', num2str(gamma_vals(k), '%.2f'), '$'], ...
          'FontSize', 30, ...
          'FontWeight', 'bold', ...
          'Interpreter', 'latex')

    for i = 1:length(presentScenarios)
        fprintf('Scenario %d: surviving species = %s\n', ...
                presentScenarios(i), presentLabels{i});
    end

end

elapsedTime = toc;