clc
close all
clear all
tic;

%% MODEL PARAMETERS

format long

% Native resource: Quillay
r1 = 0.3;          % Intrinsic growth rate of Quillay (0, 0.3]
K1 = 1000;         % Carrying capacity [1000, 2500]
a1 = 0.02;         % Consumption rate of the native herbivore on Quillay

b1_start = 0.0;    % Minimum rabbit consumption rate on Quillay
b1_end = 0.04;     % Maximum rabbit consumption rate on Quillay

alpha1 = 0.01;     % Interspecific competition coefficient

% Invasive resource: Vulpia
r2 = 0.5;          % Intrinsic growth rate of Vulpia (0, 0.6]
K2 = 1000;         % Carrying capacity [1000, 2000]
a2 = 0.02;         % Consumption rate of the native herbivore on Vulpia

b2_start = 0.0;    % Minimum rabbit consumption rate on Vulpia
b2_end = 0.04;     % Maximum rabbit consumption rate on Vulpia

alpha2 = 0.01;     % Interspecific competition coefficient

% Native herbivore: Degu
p1 = 0.03;         % Conversion efficiency from Quillay biomass
p2 = 0.03;         % Conversion efficiency from Vulpia biomass
c1 = 0.05;         % Predation rate of the Culpeo fox on Degu
m1 = 0.15;         % Intrinsic mortality rate [0.1, 0.2]

% Invasive herbivore: European rabbit
q1 = 0.05;         % Conversion efficiency from Quillay biomass
q2 = 0.05;         % Conversion efficiency from Vulpia biomass
c2 = 0.15;         % Predation rate of the Culpeo fox on rabbit
m2 = 0.15;         % Intrinsic mortality rate [0.1, 0.2]

% Native top predator: Culpeo fox
s1 = 0.1;          % Conversion efficiency from Degu biomass
s2 = 0.1;          % Conversion efficiency from rabbit biomass
m3 = 0.15;         % Intrinsic mortality rate [0.09, 0.5]

% Rabbit control intensity
gamma_vals = [0 0.25 0.5 0.75];
ng = length(gamma_vals);


%% INITIAL CONDITIONS

x1 = 1000;         % Native resource, U
x2 = 1000;         % Invasive resource, V
x3 = 3;            % Native herbivore, X
x4 = 20;           % Invasive herbivore, Y
x5 = 0.2;          % Native predator, Z

x0 = [x1 x2 x3 x4 x5];


%% NUMERICAL SETTINGS

tspan = [0 50000];     % Simulation time
umbral = 1e-06;        % Persistence threshold

part1 = 200;
part2 = 200;

b1 = linspace(b1_start, b1_end, part1);
b2 = linspace(b2_start, b2_end, part2);

n1 = length(b1);
n2 = length(b2);

R = cell(ng,1);

options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);


%% PARAMETER SWEEP

for k = 1:ng

    gamma = gamma_vals(k);

    % Temporary outcome matrix for the current gamma value
    Rk = zeros(n1, n2);

    for i = 1:n1

        for j = 1:n2

            P = [r1 K1 a1 b1(i) alpha1 ...
                 r2 K2 a2 b2(j) alpha2 ...
                 p1 p2 c1 m1 ...
                 q1 q2 c2 m2 ...
                 s1 s2 m3 gamma];

            % Solve the ODE system
            [tv, Yv] = ode45(@(t,Y) vivi(t,Y,P), ...
                             tspan, x0, options);


            %% CLASSIFY PERSISTENCE SCENARIOS

            if Yv(end,1) > umbral && Yv(end,2) > umbral && ...
               Yv(end,3) > umbral && Yv(end,4) > umbral && ...
               Yv(end,5) > umbral

                Rk(i,j) = 1;   % Full coexistence: U,V,X,Y,Z

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 2;   % Native resource extinct: V,X,Y,Z

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 3;   % Invasive resource extinct: U,X,Y,Z

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 4;   % Native herbivore extinct: U,V,Y,Z

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 5;   % Invasive herbivore extinct: U,V,X,Z

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 6;   % Native resource and native herbivore extinct

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 7;   % Native resource and invasive herbivore extinct

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 8;   % Invasive resource and invasive herbivore extinct

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) > umbral

                Rk(i,j) = 9;   % Invasive resource and native herbivore extinct

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 10;  % Only native resource persists: U

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 11;  % Only invasive resource persists: V

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 12;  % Both resources persist: U,V

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 13;  % Native resource and native herbivore persist

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 14;  % Invasive resource and native herbivore persist

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) < umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 15;  % Both resources and native herbivore persist

            elseif Yv(end,1) > umbral && Yv(end,2) < umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 16;  % Native resource and invasive herbivore persist

            elseif Yv(end,1) < umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 17;  % Invasive resource and invasive herbivore persist

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) < umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 18;  % Both resources and invasive herbivore persist

            elseif Yv(end,1) > umbral && Yv(end,2) > umbral && ...
                   Yv(end,3) > umbral && Yv(end,4) > umbral && ...
                   Yv(end,5) < umbral

                Rk(i,j) = 19;  % Both resources and both herbivores persist

            else

                Rk(i,j) = -1;  % Unclassified scenario

            end

        end
    end

    R{k} = Rk;

    if any(Rk(:) == -1)
        fprintf('Warning: gamma = %.2f produced unclassified scenarios.\n', ...
                gamma_vals(k));
    end

end


%% CUSTOM COLOR MAP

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


%% SCENARIO LABELS

labels = { ...
    'U,V,X,Y,Z', ...
    'V,X,Y,Z', ...
    'U,X,Y,Z', ...
    'U,V,Y,Z', ...
    'U,V,X,Z', ...
    'V,Y,Z', ...
    'V,X,Z', ...
    'U,X,Z', ...
    'U,Y,Z', ...
    'U', ...
    'V', ...
    'U,V', ...
    'U,X', ...
    'V,X', ...
    'U,V,X', ...
    'U,Y', ...
    'V,Y', ...
    'U,V,Y', ...
    'U,V,X,Y'};


%% PLOT PERSISTENCE SCENARIOS

for k = 1:ng

    figure
    hold on

    Rk = R{k};

    [X, Y] = meshgrid(b1, b2);

    contourf(X, Y, Rk', 2000, 'LineStyle', 'none');

    colormap(color_map_vibrant)

    ax = gca;
    ax.FontSize = 20;

    xlim([b1_start, b1_end])
    ylim([b2_start, b2_end])

    axis square

    xlabel('b_1', 'FontSize', 40)
    ylabel('b_2', 'FontSize', 40)

    caxis([0.5 19.5])

    colorbar( ...
        'Ticks', 1:19, ...
        'TickLabels', labels, ...
        'FontSize', 15);


    %% IDENTIFY SCENARIOS PRESENT

    ValuesRk = unique(Rk(:));

    ValuesRk = ValuesRk( ...
        ValuesRk >= 1 & ValuesRk <= 19);

    labels_presentes = labels(ValuesRk);

    fprintf('gamma = %.2f:\n', gamma_vals(k));

    fprintf([ ...
        'The parameters b1 and b2 represent rabbit consumption rates\n' ...
        'on the native and invasive plant resources, respectively.\n' ...
        'The following persistence scenarios were observed:\n']);

    title( ...
        ['$\gamma = ', num2str(gamma_vals(k), '%.2f'), '$'], ...
        'FontSize', 20, ...
        'FontWeight', 'bold', ...
        'Interpreter', 'latex');

    for i = 1:length(ValuesRk)

        fprintf( ...
            'Scenario %d: surviving species = %s\n', ...
            ValuesRk(i), ...
            labels_presentes{i});

    end

end


%% COMPUTATION TIME

tiempo_transcurrido = toc;

fprintf('\nTotal computation time: %.2f seconds.\n', tiempo_transcurrido);