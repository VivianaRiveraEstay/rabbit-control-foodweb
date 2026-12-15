function dY = vivi(~, Y, P)
%% SEMI-ARID FOOD-WEB MODEL WITH EUROPEAN RABBIT CONTROL
%
% This function defines the system of ordinary differential equations used
% to describe the dynamics of a simplified semi-arid food web in central
% Chile.
%
% State variables:
%   Y(1) = U : Native plant resource (Quillaja saponaria)
%   Y(2) = V : Invasive plant resource (Vulpia spp.)
%   Y(3) = X : Native herbivore (Octodon degus)
%   Y(4) = Y : Invasive herbivore (Oryctolagus cuniculus)
%   Y(5) = Z : Native top predator (Lycalopex culpaeus)
%
% Input:
%   P : Vector containing model parameters
%
% Output:
%   dY : Time derivatives of the five state variables
%
% Rabbit control is represented by an additional mortality term,
% -gamma*Y(4), acting on the invasive rabbit population.


%% MODEL PARAMETERS

% Native plant resource (Quillaja saponaria)
r1     = P(1);   % Intrinsic growth rate
K1     = P(2);   % Carrying capacity
a1     = P(3);   % Consumption rate by the native herbivore
b1     = P(4);   % Consumption rate by the invasive herbivore
alpha1 = P(5);   % Interspecific competition coefficient

% Invasive plant resource (Vulpia spp.)
r2     = P(6);   % Intrinsic growth rate
K2     = P(7);   % Carrying capacity
a2     = P(8);   % Consumption rate by the native herbivore
b2     = P(9);   % Consumption rate by the invasive herbivore
alpha2 = P(10);  % Interspecific competition coefficient

% Native herbivore (Octodon degus)
p1 = P(11);      % Conversion efficiency from native plant resource
p2 = P(12);      % Conversion efficiency from invasive plant resource
c1 = P(13);      % Predation rate by the top predator
m1 = P(14);      % Intrinsic mortality rate

% Invasive herbivore (Oryctolagus cuniculus)
q1 = P(15);      % Conversion efficiency from native plant resource
q2 = P(16);      % Conversion efficiency from invasive plant resource
c2 = P(17);      % Predation rate by the top predator
m2 = P(18);      % Intrinsic mortality rate

% Native top predator (Lycalopex culpaeus)
s1 = P(19);      % Conversion efficiency from native herbivore biomass
s2 = P(20);      % Conversion efficiency from invasive herbivore biomass
m3 = P(21);      % Intrinsic mortality rate

% Rabbit control
gamma = P(22);   % Additional mortality induced by rabbit control


%% MODEL EQUATIONS

dY = zeros(5,1);

% Native plant resource
dY(1) = r1 * Y(1) * (1 - (Y(1) + alpha1 * Y(2)) / K1) ...
    - a1 * Y(1) * Y(3) ...
    - b1 * Y(1) * Y(4);

% Invasive plant resource
dY(2) = r2 * Y(2) * (1 - (Y(2) + alpha2 * Y(1)) / K2) ...
    - a2 * Y(2) * Y(3) ...
    - b2 * Y(2) * Y(4);

% Native herbivore
dY(3) = p1 * a1 * Y(1) * Y(3) ...
    + p2 * a2 * Y(2) * Y(3) ...
    - c1 * Y(3) * Y(5) ...
    - m1 * Y(3);

% Invasive herbivore (European rabbit)
dY(4) = q1 * b1 * Y(1) * Y(4) ...
    + q2 * b2 * Y(2) * Y(4) ...
    - c2 * Y(4) * Y(5) ...
    - m2 * Y(4) ...
    - gamma * Y(4);

% Native top predator
dY(5) = s1 * c1 * Y(3) * Y(5) ...
    + s2 * c2 * Y(4) * Y(5) ...
    - m3 * Y(5);

end



