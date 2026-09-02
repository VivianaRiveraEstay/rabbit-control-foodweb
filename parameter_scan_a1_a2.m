clc 
close all
clear all
tic;
%%
% Parameters
format long
r1=0.3; %intrinsic growth rate Quillay (0, 0.3]
K1 = 1000 ; %carrying capacity [1000, 2500] 
%a1 = 0.01;% attack rate native predator [0.01, 0.06]
a1_start=0.0;
a1_end=0.03;
b1 = 0.02; % attack rate exotic predator conejo- quillay[0.0001,0.07]
alpha1 = 0.01 ; %competition coefficient  [0.01, 0.1, 0.5]
%alpha1 = 0.1 ;
%alpha1 = 0.5 ;
r2 = 0.5; %intrinsic growth rate Vulpia(0, 0.6]
K2 = 1000; %carrying capacity [1000, 2000] 
%a2 = 0.03; % attack rate native predator [0.01,0.06]
a2_start=0.0;
a2_end=0.03;
b2 = 0.02; % attack rate exotic predator conejo- Vulpia [0.0001,0.07]
%alpha2 = 0.01; %competition coefficient 
%alpha2 = 0.1; %competition coefficient 
alpha2 = 0.01;
p1 = 0.03; %conversion native resource Degu-quillay
p2 = 0.03; %conversion exotic resource Degu-Vulpia
c1 = 0.05; %attack rate top predator Zorro-Degu [0.01, 0.1]
m1 = 0.15; %intrinsic mortality [0.1, 0.2]
q1 = 0.05; %conversion native resource Conejo- quillay
q2 = 0.05; %conversion exotic resource Conejo- Vulpia
c2 = 0.15; %attack rate top predator Zorro-conejo[0.2, 0.7]
m2 = 0.15; %intrinsic mortality [0.1, 0.2]
s1 = 0.1; %conversion native prey Zorro - Degu
s2 = 0.1; %conversion exotic prey Zorro - Conejo
m3 = 0.15; %mortality top predator [0.09, 0.5]
gamma_vals = [0 0.25 0.5 0.75];
ng = length(gamma_vals);
% Initial Conditions
x1=1000; %(0, 1000]
x2=1000; %(0, 1000]
x3=3; %[2, 3]
x4=20;%[0, 45] 
x5=0.2; %[0.1, 0.26]
x0=[x1 x2 x3 x4 x5];

tspan=[0 50000]; %simulation time
umbral= 1e-06; %persistence threshold
part1=10;
part2=10;
a1=linspace(a1_start,a1_end,part1);
a2=linspace(a2_start,a2_end,part2);

n1=length(a1);
n2=length(a2);
R = cell(ng,1);

Rk = zeros(n1, n2); 
for k = 1:ng   
    gamma = gamma_vals(k);

    Rk = zeros(n1, n2); % matriz temporla para este gamma

for i=1:n1
    for j=1:n2

P=[r1 K1 a1(i) b1 alpha1 r2 K2 a2(j) b2 alpha2 p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3 gamma];
     

%Simulacion del Modelo
options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
[tv,Yv]=ode45(@(t,Y) vivi(t,Y,P),tspan,x0,options);
 
if Yv(end,1) > umbral && Yv(end,2) > umbral && Yv(end,3) > umbral && Yv(end,4) > umbral && Yv(end,5) > umbral 
Rk(i,j) = 1;%coexistence (22)
elseif Yv(end,1) < umbral && Yv(end,2) > umbral && Yv(end,3) > umbral && Yv(end,4) > umbral && Yv(end,5) > umbral  
Rk(i,j) = 2; %native resource extinction (21)
elseif Yv(end,1) > umbral && Yv(end,2) < umbral && Yv(end,3) > umbral && Yv(end,4) > umbral && Yv(end,5) > umbral  
Rk(i,j) = 3; %exotic resource extinction (20)
elseif Yv(end,1)  > umbral  && Yv(end,2) > umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) > umbral  
Rk(i,j) = 4; %native prey extinction(19)
elseif Yv(end,1)  > umbral  && Yv(end,2) > umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) > umbral  
Rk(i,j) = 5; %exotic prey extinction / sin conejo(15)
elseif Yv(end,1)  < umbral  && Yv(end,2) > umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) > umbral  
Rk(i,j) = 6; %native resource and native prey extinction (18)
elseif Yv(end,1)  < umbral  && Yv(end,2) > umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) > umbral  
Rk(i,j) = 7; %native resource and exotic prey extinction (14)
elseif Yv(end,1)  > umbral  && Yv(end,2) < umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) > umbral  
Rk(i,j) = 8; %exotic resource and exotic prey extinction (13)
elseif Yv(end,1)  > umbral  && Yv(end,2) < umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) > umbral  
Rk(i,j) = 9; %exotic resource and native prey extinction (17)
elseif Yv(end,1)  > umbral  && Yv(end,2) <umbral  && Yv(end,3) < umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 10; % The native resource survives  (2)
elseif Yv(end,1)  < umbral  && Yv(end,2) >umbral  && Yv(end,3) < umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 11; % The native resource survives  (3)
elseif Yv(end,1)  > umbral  && Yv(end,2) >umbral  && Yv(end,3) < umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 12; % Both resources survive  (4)
elseif Yv(end,1)  > umbral  && Yv(end,2) <umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 13; % The native resource and native prey survive  (5)
elseif Yv(end,1)  < umbral  && Yv(end,2) >umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 14; % The exotic resource and native prey survive  (6)
elseif Yv(end,1)  > umbral  && Yv(end,2) >umbral  && Yv(end,3) > umbral && Yv(end,4) < umbral && Yv(end,5) < umbral  
Rk(i,j) = 15; % Both resources and native prey survive  (7)
elseif Yv(end,1)  > umbral  && Yv(end,2) <umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) < umbral  
Rk(i,j) = 16; % The native resource and exotic prey survive  (8)
elseif Yv(end,1)  < umbral  && Yv(end,2) >umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) < umbral  
Rk(i,j) = 17; % The exotic resource and exotic prey survive  (9)
elseif Yv(end,1)  > umbral  && Yv(end,2) >umbral  && Yv(end,3) < umbral && Yv(end,4) > umbral && Yv(end,5) < umbral  
Rk(i,j) = 18; % Both resources and exotic prey survive  (10)
elseif Yv(end,1)  > umbral  && Yv(end,2) >umbral  && Yv(end,3) > umbral && Yv(end,4) > umbral && Yv(end,5) < umbral  
Rk(i,j) = 19; % Both resources and both prey survive  (11)
else
    Rk(i,j) = -1;
end
  
    end
end
 R{k} = Rk;
   if any(Rk(:) == -1)
        fprintf('El escenario con gamma = %.2f da escenarios no contemplados\n', gamma_vals(k));
   end
end



% Custom pastel color palette for 19 scenarios (from 1 to 19)
color_map_vibrant = [
    228, 26, 28;     % strong red
    55, 126, 184;    % blue
    77, 175, 74;     % green
    152, 78, 163;    % dark purple
    255, 127, 0;     % strong orange
    255, 255, 51;    % yellow
    166, 86, 40;     % brown
    247, 129, 191;   % strong pink
    153, 153, 153;   % medium gray
    0, 0, 255;       % pure blue
    0, 153, 0;       % dark green
    255, 0, 255;     % magenta
    255, 140, 0;     % dark orange
    0, 206, 209;     % turquoise
    75, 0, 130;      % indigo
    139, 0, 0;       % dark red
    0, 128, 128;     % teal
    0, 0, 0;         % black
    100, 149, 237    % light blue (cornflower blue)
];
% Contour levels for discrete data
contourLevels = 1:19;

% Normalize RGB values to the [0, 1] range

color_map_vibrant=color_map_vibrant/255;
% Apply the custom color map to the current figure


labels = {'U,V,X,Y,Z', 'V,X,Y,Z', 'U,X,Y,Z', 'U,V,Y,Z', ...
          'U,V,X,Z', 'V,Y,Z', 'V,X,Z', 'U,X,Z', ...
          'U,Y,Z', 'U', 'V', 'U,V', ...
          'U,X', 'V,X', 'U,V,X', ...
          'U,Y', 'V,Y', 'U,V,Y', 'U,V,X,Y'};
for k = 1:ng
    figure;
    hold on;
    
    Rk = R{k}; 

hold on;
[X, Y] = meshgrid(a1, a2);
contourf(X, Y, Rk', 2000, 'LineStyle', 'none');%por qué 2000?
%colormap(color_map_pastel);
colormap(color_map_vibrant);
ax = gca;
ax.FontSize = 20;
set(gca, 'FontSize', 20); 
xlim([a1_start, a1_end]);
ylim([a2_start, a2_end]);
axis square;
%xticks([0, 0.5, 1]);
%yticks([2, 4, 6, 8]);
xlabel('a_1','FontSize', 40);  
ylabel('a_2','FontSize', 40);  
caxis([0.5 19.5]);
colorbar('Ticks', 1:19, 'TickLabels',labels,'FontSize',15)

% Obtener valores de Rk
ValuesRk = unique(Rk(:));
ValuesRk = ValuesRk(ValuesRk >= 1 & ValuesRk <= 19);
labels_presentes = labels(ValuesRk);

% Crear texto informativo
numeros_str = sprintf('%d, ', ValuesRk);
numeros_str = numeros_str(1:end-2);  % quitar última coma

labels_str = strjoin(labels_presentes, '; ');
fprintf('gamma = %.2f:\n', gamma_vals(k));
fprintf(['The parameters a_2 and a_1 were varied, which are related, respectively,\n' ...
    ' to the attack rate of native prey to both resources (Degu-Quillay and Degu-Vulpia ).\n' ...
    'The scenarios presented were:\n']);
title(['$\gamma = ', num2str(gamma_vals(k), '%.2f'), '$'],'FontSize', 30, 'FontWeight', 'bold', 'Interpreter', 'latex');
 
for i = 1:length(ValuesRk)
    fprintf('Scenarios "%d", Which means that the species survive: "%s"\n', ...
            ValuesRk(i), labels_presentes{i});
end
end

tiempo_transcurrido = toc