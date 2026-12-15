clc
close all
clear
tic
format long

%% PARAMETERS (same baseline as the original script)
r1=0.3; K1=1000;
r2=0.5; K2=1000;
b1=0.02; b2=0.02;
alpha1=0.01; alpha2=0.01;
p1=0.03; p2=0.03;
c1=0.05; c2=0.15;
m1=0.15; m2=0.15; m3=0.15;
q1=0.05; q2=0.05;
s1=0.1; s2=0.1;

% Saturation parameter: h=0 recovers original linear interactions.
h = 0.001;

x0=[1000 1000 3 20 0.2];
tspan=[0 50000];
umbral=1e-6;
options=odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

Ng=201;
gamma_vals=linspace(0,1,Ng);
casos=[0.01 0.025]; % [a1 a2], one pair per row
nCasos=size(casos,1);
finalBiomass=NaN(Ng,5,nCasos);

%% INTEGRATE FOR EACH CONTROL INTENSITY
for c=1:nCasos
    a1=casos(c,1);
    a2=casos(c,2);

    for g=1:Ng
        gamma=gamma_vals(g);
        % Same 22 entries as vivi.m, plus h in entry 23.
        P=[r1 K1 a1 b1 alpha1 ...
           r2 K2 a2 b2 alpha2 ...
           p1 p2 c1 m1 ...
           q1 q2 c2 m2 ...
           s1 s2 m3 gamma h];
        try
            [~,solution]=ode45(@(t,y) vivisaturation(t,y,P), ...
                               tspan,x0,options);
            values=solution(end,:);
            values(values<umbral)=0;
            finalBiomass(g,:,c)=values;
        catch ME
            warning('Integration failed for case %d, gamma=%.4f: %s', ...
                    c,gamma,ME.message);
        end
    end
end

%% FIVE PANELS
names={'Quillay (U)','Vulpia (V)','Degu (X)', ...
       'European rabbit (Y)','Culpeo fox (Z)'};
yLimits={[0 400],[0 400],[0 20],[0 10],[0 5]};
lineStyles={'-','--',':','-.'};
fs=25; lw=3;

% Previously reported threshold for the *linear* model only.
% Set to true only to display it as a reference, NOT as a new threshold.
showLinearReference=true;
gamma_linear_reference=0.165;

for k=1:5
    figure('Name',[names{k} ' vs gamma, h=' num2str(h)], ...
           'Color','w','Units','normalized', ...
           'Position',[0.12+0.06*mod(k-1,3),0.2+0.06*mod(k-1,2),0.52,0.54]);
    hold on
    for c=1:nCasos
        plot(gamma_vals,finalBiomass(:,k,c), ...
             lineStyles{1+mod(c-1,numel(lineStyles))}, ...
             'Color','k','LineWidth',lw);
    end
    if showLinearReference
        xline(gamma_linear_reference,'r--','LineWidth',2);
    end
    ylim(yLimits{k});
    xlim([gamma_vals(1) gamma_vals(end)]);
    grid on
    box on
    xlabel('Control intensity, \gamma','FontSize',fs);
    ylabel(['Final biomass of ' names{k}],'FontSize',fs);
    title(['h = ' num2str(h)],'FontSize',fs);
    set(gca,'FontSize',fs,'LineWidth',1.5);
    hold off
end

fprintf('\nTotal computation time: %.2f seconds.\n',toc);