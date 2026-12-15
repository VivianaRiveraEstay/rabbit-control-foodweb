function resultados = umbral_zorro_vs_h()
% Run with vivisaturation.m on the MATLAB path.
clc
assert(exist('vivisaturation','file') ~= 0, ...
    'Agrega vivisaturation.m al path de MATLAB.');

r1=0.3; K1=1000;
r2=0.5; K2=1000;
b1=0.02; b2=0.02;
alpha1=0.01; alpha2=0.01;
p1=0.03; p2=0.03;
c1=0.05; c2=0.15;
m1=0.15; m2=0.15; m3=0.15;
q1=0.05; q2=0.05;
s1=0.1; s2=0.1;

h_vals = linspace(0,0.01,11);
% h_vals = linspace(0,1,21);
gamma_vals = linspace(0,1,201);
tol_gamma = 1e-5;
umbral = 1e-6;
x0 = [1000 1000 3 20 0.2];
T = 50000;
tspan = [0, linspace(0.9*T,T,1001)];
options = odeset('RelTol',1e-8,'AbsTol',1e-10,'NonNegative',1:5);

nH = numel(h_vals);
gamma_persistencia = nan(nH,1);
gamma_extincion = nan(nH,1);
n_transiciones = zeros(nH,1);
estado = cell(nH,1);

for k = 1:nH
    h = h_vals(k);
    fprintf('Evaluando h = %.4f (%d/%d)\n',h,k,nH);
    P = [r1 K1 0.01 b1 alpha1 r2 K2 0.025 b2 alpha2 ...
         p1 p2 c1 m1 q1 q2 c2 m2 s1 s2 m3 0 h];
    evaluar = @(gamma) zorroBajoUmbral(gamma,P,tspan,x0,options,umbral);
    gamma_malla = gamma_vals;
    refinar_h = abs(h - 0.005) < 1e-12;
    if refinar_h
        gamma_malla = linspace(0,1,2001);
    end
    extinto = arrayfun(evaluar,gamma_malla);
    if refinar_h
        fprintf(['h=%.4f: %d de %d bajo el umbral. ' ...
            'En gamma=0: %d. En gamma=1: %d.\n'], ...
            h,nnz(extinto),numel(extinto),extinto(1),extinto(end));
    end
    transiciones = find(~extinto(1:end-1) & extinto(2:end));
    n_transiciones(k) = numel(transiciones);

    if all(extinto)
        estado{k} = 'Bajo umbral en toda la malla';
    elseif isempty(transiciones)
        estado{k} = 'Sin transicion de persistencia a extincion';
    else
        % Refine the first persistence-to-extinction crossing.
        j = transiciones(1);
        inferior = gamma_malla(j);
        superior = gamma_malla(j+1);
        while superior-inferior > tol_gamma
            medio = (inferior+superior)/2;
            if evaluar(medio)
                superior = medio;
            else
                inferior = medio;
            end
        end
        gamma_persistencia(k) = inferior;
        gamma_extincion(k) = superior;
        if any(~extinto(j+2:end))
            estado{k} = 'Cruce con reaparicion del zorro en la malla';
        elseif extinto(1)
            estado{k} = 'Cruce precedido por extincion en gamma cero';
        else
            estado{k} = 'Cruce sin reaparicion en la malla';
        end
    end
end

resultados = struct('h',h_vals(:),'gamma_persistencia',gamma_persistencia, ...
    'gamma_extincion',gamma_extincion,'n_transiciones',n_transiciones);
fprintf('\n       h     gamma inferior   gamma superior   Estado\n');
for k = 1:nH
    fprintf('%8.4f     %12.6f     %12.6f   %s\n', ...
        h_vals(k),gamma_persistencia(k),gamma_extincion(k),estado{k});
end

figure('Color','w');
plot(h_vals,gamma_extincion,'ko-','LineWidth',2,'MarkerFaceColor','k');
xlabel('Handling time, h');
ylabel('Estimated extinction threshold, \gamma^*');
grid on
box on
end

function extinto = zorroBajoUmbral(gamma,P,tspan,x0,options,umbral)
    P(22) = gamma;
    try
        [t,y] = ode45(@(t,y) vivisaturation(t,y,P),tspan,x0,options);
    catch ME
        error('Fallo para h=%g y gamma=%g. %s',P(23),gamma,ME.message);
    end
    if t(end) < tspan(end) || any(~isfinite(y(:)))
        error('Integracion incompleta para h=%g y gamma=%g.',P(23),gamma);
    end
    % The first row is the initial condition, outside the final window.
    extinto = max(y(2:end,5)) < umbral;
end
