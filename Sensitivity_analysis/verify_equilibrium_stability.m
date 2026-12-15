function results = verify_equilibrium_stability()
% Stability verification for the three equilibria (P1, P2, P3).
% Requires vivi.m on the MATLAB path.

%% MODEL PARAMETERS

% Native resource: Quillay
r1 = 0.3;
K1 = 1000;
a1 = 0.017;
b1 = 0.02;
alpha1 = 0.01;

% Invasive resource: Vulpia
r2 = 0.5;
K2 = 1000;
a2 = 0.017;
b2 = 0.02;
alpha2 = 0.01;

% Native herbivore: Degu
p1 = 0.03;
p2 = 0.03;
c1 = 0.05;
m1 = 0.15;

% Invasive herbivore: European rabbit
q1 = 0.05;
q2 = 0.05;
c2 = 0.15;
m2 = 0.15;

% Native predator: Culpeo fox
s1 = 0.1;
s2 = 0.1;
m3 = 0.15;

% Rabbit control
gamma = 0;

%% PARAMETER VECTOR

parameter_names = { ...
    'r1', 'K1', 'a1', 'b1', 'alpha1', ...
    'r2', 'K2', 'a2', 'b2', 'alpha2', ...
    'p1', 'p2', 'c1', 'm1', ...
    'q1', 'q2', 'c2', 'm2', ...
    's1', 's2', 'm3', 'gamma'};

base = [r1 K1 a1 b1 alpha1 ...
        r2 K2 a2 b2 alpha2 ...
        p1 p2 c1 m1 ...
        q1 q2 c2 m2 ...
        s1 s2 m3 gamma];

%% EQUILIBRIUM CASES

cases(1).name = 'P1: Full coexistence [U V X Y Z]';
cases(1).type = 1;
cases(1).P = base;

p = base;
p(3) = 0.008;   % a1
p(8) = 0.030;   % a2
p(14) = 0.10;   % m1
p(21) = 0.09;   % m3
p(22) = 0.50;   % gamma
cases(2).name = 'P2: Both invasive species absent [U 0 X 0 Z]';
cases(2).type = 2;
cases(2).P = p;

p = base;
p(3) = 0.005;   % a1
p(8) = 0.010;   % a2
p(22) = 0.75;   % gamma
cases(3).name = 'P3: Rabbit absent [U V X 0 Z]';
cases(3).type = 3;
cases(3).P = p;

%% NUMERICAL VERIFICATION

fprintf('\nNUMERICAL EQUILIBRIUM STABILITY VERIFICATION\n');

state_names = {'U','V','X','Y','Z'};

for k = 1:numel(cases)
    P = cases(k).P;
    type = cases(k).type;

    x = equilibrium_coordinates(type, P);
    J = foodweb_jacobian(x, P);
    ev = eig(J);
    coeff = real(poly(J));
    [delta, rhOK] = hurwitz_test(coeff);
    residual = norm(vivi(0,x,P),inf);
    residualOK = residual < 1e-7;

    if type == 1
        positive = all(x > 0);
        theorem_number = 2;
    elseif type == 2
        positive = all(x([1 3 5]) > 0);
        theorem_number = 4;
    else
        positive = all(x([1 2 3 5]) > 0);
        theorem_number = 6;
    end
    eigStable = all(real(ev) < -1e-9);
    analytical = analytical_rh(type, P, x, coeff);

    %% 1. EQUILIBRIUM
    fprintf('\n======================================================\n');
    fprintf('%s (Case %d)\n', cases(k).name, type);
    fprintf('======================================================\n');

    %% 2. PARAMETERS (mark values changed from base)
    fprintf('\nMODEL PARAMETERS (* changed from reference)\n');
    for i = 1:numel(P)
        changed = abs(P(i)-base(i)) > 1e-12;
        mark = ' ';
        if changed, mark = '*'; end
        fprintf('%-8s = %12.8g %s\n', parameter_names{i}, P(i), mark);
    end

    %% 3. EQUILIBRIUM COORDINATES
    fprintf('\nEQUILIBRIUM COORDINATES\n');
    for i = 1:5
        fprintf('%s* = %+.12e\n',state_names{i},x(i));
    end
    fprintf('Biologically feasible: %s\n',yesno(positive));
    fprintf('ODE residual (max abs): %.3e\n',residual);

    %% 4. JACOBIAN AND EIGENVALUES
    fprintf('\nNUMERICAL JACOBIAN J(P%d*)\n',type);
    disp(J);
    fprintf('EIGENVALUES\n');
    disp(ev);
    fprintf('Maximum real part: %+.12e\n',max(real(ev)));
    fprintf('Locally asymptotically stable: %s\n', ...
        yesno(positive && residualOK && eigStable));

    %% 5. NUMERICAL VERIFICATION OF THE THEOREM
    fprintf('\nNUMERICAL VERIFICATION OF THEOREM %d\n',theorem_number);
    fprintf('Analytical characteristic coefficients:\n');
    for i = 2:numel(analytical.coefficients)
        fprintf('a%d = %+.12e\n',i-1,analytical.coefficients(i));
    end
    fprintf('Maximum difference vs. numerical coefficients: %.3e\n', ...
        analytical.coefficientError);

    fprintf('\nRouth-Hurwitz conditions:\n');
    for i = 1:numel(analytical.rhValues)
        fprintf('  %-37s %+.12e  [%s]\n', ...
            analytical.rhLabels{i}, analytical.rhValues(i), ...
            yesno(analytical.rhPassed(i)));
    end
    if ~isempty(analytical.conditionValues)
        fprintf('\nTheorem existence/stability conditions:\n');
        for i = 1:numel(analytical.conditionValues)
            fprintf('  %-43s %+.12e  [%s]\n', ...
                analytical.conditionLabels{i}, ...
                analytical.conditionValues(i), ...
                yesno(analytical.conditionPassed(i)));
        end
    end
    fprintf('Theorem conditions satisfied: %s\n', ...
        yesno(analytical.theoremSatisfied));
    fprintf('Numerical full-polynomial Hurwitz test: %s\n',yesno(rhOK));

end
end

function x = equilibrium_coordinates(type, P)
    r1=P(1); K1=P(2); a1=P(3); b1=P(4); alpha1=P(5);
    r2=P(6); K2=P(7); a2=P(8); b2=P(9); alpha2=P(10);
    p1=P(11); p2=P(12); c1=P(13); m1=P(14);
    q1=P(15); q2=P(16); c2=P(17); m2=P(18);
    s1=P(19); s2=P(20); m3=P(21); gamma=P(22);
    if type == 1
        % At positive coexistence, dividing the five equations by
        % their respective positive state variables yields a LINEAR system.
        M = [r1/K1, r1*alpha1/K1, a1, b1, 0;
             r2*alpha2/K2, r2/K2, a2, b2, 0;
             p1*a1, p2*a2, 0, 0, -c1;
             q1*b1, q2*b2, 0, 0, -c2;
             0, 0, s1*c1, s2*c2, 0];
        b = [r1; r2; m1; m2+gamma; m3];
        if rcond(M) < 1e-12
            error('P1 equilibrium system is nearly singular.');
        end
        x = M\b;
    elseif type == 2
        X = m3/(s1*c1);
        U = K1*(1-a1*X/r1);
        Z = (p1*a1*U-m1)/c1;
        x = [U;0;X;0;Z];
    elseif type == 3
        X = m3/(s1*c1);
        M = [r1/K1 r1*alpha1/K1; r2*alpha2/K2 r2/K2];
        b = [r1-a1*X; r2-a2*X];
        if rcond(M) < 1e-12
            error('P3 plant equilibrium system is nearly singular.');
        end
        UV = M\b;
        U = UV(1); V = UV(2);
        Z = (p1*a1*U+p2*a2*V-m1)/c1;
        x = [U;V;X;0;Z];
    else
        error('Unknown equilibrium type.');
    end
end

function J = foodweb_jacobian(x,P)
    U=x(1); V=x(2); X=x(3); Y=x(4); Z=x(5);
    r1=P(1); K1=P(2); a1=P(3); b1=P(4); alpha1=P(5);
    r2=P(6); K2=P(7); a2=P(8); b2=P(9); alpha2=P(10);
    p1=P(11); p2=P(12); c1=P(13); m1=P(14);
    q1=P(15); q2=P(16); c2=P(17); m2=P(18);
    s1=P(19); s2=P(20); m3=P(21); gamma=P(22);
    A = r1*(1-(2*U+alpha1*V)/K1)-a1*X-b1*Y;
    B = r2*(1-(2*V+alpha2*U)/K2)-a2*X-b2*Y;
    C = p1*a1*U+p2*a2*V-c1*Z-m1;
    D = q1*b1*U+q2*b2*V-c2*Z-m2-gamma;
    E = s1*c1*X+s2*c2*Y-m3;
    J = [A, -r1*alpha1*U/K1, -a1*U, -b1*U, 0;
         -r2*alpha2*V/K2, B, -a2*V, -b2*V, 0;
         p1*a1*X, p2*a2*X, C, 0, -c1*X;
         q1*b1*Y, q2*b2*Y, 0, D, -c2*Y;
         0, 0, s1*c1*Z, s2*c2*Z, E];
end


function [delta, ok] = hurwitz_test(c)
% Hurwitz determinants for c = [1 a1 ... an].
    n = numel(c)-1;
    H = zeros(n);
    for i = 1:n
        for j = 1:n
            k = 2*j-i;
            if k >= 0 && k <= n
                H(i,j) = c(k+1);
            end
        end
    end
    delta = zeros(n,1);
    for i = 1:n
        delta(i) = det(H(1:i,1:i));
    end
    ok = all(delta > 0);
end

function result = analytical_rh(type, P, x, coeff)
% ANALYTICAL_RH
U=x(1); V=x(2); X=x(3); Y=x(4); Z=x(5);
    r1=P(1); K1=P(2); a1=P(3); b1=P(4); alpha1=P(5);
    r2=P(6); K2=P(7); a2=P(8); b2=P(9); alpha2=P(10);
    p1=P(11); p2=P(12); c1=P(13); m1=P(14);
    q1=P(15); q2=P(16); c2=P(17); m2=P(18);
    s1=P(19); s2=P(20); m3=P(21); gamma=P(22);


    %% CASE 1: THEOREM 2

    if type == 1


        % Analytical coefficients (Appendix B.1)

        A1 = (K1*V*r2 + K2*U*r1)/(K1*K2);

        A2 = ( ...
            U*V*r1*r2*(1-alpha1*alpha2) ...
            + K1*K2*( ...
              Y*Z*c2^2*s2 + X*Z*c1^2*s1 ...
              + V*Y*b2^2*q2 + U*Y*b1^2*q1 ...
              + V*X*a2^2*p2 + U*X*a1^2*p1) ...
            )/(K1*K2);

        A3 = ( ...
            K1*V*r2*( ...
              Y*Z*c2^2*s2 + X*Z*c1^2*s1 ...
              + U*Y*b1*(b1*q1-alpha2*b2*q2) ...
              + U*X*a1*(a1*p1-alpha2*a2*p2)) ...
            + K2*U*r1*( ...
              Y*Z*c2^2*s2 + X*Z*c1^2*s1 ...
              + V*Y*b2*(b2*q2-alpha1*b1*q1) ...
              + V*X*a2*(a2*p2-alpha1*a1*p1)) ...
            )/(K1*K2);

        A4 = ( ...
            U*V*Z*(1-alpha1*alpha2)*r1*r2 ...
              *(Y*c2^2*s2+X*c1^2*s1) ...
            - K1*K2*X*Y*( ...
              -V*Z*(a2*c2*p2-b2*c1*q2) ...
                 *(a2*c2*s2-b2*c1*s1) ...
              +U*Z*(b1*c1*q1-a1*c2*p1) ...
                 *(a1*c2*s2-b1*c1*s1) ...
              -U*V*(a1*b2-a2*b1) ...
                 *(a1*b2*p1*q2-a2*b1*p2*q1)) ...
            )/(K1*K2);

        A5 = U*V*X*Y*Z/(K1*K2)*( ...
            K1*(alpha2*b2*c1*q2-b1*c1*q1 ...
                -alpha2*a2*c2*p2+a1*c2*p1) ...
                *r2*(a1*c2*s2-b1*c1*s1) ...
            -K2*(b2*c1*q2-alpha1*b1*c1*q1 ...
                -a2*c2*p2+alpha1*a1*c2*p1) ...
                *r1*(a2*c2*s2-b2*c1*s1));

        % Theorem 2: Routh-Hurwitz expressions

        RH1 = A1;
        RH2 = A2;
        RH3 = A3;
        RH4 = A4;
        RH5 = A5;

        RH6 = A1*A2-A3;

        RH7 = A1*A2*A3+A1*A5 ...
              -A3^2-A1^2*A4;

        RH8 = -A1^2*A4^2-A1*A2^2*A5 ...
              +A1*A2*A3*A4+2*A1*A4*A5 ...
              +A2*A3*A5-A3^2*A4-A5^2;

        analytical_coeff = [1 A1 A2 A3 A4 A5];

        rh_values = [RH1 RH2 RH3 RH4 RH5 ...
                     RH6 RH7 RH8];

        rh_labels = { ...
            'a1_tilde > 0', ...
            'a2_tilde > 0', ...
            'a3_tilde > 0', ...
            'a4_tilde > 0', ...
            'a5_tilde > 0', ...
            'a1*a2-a3 > 0', ...
            'Delta3 > 0', ...
            'Delta4 > 0'};

        condition_values = [];

    %% CASE 2: THEOREM 4

    elseif type == 2


        phiU = U;

        % Analytical cubic coefficients (Appendix B.2)

        A1 = phiU*r1/K1;

        A2 = m3*( ...
            c1*s1*(a1*p1*phiU-m1) ...
            +a1^2*p1*phiU)/(c1*s1);

        A3 = m3*r1*phiU ...
            *(a1*p1*phiU-m1)/K1;

        analytical_coeff = [1 A1 A2 A3];

        % Cubic Routh-Hurwitz conditions

        rh_values = [A1 A2 A3 A1*A2-A3];

        rh_labels = { ...
            'a1_hat > 0', ...
            'a2_hat > 0', ...
            'a3_hat > 0', ...
            'a1_hat*a2_hat-a3_hat > 0'};

        % Existence conditions: Theorem 3

        E1 = c1*r1*s1-a1*m3;

        E2 = a1*p1*phiU-m1;

        % Stability conditions: revised Theorem 4

        S1 = K1*r2*(c1*r1*s1-a1*m3)*alpha2 ...
             -K2*r1*(c1*r2*s1-a2*m3);

        lambdaV = r2*(1-alpha2*phiU/K2)-a2*X;

        lambdaY = -gamma+phiU*b1*q1-m2-Z*c2;

        S2 = -lambdaY;

        condition_values = [E1 E2 S1 S2];

        condition_labels = { ...
            'Theorem 3: first existence condition', ...
            'Theorem 3: second existence condition', ...
            'Theorem 4: invasive plant condition', ...
            'Theorem 4: rabbit invasion condition'};


    %% CASE 3: THEOREM 6

    elseif type == 3


        phiU = U;
        phiV = V;

        F = a2*p2*phiV+a1*p1*phiU-m1;

        % Analytical quartic coefficients (Appendix B.3)

        A1 = (K1*r2*phiV+K2*r1*phiU)/(K1*K2);

        A2 = ( ...
            K1*K2*m3*( ...
                c1*s1*F ...
                +a2^2*p2*phiV ...
                +a1^2*p1*phiU) ...
            +(1-alpha1*alpha2)*c1*r1*r2*s1*phiU*phiV ...
            )/(K1*K2*c1*s1);

        A3 = m3/(K1*K2*c1*s1)*( ...
            K2*r1*phiU*( ...
                c1*s1*F ...
                +a2*(a2*p2-a1*alpha1*p1)*phiV) ...
            +K1*r2*phiV*( ...
                c1*s1*F ...
                +a1*(a1*p1-a2*alpha2*p2)*phiU));

        A4 = ( ...
            (1-alpha1*alpha2)*m3*r1*r2 ...
            *phiU*phiV*F)/(K1*K2);

        analytical_coeff = [1 A1 A2 A3 A4];

        % Quartic Routh-Hurwitz conditions

        RH1 = A1;
        RH2 = A2;
        RH3 = A3;
        RH4 = A4;

        RH5 = A1*A2-A3;

        RH6 = A1*A2*A3-A3^2-A1^2*A4;

        rh_values = [RH1 RH2 RH3 RH4 RH5 RH6];

        rh_labels = { ...
            'a1_hat > 0', ...
            'a2_hat > 0', ...
            'a3_hat > 0', ...
            'a4_hat > 0', ...
            'a1_hat*a2_hat-a3_hat > 0', ...
            'Delta3 > 0'};

        % Existence conditions: Theorem 5

        E1 = 1-alpha1*alpha2;

        E2 = K1*r2*(c1*r1*s1-a1*m3) ...
             -K2*alpha1*r1*(c1*r2*s1-a2*m3);

        E3 = K2*r1*(c1*r2*s1-a2*m3) ...
             -K1*alpha2*r2*(c1*r1*s1-a1*m3);

        E4 = F;

        % Stability conditions: Theorem 6

        lambdaY = -gamma+phiV*b2*q2 ...
                  +phiU*b1*q1-m2-Z*c2;

        S1 = 1-alpha1*alpha2;

        S2 = -c1*lambdaY;

        S3 = a2*p2-a1*alpha1*p1;

        S4 = a1*p1-a2*alpha2*p2;

        condition_values = [E1 E2 E3 E4 S1 S2 S3 S4];

        condition_labels = { ...
            'Theorem 5: condition 1', ...
            'Theorem 5: condition 2', ...
            'Theorem 5: condition 3', ...
            'Theorem 5: condition 4', ...
            'Theorem 6: condition 1', ...
            'Theorem 6: rabbit invasion condition', ...
            'Theorem 6: condition 3', ...
            'Theorem 6: condition 4'};


    else
        error('Unknown equilibrium type.');
    end

    %% COMPARE ANALYTICAL AND NUMERICAL COEFFICIENTS
    J = foodweb_jacobian(x,P);
    if type == 1
        numerical_coeff = coeff;
    elseif type == 2
        numerical_coeff = real(poly(J([1 3 5],[1 3 5])));
    else
        numerical_coeff = real(poly(J([1 2 3 5],[1 2 3 5])));
    end

    result.coefficients = analytical_coeff;
    result.numericalCoefficients = numerical_coeff;
    result.coefficientError = norm(analytical_coeff-numerical_coeff,inf);
    result.rhLabels = rh_labels;
    result.rhValues = rh_values;
    result.rhPassed = isfinite(rh_values) & rh_values > 0;
    result.rhSatisfied = all(result.rhPassed);

    if type == 1
        result.conditionLabels = {};
        result.conditionValues = [];
        result.conditionPassed = [];
    else
        result.conditionLabels = condition_labels;
        result.conditionValues = condition_values;
        result.conditionPassed = ...
            isfinite(condition_values) & condition_values > 0;
    end
    result.theoremSatisfied = ...
        result.rhSatisfied && all(result.conditionPassed);
end

function s = yesno(tf)
    if tf, s='YES'; else, s='NO'; end
end
