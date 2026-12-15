function plot_fox_threshold_from_mat()
% PLOT_FOX_THRESHOLD_FROM_MAT
% Load previously saved results from:
%   fox_threshold_sensitivity_results.mat
% and create the three-panel figure without recomputing the model.

clc;

%% Load results
load('fox_threshold_sensitivity_results.mat','results');

%% Baseline values
p_base = 0.03;
q_base = 0.05;
s_base = 0.10;

%% Create figure
fig = figure('Color','w','Units','pixels','Position',[80 80 2200 700]);

% -------- Panel 1: p --------
subplot(1,3,1);
hold on;
plot(results.p.p, results.p.gamma_extinction, 'ko-', ...
    'LineWidth', 2, 'MarkerFaceColor', 'k', 'MarkerSize', 6);
xline(p_base, 'r--', 'LineWidth', 1.5);
set(gca, 'FontSize', 30, 'LineWidth', 1.5);
xlabel('');
ylabel('');
grid on;
box on;
hold off;

% -------- Panel 2: q --------
subplot(1,3,2);
hold on;
plot(results.q.q, results.q.gamma_extinction, 'ko-', ...
    'LineWidth', 2, 'MarkerFaceColor', 'k', 'MarkerSize', 6);
xline(q_base, 'r--', 'LineWidth', 1.5);
set(gca, 'FontSize', 30, 'LineWidth', 1.5);
xlabel('');
ylabel('');
grid on;
box on;
hold off;

% -------- Panel 3: s --------
subplot(1,3,3);
hold on;
plot(results.s.s, results.s.gamma_extinction, 'ko-', ...
    'LineWidth', 2, 'MarkerFaceColor', 'k', 'MarkerSize', 6);
xline(s_base, 'r--', 'LineWidth', 1.5);
set(gca, 'FontSize', 30, 'LineWidth', 1.5);
xlabel('');
ylabel('');
grid on;
box on;
hold off;

%% Save as EPS
set(fig,'PaperPositionMode','auto');
print(fig,'fox_threshold_sensitivity_p_q_s.eps','-depsc','-painters');

fprintf('Figure saved as fox_threshold_sensitivity_p_q_s.eps\n');

end