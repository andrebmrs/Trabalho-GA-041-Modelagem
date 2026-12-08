clc; clear; close all;

% Configurações globais de fonte
set(0, 'defaultAxesFontSize', 14);
set(0, 'defaultTextFontSize', 14);

% Parâmetros do modelo (unidades SI)
g = 9.81;
L = 0.075;
wn = sqrt(g / L);
T_lin = 2 * pi * sqrt(L / g); % Período aproximado / natural (pequenos ângulos) [s]
f = @(t) 0;

% Intervalo de tempo e múltiplos do período linear
tspan = linspace(0, 5, 5000);
periodos_lin = T_lin : T_lin : max(tspan);

% Sistemas de EDOs Sem Forçamento: Não Linear Exato vs Linearizado
rhs_nl  = @(t, Z) [Z(2); f(t) - wn^2 * sin(Z(1))];
rhs_lin = @(t, Z) [Z(2); f(t) - wn^2 * Z(1)];

%% ========================================================================
%% PARTE A: ESTUDOS DO MODELO LINEARIZADO
%% ========================================================================

% --- 1. Série Temporal Base (10° em repouso) com marcação de T_lin ---
theta0_base = deg2rad(10);
dtheta0_base = 0;
[~, Z_base] = ode45(rhs_lin, tspan, [theta0_base, dtheta0_base]);

figure(1);

subplot(2, 1, 1);
plot(tspan, Z_base(:, 1), 'b-', 'LineWidth', 1.5);
hold on;
yl1_lin = ylim;
for k = 1:length(periodos_lin)
    line([periodos_lin(k) periodos_lin(k)], yl1_lin, 'Color', [0.4 0.4 0.4], ...
         'LineStyle', '--', 'LineWidth', 1, 'HandleVisibility', 'off');
end
text(T_lin/2, yl1_lin(2)*0.82, sprintf('\\leftarrow T_{lin} = %.3f s \\rightarrow', T_lin), ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');
grid on;
ylabel('\theta [rad]');
title(sprintf('Modelo Linear: Séries Temporais (\\theta_0 = %.0f°, T_{lin} = 2\\pi\\surd(L/g))', ...
      rad2deg(theta0_base)));

subplot(2, 1, 2);
plot(tspan, Z_base(:, 2), 'r-', 'LineWidth', 1.5);
hold on;
yl2_lin = ylim;
for k = 1:length(periodos_lin)
    line([periodos_lin(k) periodos_lin(k)], yl2_lin, 'Color', [0.4 0.4 0.4], ...
         'LineStyle', '--', 'LineWidth', 1, 'HandleVisibility', 'off');
end
text(T_lin/2, yl2_lin(2)*0.82, sprintf('\\leftarrow T_{lin} = %.3f s \\rightarrow', T_lin), ...
     'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
     'BackgroundColor', 'w', 'EdgeColor', 'k');
grid on;
xlabel('Tempo t [s]');
ylabel('d\theta/dt [rad/s]');

% --- 2. Espaço de Fase Linear: Múltiplas CIs e Múltiplos Comprimentos L ---
figure(2);
cores_lin = lines(5);

subplot(1, 2, 1);
hold on;
condicoes_iniciais = [
    deg2rad(5),   0.0;
    deg2rad(10),  0.0;
    deg2rad(15),  0.5;
    deg2rad(5),  -1.5;
    deg2rad(20),  1.0
];

for i = 1:size(condicoes_iniciais, 1)
    ci = condicoes_iniciais(i, :);
    [~, Z_ci] = ode45(rhs_lin, tspan, ci);
    plot(Z_ci(:, 1), Z_ci(:, 2), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('\\theta_0 = %.0f°, d\\theta_0 = %.1f rad/s', rad2deg(ci(1)), ci(2)));
    plot(ci(1), ci(2), 'o', 'Color', cores_lin(i, :), 'MarkerFaceColor', cores_lin(i, :), ...
         'HandleVisibility', 'off');
end
grid on;
xlabel('\theta [rad]');
ylabel('d\theta/dt [rad/s]');
title(sprintf('Espaço de Fase (Linear): Variando CIs (L = %.3f m)', L));
legend('Location', 'best');

subplot(1, 2, 2);
hold on;
lista_L = [0.05, 0.075, 0.12];
ci_fixa = [deg2rad(15), 0];

for i = 1:length(lista_L)
    L_atual = lista_L(i);
    wn_atual = sqrt(g / L_atual);
    rhs_L = @(t, Z) [Z(2); f(t) - wn_atual^2 * Z(1)];

    [~, Z_L] = ode45(rhs_L, tspan, ci_fixa);
    plot(Z_L(:, 1), Z_L(:, 2), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('L = %.3f m', L_atual));
end
plot(ci_fixa(1), ci_fixa(2), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'Início (15°, 0 rad/s)');
grid on;
xlabel('\theta [rad]');
ylabel('d\theta/dt [rad/s]');
title('Espaço de Fase (Linear): Variando L (\theta_0 = 15°, d\theta_0 = 0 rad/s)');
legend('Location', 'best');

% --- 3. Séries Temporais Lineares Variando o Comprimento L ---
figure(3);

for i = 1:length(lista_L)
    L_atual = lista_L(i);
    wn_atual = sqrt(g / L_atual);
    T_atual = 2 * pi * sqrt(L_atual / g);
    rhs_L = @(t, Z) [Z(2); f(t) - wn_atual^2 * Z(1)];

    [~, Z_L] = ode45(rhs_L, tspan, ci_fixa);

    subplot(2, 1, 1);
    hold on;
    plot(tspan, Z_L(:, 1), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('L = %.3f m (T = %.3f s)', L_atual, T_atual));

    subplot(2, 1, 2);
    hold on;
    plot(tspan, Z_L(:, 2), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('L = %.3f m', L_atual));
end

subplot(2, 1, 1);
grid on;
ylabel('\theta [rad]');
title('Modelo Linear: Séries Temporais Variando L (\theta_0 = 15°, d\theta_0 = 0 rad/s)');
legend('Location', 'eastoutside');

subplot(2, 1, 2);
grid on;
xlabel('Tempo t [s]');
ylabel('d\theta/dt [rad/s]');
legend('Location', 'eastoutside');

% --- 4. Séries Temporais Lineares Variando Velocidade Inicial / Impulso ---
figure(4);
theta0_fixo = deg2rad(10);
velocidades_iniciais = [-2.0, 0.0, 2.0]; % [rad/s]

for i = 1:length(velocidades_iniciais)
    dth0_atual = velocidades_iniciais(i);
    [~, Z_vel] = ode45(rhs_lin, tspan, [theta0_fixo, dth0_atual]);

    subplot(2, 1, 1);
    hold on;
    plot(tspan, Z_vel(:, 1), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('d\\theta_0 = %+.1f rad/s', dth0_atual));

    subplot(2, 1, 2);
    hold on;
    plot(tspan, Z_vel(:, 2), 'Color', cores_lin(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('d\\theta_0 = %+.1f rad/s', dth0_atual));
end

subplot(2, 1, 1);
grid on;
ylabel('\theta [rad]');
title(sprintf('Modelo Linear: Efeito do Impulso Inicial (\\theta_0 = 10°, L = %.3f m)', L));
legend('Location', 'eastoutside');

subplot(2, 1, 2);
grid on;
xlabel('Tempo t [s]');
ylabel('d\theta/dt [rad/s]');
legend('Location', 'eastoutside');

% --- 5. Resposta Linear para Ângulos Iniciais Maiores (Isocronismo) ---
figure(5);
angulos_grandes = [5, 15, 30, 45];
cores_ag = lines(length(angulos_grandes));

hold on;
for i = 1:length(angulos_grandes)
    th0 = deg2rad(angulos_grandes(i));
    [~, Z_ang] = ode45(rhs_lin, tspan, [th0, 0]);
    plot(tspan, Z_ang(:, 1), 'Color', cores_ag(i, :), 'LineWidth', 1.6, ...
         'DisplayName', sprintf('\\theta_0 = %d°', angulos_grandes(i)));
end

yl5 = ylim;
for k = 1:length(periodos_lin)
    line([periodos_lin(k) periodos_lin(k)], yl5, 'Color', [0.4 0.4 0.4], ...
         'LineStyle', '--', 'LineWidth', 1, 'HandleVisibility', 'off');
end

grid on;
xlabel('Tempo t [s]');
ylabel('\theta [rad]');
title(sprintf('Modelo Linear: Ângulos Maiores e Isocronismo (T_{lin} = %.3f s)', T_lin));
legend('Location', 'eastoutside');

%% ========================================================================
%% PARTE B: COMPARAÇÃO NÃO LINEAR VS LINEARIZADO
%% ========================================================================

angulos_deg = [5, 15, 30, 45, 60];
n_ang = length(angulos_deg);
cores_nl = lines(n_ang);

theta_nl    = zeros(length(tspan), n_ang);
dtheta_nl   = zeros(length(tspan), n_ang);
theta_lin   = zeros(length(tspan), n_ang);
dtheta_lin  = zeros(length(tspan), n_ang);

for i = 1:n_ang
    th0 = deg2rad(angulos_deg(i));

    [~, Z_nl] = ode45(rhs_nl, tspan, [th0, 0]);
    theta_nl(:, i)  = Z_nl(:, 1);
    dtheta_nl(:, i) = Z_nl(:, 2);

    [~, Z_lin] = ode45(rhs_lin, tspan, [th0, 0]);
    theta_lin(:, i)  = Z_lin(:, 1);
    dtheta_lin(:, i) = Z_lin(:, 2);

end

% --- 6. Séries Temporais (Modelo Não Linear) com linhas a cada período T_lin ---
figure(6);

subplot(2, 1, 1);
hold on;
for i = 1:n_ang
    plot(tspan, theta_nl(:, i), 'Color', cores_nl(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('\\theta_0 = %d°', angulos_deg(i)));
end
yl1_nl = ylim;
for k = 1:length(periodos_lin)
    line([periodos_lin(k) periodos_lin(k)], yl1_nl, 'Color', [0.3 0.3 0.3], ...
         'LineStyle', '--', 'LineWidth', 1, 'HandleVisibility', 'off');
    text(periodos_lin(k), yl1_nl(2)*0.90, sprintf(' %dT_{lin}', k), ...
         'FontSize', 10, 'FontWeight', 'bold', 'Color', [0.2 0.2 0.2]);
end
grid on;
ylabel('\theta [rad]');
title(sprintf('Modelo Não Linear: Séries Temporais (T_{lin} = %.3f s)', T_lin));
legend('Location', 'eastoutside');

subplot(2, 1, 2);
hold on;
for i = 1:n_ang
    plot(tspan, dtheta_nl(:, i), 'Color', cores_nl(i, :), 'LineWidth', 1.5, ...
         'DisplayName', sprintf('\\theta_0 = %d°', angulos_deg(i)));
end
yl2_nl = ylim;
for k = 1:length(periodos_lin)
    line([periodos_lin(k) periodos_lin(k)], yl2_nl, 'Color', [0.3 0.3 0.3], ...
         'LineStyle', '--', 'LineWidth', 1, 'HandleVisibility', 'off');
end
grid on;
xlabel('Tempo t [s]');
ylabel('d\theta/dt [rad/s]');
legend('Location', 'eastoutside');

% --- 7. Espaço de Fase: Não Linear (sólida) vs Linearizado (tracejada) ---
figure(7);
hold on;

for i = 1:n_ang
    plot(theta_nl(:, i), dtheta_nl(:, i), '-', 'Color', cores_nl(i, :), 'LineWidth', 1.6, ...
         'DisplayName', sprintf('\\theta_0 = %d° (Não Linear)', angulos_deg(i)));

    plot(theta_lin(:, i), dtheta_lin(:, i), '--', 'Color', cores_nl(i, :), 'LineWidth', 1.2, ...
         'DisplayName', sprintf('\\theta_0 = %d° (Linear)', angulos_deg(i)));

    plot(theta_nl(1, i), dtheta_nl(1, i), 'o', 'Color', cores_nl(i, :), ...
         'MarkerFaceColor', cores_nl(i, :), 'HandleVisibility', 'off');
end

grid on;
xlabel('\theta [rad]');
ylabel('d\theta/dt [rad/s]');
title('Espaço de Fase: Modelo Completo (Sólido) vs Linearizado (Tracejado)');
legend('Location', 'eastoutside');

% --- 8. Comparação Direta na Série Temporal: Não Linear vs Linearizado ---
figure(8);
indices_comp = [1, 2, 3, 4]; % 5°, 15°, 30°, 45°

for idx = 1:length(indices_comp)
    i = indices_comp(idx);

    subplot(2, 2, idx);
    hold on;
    plot(tspan, theta_nl(:, i), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Completo (Não Linear)');
    plot(tspan, theta_lin(:, i), 'r--', 'LineWidth', 1.3, 'DisplayName', 'Linearizado');

    yl_c = ylim;
    for k = 1:length(periodos_lin)
        line([periodos_lin(k) periodos_lin(k)], yl_c, 'Color', [0.7 0.7 0.7], ...
             'LineStyle', ':', 'HandleVisibility', 'off');
    end

    grid on;
    if idx > 2
        xlabel('Tempo t [s]');
    end
    if mod(idx, 2) == 1
        ylabel('\theta [rad]');
    end
    title(sprintf('\\theta_0 = %d°', angulos_deg(i)));
    if idx == 1
        legend('Location', 'southeast');
    end
end

%% ========================================================================
%% PARTE C: SISTEMA COM FORÇAMENTO EXTERNO
%% ========================================================================

ci_forc = [deg2rad(5), 0]; % Condição inicial comum (5° em repouso)
A_forc  = 15.0;            % Amplitude de aceleração angular do forçamento [rad/s^2]

% Referência livre (sem forçamento)
[~, Z_livre] = ode45(rhs_nl, tspan, ci_forc);

% --- 9. Caso 1: Forçamento Periódico Ressonante (T_f = T_lin) ---
Tf_res    = T_lin;
wf_res    = 2 * pi / Tf_res; % Igual a wn
rhs_nl_f_res = @(t, Z) [Z(2); A_forc * sin(wf_res * t) - wn^2 * sin(Z(1))];
[~, Z_f_res] = ode45(rhs_nl_f_res, tspan, ci_forc);

% Referência linear (com forçamento)
rhs_l_f_res = @(t, Z) [Z(2); A_forc * sin(wf_res * t) - wn^2 * Z(1)];
[~, Z_lin_forc] = ode45(rhs_l_f_res, tspan, ci_forc);


figure(9);

subplot(1, 2, 1);
hold on;
plot(tspan, Z_f_res(:, 1), 'b-', 'LineWidth', 1.6, 'DisplayName', 'Forçado (T_f = T_{lin})');
plot(tspan, Z_livre(:, 1), 'r--', 'LineWidth', 1.1, 'DisplayName', 'Livre (sem força)');
plot(tspan, Z_lin_forc(:, 1), 'k-.', 'LineWidth', 1.1, 'DisplayName', 'Linearizado Forçado');
grid on;
xlabel('Tempo t [s]');
ylabel('\theta [rad]');
title(sprintf('Série Temporal: Ressonante (T_f = %.3f s)', Tf_res));
legend('Location', 'best');

subplot(1, 2, 2);
hold on;
plot(Z_f_res(:, 1), Z_f_res(:, 2), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Forçado (T_f = T_{lin})');
plot(Z_livre(:, 1), Z_livre(:, 2), 'r--', 'LineWidth', 1.1, 'DisplayName', 'Livre (sem força)');
plot(Z_lin_forc(:, 1), Z_lin_forc(:, 2), 'k-.', 'LineWidth', 1.1, 'DisplayName', 'Linearizado Forçado');
plot(ci_forc(1), ci_forc(2), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'CI (5°, 0)');
grid on;
xlabel('\theta [rad]');
ylabel('d\theta/dt [rad/s]');
title('Espaço de Fase: Forçamento Ressonante');
legend('Location', 'best');

% --- 10. Caso 2: Forçamento Periódico de Alta Frequência (T_f < T_lin) ---
Tf_rap    = 0.4 * T_lin;     % Período menor (frequência 2.5x maior)
wf_rap    = 2 * pi / Tf_rap;
rhs_f_rap = @(t, Z) [Z(2); A_forc * sin(wf_rap * t) - wn^2 * sin(Z(1))];
[~, Z_f_rap] = ode45(rhs_f_rap, tspan, ci_forc);

figure(10);

subplot(1, 2, 1);
hold on;
plot(tspan, Z_f_rap(:, 1), 'r-', 'LineWidth', 1.6, 'DisplayName', sprintf('Forçado (T_f = %.3f s)', Tf_rap));
plot(tspan, Z_livre(:, 1), 'k--', 'LineWidth', 1.1, 'DisplayName', 'Livre (sem força)');
grid on;
xlabel('Tempo t [s]');
ylabel('\theta [rad]');
title(sprintf('Série Temporal: Alta Frequência (T_f = 0.4 T_{lin} = %.3f s)', Tf_rap));
legend('Location', 'best');

subplot(1, 2, 2);
hold on;
plot(Z_f_rap(:, 1), Z_f_rap(:, 2), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Forçado (T_f < T_{lin})');
plot(Z_livre(:, 1), Z_livre(:, 2), 'k--', 'LineWidth', 1.1, 'DisplayName', 'Livre (sem força)');
plot(ci_forc(1), ci_forc(2), 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'CI (5°, 0)');
grid on;
xlabel('\theta [rad]');
ylabel('d\theta/dt [rad/s]');
title('Espaço de Fase: Forçamento Rápido');
legend('Location', 'best');

%% ========================================================================
%% SALVAR TODAS AS FIGURAS EM ALTA RESOLUÇÃO
%% ========================================================================
figuras = 1:10;
nomes   = {'01_linear_series_temporais.png', ...
           '02_linear_espaco_fase.png', ...
           '03_linear_variacao_L.png', ...
           '04_linear_variacao_impulso.png', ...
           '05_linear_angulo_elevado.png', ...
           '06_series_temporais.png', ...
           '07_espacos_de_fase.png', ...
           '08_linear_vs_nlinear.png', ...
           '09_nlinear_forcamento_ressonante.png', ...
           '10_nlinear_forcamento_rapido.png'};

for i = 1:length(figuras)
    figure(figuras(i));
    set(gcf, 'Position', [100, 100, 1200, 650]);
    print(nomes{i}, '-dpng', '-r300');
end
