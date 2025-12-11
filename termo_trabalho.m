%% Dados fixos
W_net = 380e3;  % kW
T1_C = 480;  % °C
T1_K = T1_C + 273.15;
eta_t = 0.85;
eta_b = 0.70;
T_H = 567 + 273.15;
T_L = 27 + 273.15;
cp_water = 4.18;  % kJ/kg·K
Tin_cw = 15;
Tout_cw = 35;

%% Tabela de propriedades do vapor saturado (pressão em kPa)
P_sat_kpa = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100]';
hf = [29.3, 73.43, 101.0, 121.39, 137.75, 151.47, 163.36, 173.84, 183.28, 191.81, 225.93, 251.42, 271.93, 289.27, 317.62, 340.54, 359.93, 376.85, 391.94, 405.5, 417.65]';
hg = [2513.7, 2533.2, 2544.8, 2553.6, 2560.7, 2566.8, 2572.2, 2577.0, 2581.3, 2585.0, 2598.3, 2608.9, 2617.9, 2625.3, 2636.8, 2645.9, 2653.2, 2659.1, 2664.2, 2668.6, 2672.5]';
sf = [0.1059, 0.2606, 0.3545, 0.4224, 0.4762, 0.5208, 0.5591, 0.5925, 0.6223, 0.6490, 0.7549, 0.8320, 0.8932, 0.9441, 1.0261, 1.0912, 1.1454, 1.1921, 1.2330, 1.2696, 1.3028]';
sg = [8.975, 8.723, 8.577, 8.473, 8.393, 8.329, 8.275, 8.229, 8.189, 8.154, 8.008, 7.908, 7.830, 7.768, 7.671, 7.594, 7.532, 7.479, 7.433, 7.394, 7.359]';
vf = [0.001000, 0.001001, 0.001003, 0.001004, 0.001005, 0.001006, 0.001007, 0.001008, 0.001009, 0.001010, 0.001014, 0.001017, 0.001020, 0.001022, 0.001027, 0.001030, 0.001033, 0.001036, 0.001038, 0.001041, 0.001043]';

%% Função para calcular propriedades do ciclo (versão simplificada)
function [eta_th, eta_carnot, m_dot_v, m_dot_cw] = cycle_properties(P1_MPa, P2_kPa, T1_C, eta_t, eta_b, T_L, T_H, W_net, cp_water, Tin_cw, Tout_cw, P_sat_kpa, hf, hg, sf, sg, vf)
    % PROPRIEDADES NO PONTO 1 (ENTRADA DA TURBINA)
    % Valores típicos para vapor superaquecido a ~480°C
    h1_base = 3348;  % kJ/kg a 8 MPa
    s1_base = 6.88;  % kJ/kg·K a 8 MPa
    
    % Correção para pressão diferente
    P_correction = (P1_MPa / 8)^0.05;
    h1 = h1_base * P_correction;
    s1 = s1_base * (1 - 0.002*(P1_MPa - 8));
    
    % PROPRIEDADES NO PONTO 3 (LÍQUIDO SATURADO)
    h3 = interp1(P_sat_kpa, hf, P2_kPa, 'linear', 'extrap');
    v3 = interp1(P_sat_kpa, vf, P2_kPa, 'linear', 'extrap');
    s3 = interp1(P_sat_kpa, sf, P2_kPa, 'linear', 'extrap');
    s4 = interp1(P_sat_kpa, sg, P2_kPa, 'linear', 'extrap');
    
    % PONTO 2s: SAÍDA ISENTRÓPICA DA TURBINA
    if s1 <= s3
        h2s = h3;
    elseif s1 >= s4
        hg_val = interp1(P_sat_kpa, hg, P2_kPa, 'linear', 'extrap');
        h2s = hg_val + 1.872 * 50;
    else
        hg_val = interp1(P_sat_kpa, hg, P2_kPa, 'linear', 'extrap');
        x2s = (s1 - s3) / (s4 - s3);
        x2s = min(max(x2s, 0), 1);
        h2s = h3 + x2s * (hg_val - h3);
    end
    
    % TURBINA REAL
    h2 = h1 - eta_t * (h1 - h2s);
    w_t = h1 - h2;
    
    % BOMBA
    w_bs = v3 * (P1_MPa * 1000 - P2_kPa);
    w_b = w_bs / eta_b;
    h4 = h3 + w_b;
    
    % CALORES
    q_in = h1 - h4;
    q_out = h2 - h3;
    
    % EFICIÊNCIAS
    if q_in > 0 && (w_t - w_b) > 0
        eta_th = (w_t - w_b) / q_in;
    else
        eta_th = 0;
    end
    eta_carnot = 1 - T_L / T_H;
    
    % FLUXO DE MASSA DE VAPOR
    if (w_t - w_b) > 0
        m_dot_v = W_net / (w_t - w_b);
    else
        m_dot_v = 0;
    end
    
    % VAZÃO DE ÁGUA DE RESFRIAMENTO
    if (Tout_cw - Tin_cw) > 0
        m_dot_cw = m_dot_v * q_out / (cp_water * (Tout_cw - Tin_cw));
    else
        m_dot_cw = 0;
    end
end

%% LETRA g: Variar pressão do condensador (6 kPa a 100 kPa) com P1 = 8 MPa fixo
P1_fix = 8.0;
P2_range = linspace(6, 100, 50);

eta_th_g = zeros(size(P2_range));
eta_carnot_g = ones(size(P2_range)) * (1 - T_L/T_H);
m_dot_v_g = zeros(size(P2_range));
m_dot_cw_g = zeros(size(P2_range));

for i = 1:length(P2_range)
    [eta_th_g(i), ~, m_dot_v_g(i), m_dot_cw_g(i)] = ...
        cycle_properties(P1_fix, P2_range(i), T1_C, eta_t, eta_b, T_L, T_H, ...
                        W_net, cp_water, Tin_cw, Tout_cw, ...
                        P_sat_kpa, hf, hg, sf, sg, vf);
end

%% LETRA h: Variar pressão da caldeira (4 MPa a 24 MPa) com P2 = 8 kPa fixo
P2_fix = 8.0;
P1_range = linspace(4, 24, 50);

eta_th_h = zeros(size(P1_range));
eta_carnot_h = ones(size(P1_range)) * (1 - T_L/T_H);
m_dot_v_h = zeros(size(P1_range));
m_dot_cw_h = zeros(size(P1_range));

for i = 1:length(P1_range)
    [eta_th_h(i), ~, m_dot_v_h(i), m_dot_cw_h(i)] = ...
        cycle_properties(P1_range(i), P2_fix, T1_C, eta_t, eta_b, T_L, T_H, ...
                        W_net, cp_water, Tin_cw, Tout_cw, ...
                        P_sat_kpa, hf, hg, sf, sg, vf);
end

%% ===== GRÁFICOS LETRA g =====
% Figura 1: Eficiências vs Pressão do condensador
figure('Position', [100, 100, 900, 600], 'Name', 'Letra g - Eficiências');
plot(P2_range, eta_th_g*100, 'b-', 'LineWidth', 2);
hold on;
plot(P2_range, eta_carnot_g*100, 'r--', 'LineWidth', 2);
xlabel('Pressão do condensador (kPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('Eficiência (\%)', 'FontSize', 12, 'Interpreter', 'latex');
title('Eficiências térmica real e de Carnot vs Pressão do condensador', 'FontSize', 14, 'Interpreter', 'latex');
legend('$\eta_{th}$ real', '$\eta_{Carnot}$', 'Location', 'best', 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');
ylim([0 100]);
hold off;

% Figura 2: Fluxo de massa de vapor vs Pressão do condensador
figure('Position', [100, 100, 900, 600], 'Name', 'Letra g - Fluxo massa vapor');
plot(P2_range, m_dot_v_g, 'g-', 'LineWidth', 2);
xlabel('Pressão do condensador (kPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('$\dot{m}_v$ (kg/s)', 'FontSize', 12, 'Interpreter', 'latex');
title('Fluxo de massa de vapor vs Pressão do condensador', 'FontSize', 14, 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');

% Figura 3: Vazão de água de resfriamento vs Pressão do condensador
figure('Position', [100, 100, 900, 600], 'Name', 'Letra g - Vazão resfriamento');
plot(P2_range, m_dot_cw_g/1000, 'm-', 'LineWidth', 2);
xlabel('Pressão do condensador (kPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('$\dot{m}_{cw}$ ($\times 10^3$ kg/s)', 'FontSize', 12, 'Interpreter', 'latex');
title('Vazão de água de resfriamento vs Pressão do condensador', 'FontSize', 14, 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');

%% ===== GRÁFICOS LETRA h =====
% Figura 4: Eficiências vs Pressão da caldeira
figure('Position', [100, 100, 900, 600], 'Name', 'Letra h - Eficiências');
plot(P1_range, eta_th_h*100, 'b-', 'LineWidth', 2);
hold on;
plot(P1_range, eta_carnot_h*100, 'r--', 'LineWidth', 2);
xlabel('Pressão da caldeira (MPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('Eficiência (\%)', 'FontSize', 12, 'Interpreter', 'latex');
title('Eficiências térmica real e de Carnot vs Pressão da caldeira', 'FontSize', 14, 'Interpreter', 'latex');
legend('$\eta_{th}$ real', '$\eta_{Carnot}$', 'Location', 'best', 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');
ylim([0 100]);
hold off;

% Figura 5: Fluxo de massa de vapor vs Pressão da caldeira
figure('Position', [100, 100, 900, 600], 'Name', 'Letra h - Fluxo massa vapor');
plot(P1_range, m_dot_v_h, 'g-', 'LineWidth', 2);
xlabel('Pressão da caldeira (MPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('$\dot{m}_v$ (kg/s)', 'FontSize', 12, 'Interpreter', 'latex');
title('Fluxo de massa de vapor vs Pressão da caldeira', 'FontSize', 14, 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');

% Figura 6: Vazão de água de resfriamento vs Pressão da caldeira
figure('Position', [100, 100, 900, 600], 'Name', 'Letra h - Vazão resfriamento');
plot(P1_range, m_dot_cw_h/1000, 'm-', 'LineWidth', 2);
xlabel('Pressão da caldeira (MPa)', 'FontSize', 12, 'Interpreter', 'latex');
ylabel('$\dot{m}_{cw}$ ($\times 10^3$ kg/s)', 'FontSize', 12, 'Interpreter', 'latex');
title('Vazão de água de resfriamento vs Pressão da caldeira', 'FontSize', 14, 'Interpreter', 'latex');
grid on;
set(gca, 'FontSize', 11, 'TickLabelInterpreter', 'latex');

%% Mostrar resultados no console
fprintf('\n=== RESULTADOS DO CICLO TERMOELÉTRICO ===\n');
fprintf('Potência líquida: %.0f MW\n', W_net/1000);
fprintf('Temperatura entrada turbina: %.0f °C\n', T1_C);
fprintf('Eficiência Carnot: %.2f%%\n', (1 - T_L/T_H)*100);

[eta_th_nom, eta_carnot_nom, m_dot_v_nom, m_dot_cw_nom] = ...
    cycle_properties(8, 8, T1_C, eta_t, eta_b, T_L, T_H, W_net, cp_water, ...
                    Tin_cw, Tout_cw, P_sat_kpa, hf, hg, sf, sg, vf);

fprintf('\n--- Condições nominais (P1=8 MPa, P2=8 kPa) ---\n');
fprintf('Eficiência térmica real: %.2f%%\n', eta_th_nom*100);
fprintf('Fluxo massa vapor: %.2f kg/s\n', m_dot_v_nom);
fprintf('Vazão água resfriamento: %.2f ×10^3 kg/s\n', m_dot_cw_nom/1000);

%% Salvar os dados
save('resultados_ciclo_termoeletrica_final.mat', 'P2_range', 'eta_th_g', 'eta_carnot_g', ...
     'm_dot_v_g', 'm_dot_cw_g', 'P1_range', 'eta_th_h', 'eta_carnot_h', ...
     'm_dot_v_h', 'm_dot_cw_h');

fprintf('\nDados salvos em "resultados_ciclo_termoeletrica_final.mat"\n');
disp('Gráficos gerados com sucesso!');

