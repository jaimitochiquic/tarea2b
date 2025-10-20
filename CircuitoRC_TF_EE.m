%% =====================================================
%   Cálculo simbólico y numérico de G(s) = C(sI-A)^-1 B
%   con simulación temporal, polos, ceros y gráficas
% =====================================================

clear; clc; close all;
syms R1 R2 C1 C2 s

%% --- Sección simbólica: derivar G(s) ---
A = [ -(1/C1)*(1/R1 + 1/R2),  1/(R2*C1);
       1/(R2*C2),             -1/(R2*C2)];
B = [1/(R1*C1); 0];
C = [0 1];
D = 0;

I = eye(2);
sIA = s*I - A;

% Determinante y adjunta
det_sIA = simplify(det(sIA));
adj_sIA = simplify([ sIA(2,2), -sIA(1,2); -sIA(2,1), sIA(1,1) ]);

disp('------------------------------------------')
disp('Determinante det(sI-A):')
pretty(det_sIA)

disp('**************************************')
disp('Adjunta adj(sI-A):')
pretty(adj_sIA)

% Función de transferencia simbólica
Gs = simplify((C * adj_sIA * B) / det_sIA);
disp('***************************************')
disp('=== FUNCIÓN DE TRANSFERENCIA SIMBÓLICA G(s) ===')
pretty(Gs)

%% --- Sección numérica: espacio de estados y gráficos ---
% Parámetros reales (unidades SI)
R1 = 1e3; R2 = 2e3;  % [Ω]
C1 = 1e-6; C2 = 2e-6; % [F]

% Mostrar tabla de valores de componentes
disp('------------------------------------------')
disp('=== VALORES DE LOS COMPONENTES ===')
fprintf('┌─────────────┬──────────┬────────────┐\n');
fprintf('│ Componente  │  Valor   │   Unidad   │\n');
fprintf('├─────────────┼──────────┼────────────┤\n');
fprintf('│     R1      │  %4.0f    │     Ω      │\n', R1);
fprintf('│     R2      │  %4.0f    │     Ω      │\n', R2);
fprintf('│     C1      │  %3.1f     │     μF     │\n', C1*1e6);
fprintf('│     C2      │  %3.1f     │     μF     │\n', C2*1e6);
fprintf('└─────────────┴──────────┴────────────┘\n');

% Matrices numéricas
A_num = [ -(1/C1)*(1/R1 + 1/R2),  1/(R2*C1);
           1/(R2*C2),             -1/(R2*C2)];
B_num = [1/(R1*C1); 0];
C_num = [0 1];
D_num = 0;


%% Calculando G(s) mediante funciones de matlab
% Crear modelo  dinámico en espacio de estados
    %   x˙(t) = A·x(t) + B·u(t)
    %   y(t)  = C·x(t) + D·u(t)
sys_ss = ss(A_num,B_num,C_num,D_num);

% Convertir a función de transferencia numérica
 % G(s) = C (sI - A)^(-1) B + D
G_tf = tf(sys_ss);

disp('------------------------------------------')
disp('=== FUNCIÓN DE TRANSFERENCIA NUMÉRICA ===')
G_tf

% Calcular polos y ceros
p = pole(G_tf);
z = zero(G_tf);

fprintf('┌────────────────────────────────────────┐\n');
fprintf('│              POLOS DEL SISTEMA         │\n');
fprintf('├────────────────────────────────────────┤\n');
disp(p)

fprintf('┌────────────────────────────────────────┐\n');
fprintf('│              CEROS DEL SISTEMA         │\n');
fprintf('├────────────────────────────────────────┤\n');
if isempty(z)
    disp('Ninguno (sistema de segundo orden tipo RC).')
else
    disp(z)
end

t = 0:1e-4:0.1;          % vector temporal [s]
u = ones(size(t));        % entrada escalón unitario
[y, t_out, x] = lsim(sys_ss, u, t);  % salida y estados
Vc1 = x(:,1);  % x1 = Vc1 (voltaje en capacitor C1)
Vc2 = x(:,2);  % x2 = Vc2 (voltaje en capacitor C2)
i1_approx = gradient(Vc1, t_out) * C1;  % i1(t) = C1 * dVc1/dt
i2_approx = gradient(Vc2, t_out) * C2;  % i2(t) = C2 * dVc2/dt


%% --- Figura A: Salida Del Sistema ---
figure();

subplot(2,2,1);
step(G_tf);
title('Respuesta al Escalón (V_{C2}(t))');
xlabel('Tiempo [s]'); 
ylabel('V_{C2}(t) [V]');
grid on;

subplot(2,2,2);
% Obtener datos de la respuesta al escalón
[step_response, step_time] = step(G_tf);
plot(step_time, step_response, 'k-', 'LineWidth', 2.5);
hold on;
plot(t_out, Vc1, 'r-', 'LineWidth', 1.5);
plot(t_out, Vc2, 'b-', 'LineWidth', 1.5);
title('Respuesta al Escalón y Variables de Estado');
xlabel('Tiempo [s]');  ylabel('Voltaje [V]');
legend('Escalón: V_{C2}(t)', 'x_1(t) = V_{C1}(t)', 'x_2(t) = V_{C2}(t)', 'Location', 'best');
grid on; xlim([0 max(step_time)]);

subplot(2,2,3);
impulse(G_tf);
title('Respuesta al Impulso - V_{C2}(t)');
xlabel('Tiempo [s]');  ylabel('V_{C2}(t) [V]'); grid on;

subplot(2,2,4);
plot(Vc1, Vc2, 'g', 'LineWidth', 2);
hold on;
plot(Vc1(1), Vc2(1), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(Vc1(end), Vc2(end), 'bs', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
title('Plano de Fase: V_{C2}(t) vs V_{C1}(t)');
xlabel('V_{C1}(t) [V]');
ylabel('V_{C2}(t) [V]');
legend('Trayectoria', 'Punto Inicial', 'Punto Final', 'Location', 'best');
grid on;

%% --- Figura 1: Corrientes en el sistema ---
figure();
subplot(2,3,1);
plot(t_out, i1_approx, 'r', 'LineWidth', 2);
title('Corriente i_1(t) en C_1');
xlabel('Tiempo [s]');
ylabel('i_1(t) [A]');
grid on;

subplot(2,3,2);
plot(t_out, i2_approx, 'b', 'LineWidth', 2);
title('Corriente i_2(t) en C_2 (i2(t) = C2 * dVc2/dt)');
xlabel('Tiempo [s]');
ylabel('i_2(t) [A]');
grid on;

subplot(2,3,3);
pzmap(G_tf);
title('Mapa de Polos y Ceros');
grid on;

subplot(2,3,4);
plot(Vc1, i1_approx, 'r', 'LineWidth', 2);
title('i_1 vs V_{C1}');
xlabel('V_{C1}(t) [V]');
ylabel('i_1(t) [A]');
grid on;

subplot(2,3,5);
plot(Vc2, i2_approx, 'b', 'LineWidth', 2);
title('i_2 vs V_{C2}');
xlabel('V_{C2}(t) [V]');
ylabel('i_2(t) [A]');
grid on;

subplot(2,3,6);
bode(G_tf);
title('Diagrama de Bode');
grid on;

