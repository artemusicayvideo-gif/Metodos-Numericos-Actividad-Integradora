% ==================================================================
% ACTIVIDAD INTEGRADORA - METODOS NUMERICOS (UNRC)
% Proyecto: Optimizacion del rendimiento energetico "Sol del Norte"
% Alumna: Viviana Selene Reyes Cienega | Matricula: 25123768-1 | Grupo: 302
% Docente: Hector Manuel Amaya Leon
% ==================================================================
clc; clear; close all;

%% ETAPA 1: INTERPOLACION CUADRATICA DE LAGRANGE Y AUDITORIA DE ERROR
fprintf('=== ETAPA 1: INTERPOLACION DE LAGRANGE Y AUDITORIA DE ERROR ===\n');
meses = [8, 10, 11];
H_datos = [3.60, 3.80, 4.50];
mes_obj = 9;

n_lag = length(meses);
L = ones(1, n_lag);
for i = 1:n_lag
    for j = 1:n_lag
        if j ~= i
            L(i) = L(i) * (mes_obj - meses(j)) / (meses(i) - meses(j));
        end
    end
end
H_interp = sum(H_datos .* L);
H_real = 3.15;

err_abs = abs(H_real - H_interp);
err_rel = err_abs / H_real;
err_porc = err_rel * 100;
Hd = min(H_interp, H_real);

fprintf('H interpolado (septiembre): %.4f h/dia\n', H_interp);
fprintf('H real (auditoria):         %.4f h/dia\n', H_real);
fprintf('Error absoluto:             %.4f h/dia\n', err_abs);
fprintf('Error relativo:             %.6f\n', err_rel);
fprintf('Error porcentual:           %.2f%%\n', err_porc);
fprintf('Valor conservador Hd:       %.4f h/dia\n\n', Hd);

%% ETAPA 2: SISTEMA LINEAL Ax = b MEDIANTE GAUSS-SEIDEL
fprintf('=== ETAPA 2: DISTRIBUCION ELECTRICA POR GAUSS-SEIDEL ===\n');
A = [ 1,    -0.05, -0.02,  0;
     -0.03,  1,    -0.04, -0.01;
     -0.02, -0.03,  1,    -0.04;
      0,    -0.02, -0.05,  1];
b = [420; 260; 180; 140];

x = zeros(4, 1);
tol_gs = 1e-6;
max_iter_gs = 100;

fprintf('Rep |     x1     |     x2     |     x3     |     x4     |  Cambio Max\n');
fprintf('------------------------------------------------------------------------\n');
for k = 1:max_iter_gs
    x_ant = x;
    for i = 1:4
        suma = A(i, :) * x - A(i, i) * x(i);
        x(i) = (b(i) - suma) / A(i, i);
    end
    diff_inf = norm(x - x_ant, inf);
    fprintf('%3d | %10.4f | %10.4f | %10.4f | %10.4f | %10.6f\n', ...
            k, x(1), x(2), x(3), x(4), diff_inf);
    if diff_inf < tol_gs
        iter_gs = k;
        break;
    end
end

r = A * x - b;
E_bruta_total = sum(x);
E_obj = 1.10 * E_bruta_total;

fprintf('\nConvergencia alcanzada en %d repeticiones\n', iter_gs);
fprintf('Norma del residuo ||Ax-b||_inf: %.2e\n', norm(r, inf));
fprintf('Energia bruta total sum(x):     %.4f kWh/dia\n', E_bruta_total);
fprintf('Energia objetivo E_obj (+10%%):  %.4f kWh/dia\n\n', E_obj);

%% ETAPA 3: CAPACIDAD INSTALADA P POR METODO DE BISECCION
fprintf('=== ETAPA 3: DIMENSIONAMIENTO FOTOVOLTAICO POR BISECCION ===\n');
E_pv = @(P) Hd .* P .* (0.82 - 0.00008 .* P);
f_bal = @(P) E_pv(P) - E_obj;

a_bis = 400;
b_bis = 600;
tol_bis = 1e-3;
fa = f_bal(a_bis);
fb = f_bal(b_bis);

fprintf('Verificacion cambio de signo: f(400) = %.4f | f(600) = %.4f\n\n', fa, fb);
fprintf('Rep |      a      |      b      |      c      |     f(c)    | Semiancho\n');
fprintf('------------------------------------------------------------------------\n');

if fa * fb < 0
    iter_bis = 0;
    while true
        iter_bis = iter_bis + 1;
        c_bis = (a_bis + b_bis) / 2;
        fc = f_bal(c_bis);
        semiancho = (b_bis - a_bis) / 2;
        fprintf('%3d | %11.4f | %11.4f | %11.4f | %11.4f | %9.4f\n', ...
                iter_bis, a_bis, b_bis, c_bis, fc, semiancho);
        if semiancho < tol_bis || fc == 0
            P_calc = c_bis;
            break;
        elseif fa * fc < 0
            b_bis = c_bis;
            fb = fc;
        else
            a_bis = c_bis;
            fa = fc;
        end
    end
end

P_proy = 485;
E_proy = E_pv(P_proy);
ME_abs = E_proy - E_obj;
ME_porc = (ME_abs / E_obj) * 100;

fprintf('\nRepeticiones de biseccion:      %d\n', iter_bis);
fprintf('Capacidad matematica P_calc:    %.4f kWp\n', P_calc);
fprintf('Capacidad practica P_proy:      %.4f kWp\n', P_proy);
fprintf('Energia generada E_pv(P_proy):  %.4f kWh/dia\n', E_proy);
fprintf('Margen energetico absoluto:     +%.4f kWh/dia\n', ME_abs);
fprintf('Margen energetico porcentual:   +%.4f%%\n\n', ME_porc);

%% ETAPA 4: DIMENSIONAMIENTO DEL BANCO DE BATERIAS (RESILIENCIA 2 DIAS)
fprintf('=== ETAPA 4: BANCO DE BATERIAS PARA 2 DIAS ===\n');
E_prioridad = 1000;
Do = 0.80;
eta_bat = 0.90;
C_bat = (2 * E_prioridad) / (Do * eta_bat);
fprintf('Capacidad nominal requerida C_bat: %.4f kWh (Practico: 2780 kWh)\n', C_bat);

%% GRAFICAS DE VALIDACION INTEGRAL
% --- FIGURA 1: INTERPOLACION DE LAGRANGE (ETAPA 1) ---
figure(1);
m_vec = linspace(7.5, 11.5, 200);
L0 = ((m_vec - 10) .* (m_vec - 11)) ./ ((8 - 10) * (8 - 11));
L1 = ((m_vec - 8)  .* (m_vec - 11)) ./ ((10 - 8) * (10 - 11));
L2 = ((m_vec - 8)  .* (m_vec - 10)) ./ ((11 - 8) * (11 - 10));
H_curva = 3.60 * L0 + 3.80 * L1 + 4.50 * L2;

plot(m_vec, H_curva, 'b-', 'LineWidth', 2); hold on;
plot(meses, H_datos, 'ko', 'MarkerSize', 6, 'MarkerFaceColor', 'k');
plot(9, H_interp, 'rs', 'MarkerSize', 6, 'MarkerFaceColor', 'r');
plot(9, H_real, 'gd', 'MarkerSize', 6, 'MarkerFaceColor', 'g');
grid on;
title('Etapa 1: Interpolacion de Lagrange vs. Auditoria Real');
xlabel('Mes del año');
ylabel('Horas solares equivalentes H (h/dia)');
legend('Polinomio P2(x)', 'Datos base (Meses 8, 10, 11)', ...
       'Interpolado Sept. (3.50)', 'Real Auditoria (3.15)', 'Location', 'northwest');

% --- FIGURA 2: DEMANDA BRUTA POR RAMAL - GAUSS-SEIDEL (ETAPA 2) ---
figure(2);
bar(x, 0.55, 'FaceColor', [0.2, 0.5, 0.8]);
grid on;
set(gca, 'XTickLabel', {'Hospital', 'Bombeo agua', 'Alumbrado', 'Escuelas'});
xlabel('Servicios prioritarios de la microrred');
ylabel('Energia bruta diaria (kWh/dia)');
title('Etapa 2: Distribucion Electrica por Ramal (Gauss-Seidel)');
ylim([0, 500]);

% --- FIGURA 3: DIMENSIONAMIENTO POR BISECCION (ETAPA 3) ---
figure(3);
P_vec = linspace(400, 600, 200);
plot(P_vec, f_bal(P_vec), 'b-', 'LineWidth', 2); hold on;
plot([400, 600], [0, 0], 'k--', 'LineWidth', 1.2);
plot(P_calc, 0, 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r');
grid on;
title('Etapa 3: Metodo de Biseccion - Equilibrio f(P) = 0');
xlabel('Potencia instalada P (kWp)');
ylabel('Balance energetico f(P) [kWh/dia]');
legend('Balance f(P)', 'Equilibrio f(P) = 0', 'Raiz P = 482.83 kWp', 'Location', 'northwest');

