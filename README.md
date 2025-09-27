clear;
clc;

// Script básico McCabe-Thiele en Scilab

// 1. Definición de parámetros de entrada
xD = 0.949;      // Composición de destilado
xB = 0.076;      // Composición de fondos
zF = 0.146;      // Composición de alimentación
q = 1.1309;      // Calidad de alimentación (líquido saturado=1)
R = 5;           // Relación de reflujo
N = 100;         // Número de puntos para graficar

// 2. Curva de equilibrio definida manualmente
x_eq_data = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1];
y_eq_data = [0, 0.146, 0.268, 0.371, 0.459, 0.534, 0.599, 0.656, 0.704, 0.747, 0.785, 0.818, 0.848, 0.875, 0.899, 0.92, 0.939, 0.957, 0.972, 0.987, 1];

// Función interpolada para curva de equilibrio
function y=equilibrio(x)
    y = interp1(x_eq_data, y_eq_data, x, 'linear');
endfunction

// 3. Funciones líneas de operación y línea q
function y_rect=linea_rectificacion(x)
    y_rect = (R / (R + 1)) * x + xD / (R + 1);
endfunction

function yq=linea_q(x)
    yq = (q / (q - 1)) * x - (zF / (q - 1));
endfunction

x = linspace(0, 1, N);
y_eq = equilibrio(x);
y_rect = linea_rectificacion(x);

// Línea diagonal y = x para referencia
x_diag = linspace(0, 1, N);
y_diag = x_diag;

// 4. Encontrar punto de intersección entre curva de equilibrio y línea q
deff('y = f(x)', 'y = equilibrio(x) - linea_q(x)');
x_interseccion = fsolve(0.5, f); // aproximación inicial en 0.5

// 5. Generar rango para línea q limitado hasta intersección
x_q = linspace(0, x_interseccion, 50);
y_q = linea_q(x_q);

// Filtrar puntos para que la línea q solo se grafique donde está por encima de la diagonal y=x
ind = find(y_q >= x_q);
x_q_filt = x_q(ind);
y_q_filt = y_q(ind);

// Función para encontrar intersección entre línea q y línea rectificación
function x_root=buscar_interseccion_lineas(f1, f2, xmin, xmax, Npts)
    x_vals = linspace(xmin, xmax, Npts);
    diff_vals = f1(x_vals) - f2(x_vals);
    x_root = nan;
    for i = 1:length(x_vals)-1
        if diff_vals(i)*diff_vals(i+1) < 0 then
            x_root = (x_vals(i) + x_vals(i+1)) / 2;
            break
        end
    end
    if isnan(x_root) then
        x_root = xmin;
    end
endfunction

// Cálculo algebraico del punto de intersección entre línea q y línea rectificación
m_rect = R / (R + 1);
b_rect = xD / (R + 1);
m_q = q / (q - 1);
b_q = -zF / (q - 1);

x_inter_losa = (b_rect - b_q) / (m_q - m_rect);
y_inter_losa = m_q * x_inter_losa + b_q;

// Generar puntos para línea LOSA desde (xB, xB) hasta (x_inter_losa, y_inter_losa)
x_losa = linspace(xB, x_inter_losa, 50);
y_losa = linspace(xB, y_inter_losa, 50);

// 6. Graficar diagrama McCabe-Thiele
scf(0);
clf(0);xgrid;
plot(x, y_eq, 'b');            // Curva de equilibrio (interpolada)
plot(x, y_rect, 'r--');        // Línea de operación rectificación
plot(x_q_filt, y_q_filt, 'g-.');// Línea q filtrada
plot(x_diag, y_diag, 'm--');   // Línea diagonal y=x
plot(x_losa, y_losa, 'c-', 'LineWidth', 2);  // Línea LOSA en color cian más gruesa

xlabel('x');
ylabel('y');
legend('Equilibrio', 'Rectificación', 'Línea q filtrada', 'Diagonal y=x', 'LOSA', -2);
xtitle('Diagrama McCabe-Thiele');

// 7. Graficar los escalones McCabe-Thiele
x_actual = xD;
y_actual = xD;

while x_actual > xB
    // Paso horizontal: línea paralela al eje x hasta la curva de equilibrio
    x_inter_eq = interp1(y_eq_data, x_eq_data, y_actual, 'linear');
    plot([x_actual, x_inter_eq], [y_actual, y_actual], 'k', 'LineWidth', 2); // horizontal

    // Paso vertical: dependiendo de la posición respecto al punto intersección línea q-rectificación
    if x_inter_eq >= x_inter_losa then
        y_inter = linea_rectificacion(x_inter_eq);
    else
        // Aquí calcula la LOSA lineal para el x_inter_eq dado
        m_losa = (y_inter_losa - xB) / (x_inter_losa - xB);
        b_losa = xB - m_losa * xB;
        y_inter = m_losa * x_inter_eq + b_losa;
    end
    plot([x_inter_eq, x_inter_eq], [y_actual, y_inter], 'k', 'LineWidth', 2); // vertical

    // Actualizar x e y para siguiente paso
    x_actual = x_inter_eq;
    y_actual = y_inter;
