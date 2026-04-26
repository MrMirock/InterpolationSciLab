clear; clc; clf;

X = [0.284, 0.883, 1.384, 1.856, 2.644];
Y = [-3.856, -3.953, -5.112, -7.632, -8.011];
n = length(X);

xmin = min(X) - 0.2;
xmax = max(X) + 0.2;
ymin = min(Y) - 0.2;
ymax = max(Y) + 0.2;
rect_plot = [xmin, ymin, xmax, ymax];

// Выведите значения табличной функции
disp("Table Function (X, Y):");
for i = 1:n
    printf("x(%d) = %8.5f, y(%d) = %8.5f\n", i, X(i), i, Y(i));
end

// Точечный график
scf(0); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
xtitle("Table Function (points)", "x", "y");

// Полином Лагранжа 4-й степени
function [O]=Omega(x,X)
    Lx = length(X);
    for k=1:Lx
        O(k)=1;
        j=[1:k-1, k+1:Lx];
        for i=j
            O(k)=O(k)*(x - X(i))/(X(k) - X(i));
        end
    end
endfunction

function [l]=L(x,X,Y)
    for k=1:length(x)
        l(k)=Y*Omega(x(k),X);
    end
endfunction

// График полинома Лагранжа
x_fine = linspace(xmin, xmax, 200);
y_L = L(x_fine, X, Y);
scf(1); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(x_fine, y_L, style=2, strf="000");
xtitle("Lagrange polynomial of the 4th degree", "x", "y");

// Значения полинома Лагранжа в новых точках
x1_plus_x2 = X(1)+X(2);
x1_plus_x2_half = (X(1)+X(2))/2;
x4_plus_x5_half = (X(4)+X(5))/2;
x1_plus_x5_third = (X(1)+X(5))/3;
points = [x1_plus_x2, x1_plus_x2_half, x4_plus_x5_half, x1_plus_x5_third];
disp("Lagrange polynomial in points:");
for i=1:length(points)
    printf("L(%8.5f) = %8.5f\n", points(i), L(points(i), X, Y));
end

// Таблица разделенных разностей
function [d]=Div(X,Y,J,K)
    Lx = length(X);
    d=0;
    if(J>=1 & J<=Lx & K>=1 & K<=Lx & J<=K)
        for i=J:K
            m = [J:i-1, i+1:K];
            p=1;
            for l=m
                p=p*(X(i)-X(l));
            end
            d = d + Y(i)/p;
        end
    else
        disp("Check input!!");
    end
endfunction

disp("The table of divided differences:");
printf("  i    x(i)     y(i)   f[ , ]   f[ , , ]   f[ , , , ]   f[ , , , , ]\n");
for i=1:n
    line = sprintf("%2d  %8.5f  %8.5f", i, X(i), Y(i));
    for k=2:n
        if i+k-1 <= n
            dd = Div(X,Y,i,i+k-1);
            line = line + sprintf("  %10.6f", dd);
        else
            line = line + "            ";
        end
    end
    disp(line);
end

// Полином Ньютона 4-й степени
function [O_new]=NewOmega(x,X)
    Lx = length(X);
    for k=1:Lx
        O_new(k)=1;
        j = [1:k-1];
        for i=j
            O_new(k) = O_new(k)*(x - X(i));
        end
    end
endfunction

function [val]=N(x,X,Y)
    val = zeros(x);
    for i=1:length(x)
        O = NewOmega(x(i), X);
        s = 0;
        for k=1:length(X)
            s = s + Div(X,Y,1,k) * O(k);
        end
        val(i) = s;
    end
endfunction

// График полинома Ньютона
y_N = N(x_fine, X, Y);
scf(2); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(x_fine, y_N, style=3, strf="000");
xtitle("Newtons polynomial of the 4th degree", "x", "y");

// Значения полинома Ньютона в тех же точках
disp("Newtons polynomial in points:");
for i=1:length(points)
    printf("N(%8.5f) = %8.5f\n", points(i), N(points(i), X, Y));
end

//Оценка погрешности интерполяции в точке (x1+x2)/2 
x_star = (X(1) + X(2)) / 2;
sigma = 1;
for i = 1:n
    sigma = sigma * (x_star - X(i));
end
// Разделённая разность 4-го порядка (n=4) – коэффициент полинома Ньютона
divided_diff_n = Div(X, Y, 1, n);
err_approx = abs(divided_diff_n * sigma);
disp("Estimation of the interpolation error at a point (x1+x2)/2:");
disp(err_approx);

// Линейный сплайн через interpln
Z = [X; Y];
t = linspace(xmin, xmax, 200);
y_lin_spline = interpln(Z, t);
scf(3); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t, y_lin_spline, style=5, strf="000");
xtitle("Линейный сплайн (interpln)", "x", "y");

// Кубический сплайн через splin + interp
d_spl = splin(X, Y);
y_cub_spline = interp(t, X, Y, d_spl);
scf(4); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t, y_cub_spline, style=12, strf="000");
xtitle("Кубический сплайн (splin + interp)", "x", "y");

// Коэффициенты линейного и кубического сплайна самостоятельно
coeff_lin = [];
for i=1:n-1
    a_i = Y(i);
    b_i = (Y(i+1)-Y(i))/(X(i+1)-X(i));
    coeff_lin = [coeff_lin; a_i, b_i];
end
disp("Linear spline coefficients (a, b) for each segment:");
for i=1:n-1
    printf("Segment %d: a = %8.5f, b = %8.5f\n", i, coeff_lin(i,1), coeff_lin(i,2));
end

// Кубический сплайн: пересчёт коэффициентов из производных
d_splin = splin(X, Y);
coeff_cub = [];
for i=1:n-1
    h = X(i+1)-X(i);
    A = Y(i);
    B = d_splin(i);
    C = (3*(Y(i+1)-Y(i))/h^2 - (d_splin(i+1)+2*d_splin(i))/h);
    D = ((d_splin(i+1)+d_splin(i))/h^2 - 2*(Y(i+1)-Y(i))/h^3);
    coeff_cub = [coeff_cub; A, B, C, D];
end
disp("Cubic spline coefficients (A, B, C, D) for each segment:");
for i=1:n-1
    printf("Segment %d: A=%8.5f, B=%8.5f, C=%8.5f, D=%8.5f\n", i, coeff_cub(i,1), coeff_cub(i,2), coeff_cub(i,3), coeff_cub(i,4));
end

// Построение графиков сплайнов по вычисленным коэффициентам
function y_my_lin = eval_lin_spline(xx, X, coeff_lin)
    y_my_lin = zeros(xx);
    for k=1:length(xx)
        xk = xx(k);
        for i=1:length(X)-1
            if xk >= X(i) & xk <= X(i+1) then
                y_my_lin(k) = coeff_lin(i,1) + coeff_lin(i,2)*(xk - X(i));
                break;
            end
        end
    end
endfunction

t_fine = linspace(xmin, xmax, 200);
y_my_lin = eval_lin_spline(t_fine, X, coeff_lin);
scf(5); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t_fine, y_my_lin, style=7, strf="000");
xtitle("Линейный сплайн (по вычисленным коэффициентам)", "x", "y");

function y_my_cub = eval_cub_spline(xx, X, coeff_cub)
    y_my_cub = zeros(xx);
    for k=1:length(xx)
        xk = xx(k);
        for i=1:length(X)-1
            if xk >= X(i) & xk <= X(i+1) then
                dx = xk - X(i);
                y_my_cub(k) = coeff_cub(i,1) + coeff_cub(i,2)*dx + coeff_cub(i,3)*dx^2 + coeff_cub(i,4)*dx^3;
                break;
            end
        end
    end
endfunction

y_my_cub = eval_cub_spline(t_fine, X, coeff_cub);
scf(6); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t_fine, y_my_cub, style=12, strf="000");
xtitle("Кубический сплайн (по вычисленным коэффициентам)", "x", "y");

// Наложение графиков сплайнов одного порядка в разделенном окне
scf(7); clf;
subplot(2,1,1);
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t, y_lin_spline, style=5, strf="000");
plot2d(t_fine, y_my_lin, style=7, strf="000");
xtitle("Сравнение линейных сплайнов", "x", "y");

subplot(2,1,2);
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(t, y_cub_spline, style=6, strf="000");
plot2d(t_fine, y_my_cub, style=12, strf="000");
xtitle("Сравнение кубических сплайнов", "x", "y");

// Все графики на одном поле разными цветами
scf(8); clf;
plot2d(X, Y, style=-9, rect=rect_plot);
plot2d(x_fine, y_L, style=2, strf="000");
plot2d(x_fine, y_N, style=3, strf="000");
plot2d(t, y_lin_spline, style=5, strf="000");
plot2d(t, y_cub_spline, style=12, strf="000");
xtitle("Сравнение всех интерполяций", "x", "y");
//legend(["Исходные точки","Лагранж","Ньютон","Линейный сплайн","Кубический сплайн"], 4);

