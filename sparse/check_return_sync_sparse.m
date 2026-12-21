function check_return_sync_sparse()

clc;
clear;
close all;

p.a = 1;
p.b = 7;
p.c = 9;
p.d = 2;
p.e = 6;
p.m = 3;
p.n = 7;

h = 0.0001;
s = 0.5;

T = 1500;
t_trans = 1000;

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 1;

max_iter = 1000;
tol = 1e-14;
fl = 1e-16;

vnames = {'x','y','z','u','v'};

sparse_values = [1 2 5 10 20 50];

% Для каждой переменной:
% строки соответствуют SparseFactor = [1 2 5 10 20 50].

% Переменная x

cases(1).name = 'x';
cases(1).variable = 1;

cases(1).Kf = [1.2 2.4 6 10 16 60];
cases(1).Kb = [7.5 15 40 80 170 400];

cases(1).WT = [0.5 0.5 0.5 0.5 0.5 0.5];
cases(1).t0 = [1200 1200 1200 1200 1200 1200];

% Переменная y

cases(2).name = 'y';
cases(2).variable = 2;

cases(2).Kf = [4.2 8 19 40 80 200];
cases(2).Kb = [35.5 71 177.5 355 720 1775];

cases(2).WT = [0.5 0.5 0.5 0.5 0.5 0.5];
cases(2).t0 = [1240 1240 1240 1240 1240 1240];

% Переменная z

cases(3).name = 'z';
cases(3).variable = 3;

cases(3).Kf = [2.2 4 10 22 44 80];
cases(3).Kb = [8.5 17 42.5 85 170 575];

cases(3).WT = [1 1 1 1 1 1];
cases(3).t0 = [1200 1200 1200 1200 1200 1200];

% Переменная u

cases(4).name = 'u';
cases(4).variable = 4;

cases(4).Kf = [1.8 3.2 8 16 32 190];
cases(4).Kb = [11.5 23 57.5 115 230 425];

cases(4).WT = [0.3 0.3 0.3 0.3 0.3 0.7];
cases(4).t0 = [1440 1440 1440 1440 1440 1280];

% Переменная v

cases(5).name = 'v';
cases(5).variable = 5;

cases(5).Kf = [4.2 8.4 19 40 84 210];
cases(5).Kb = [12.5 25 62.5 125 250 625];

cases(5).WT = [0.5 0.5 0.5 0.5 0.5 0.5];
cases(5).t0 = [1320 1320 1320 1320 1320 1320];


fprintf('\n============================================\n');
fprintf('ПРОВЕРКА ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ\n');
fprintf('РАЗРЕЖЕННЫЕ ДАННЫЕ\n');
fprintf('============================================\n');

fprintf('Шаг интегрирования: %.5f\n',h);
fprintf('Время расчёта: %.2f с\n',T);
fprintf('Переходный процесс: %.2f с\n',t_trans);
fprintf('Смещение: %.4f\n',offset);
fprintf('Число итераций: %d\n',max_iter);
fprintf('Критерий остановки: %.1e\n',tol);

fprintf('Начальная ошибка: %.8e\n', ...
    sqrt(5)*offset);

fprintf('============================================\n');

%% =========================================================
% 4. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ
% ==========================================================

fprintf('\nРасчёт ведущей системы...\n');

N_total = round(T/h);
N_trans = round(t_trans/h);

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;
z5 = zeros(5,1);

saveIndex = 0;

for n = 1:N_total

    master = kd_step_5d_sync( ...
        master,h,z5,z5,p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы.');
    end

    if n >= N_trans

        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';

    end

    if mod(n,round(N_total/100)) == 0

        fprintf('\rРасчёт ведущей системы: %.1f %%', ...
            100*n/N_total);

    end

end

fprintf('\nВедущая система рассчитана.\n');


%% =========================================================
% 5. ПРОВЕРКА ВСЕХ КОМБИНАЦИЙ
% ==========================================================

nCases = numel(cases);
nSparse = numel(sparse_values);

summary = cell(nCases*nSparse,14);

row = 0;

for ic = 1:nCases

    variable = cases(ic).variable;
    name = cases(ic).name;

    fprintf('\n\n');
    fprintf('############################################\n');
    fprintf('ПЕРЕМЕННАЯ: %s\n',name);
    fprintf('############################################\n');

    for is = 1:nSparse

        row = row+1;

        %% Параметры текущего эксперимента

        k = sparse_values(is);

        Kf_value = cases(ic).Kf(is);
        Kb_value = cases(ic).Kb(is);

        WT = cases(ic).WT(is);
        t0 = cases(ic).t0(is);

        N = round(WT/h);

        i0 = round((t0-t_trans)/h)+1;

        if i0 < 1 || i0+N > size(Xm,1)

            error('Окно для %s, k=%d выходит за границы.', ...
                name,k);

        end

        %% Фрагмент ведущей траектории

        M = Xm(i0:i0+N,:);

        %% Начальное состояние ведомой системы

        x0_s = M(1,:)'+offset;

        %% Коэффициенты обратной связи

        Kf = zeros(5,1);
        Kb = zeros(5,1);

        Kf(variable) = Kf_value;
        Kb(variable) = Kb_value;

        %% Маска разреженных наблюдений

        sp.k = k;

        [Mobs,act,mask] = makeSparseObs( ...
            M,variable,sp);

        observedPercent = 100*nnz(mask)/numel(mask);

        %% Запуск возвратной синхронизации

        fprintf('\n--------------------------------------------\n');

        fprintf('Переменная: %s\n',name);
        fprintf('SparseFactor: %d\n',k);
        fprintf('Наблюдений: %.4f %%\n',observedPercent);

        fprintf('Kf = %.8g\n',Kf_value);
        fprintf('Kb = %.8g\n',Kb_value);
        fprintf('WT = %.4f с\n',WT);
        fprintf('t0 = %.4f с\n',t0);

        fprintf('Итераций: %d\n',max_iter);

        res = sync_return_sparse( ...
            M,Mobs,act,x0_s,Kf,Kb, ...
            h,max_iter,tol,p,s,variable,fl);

        %% Вывод результатов

        fprintf('\nРЕЗУЛЬТАТЫ\n');

        fprintf('Начальная ошибка e0: %.8e\n', ...
            res.e0);

        fprintf('Итоговая ошибка e1: %.8e\n', ...
            res.FinalError);

        fprintf('DeltaLog10: %.8f\n', ...
            res.DeltaLog10);

        fprintf('Максимальная ошибка выбранной координаты: %.8e\n', ...
            res.selected_error);

        fprintf('Максимальная общая ошибка: %.8e\n', ...
            res.global_error);

        fprintf('Изменение начального состояния: %.8e\n', ...
            res.iteration_change);

        fprintf('Количество итераций: %d\n', ...
            res.n_it);

        fprintf('Статус: %s\n',res.status);

        %% Оценка результата

        if strcmp(res.status,'converged')

            fprintf('Сходимость итерационного процесса достигнута.\n');

        elseif strcmp(res.status,'maxiter')

            fprintf('Сходимость не достигнута за заданное число итераций.\n');

        else

            fprintf('Обнаружена расходимость.\n');

        end

        if isfinite(res.DeltaLog10)

            if res.DeltaLog10 < 0

                fprintf('Начальная ошибка уменьшилась.\n');

            elseif res.DeltaLog10 > 0

                fprintf('Начальная ошибка увеличилась.\n');

            else

                fprintf('Начальная ошибка не изменилась.\n');

            end

        end

        %% Сохранение результатов в итоговую таблицу

        summary(row,:) = { ...
            name, ...
            k, ...
            observedPercent, ...
            Kf_value, ...
            Kb_value, ...
            WT, ...
            t0, ...
            res.n_it, ...
            res.e0, ...
            res.FinalError, ...
            res.DeltaLog10, ...
            res.selected_error, ...
            res.global_error, ...
            res.status};

    end

end


%% =========================================================
% 6. ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

summaryTable = cell2table(summary, ...
    'VariableNames',{ ...
    'Variable', ...
    'SparseFactor', ...
    'ObservedPercent', ...
    'Kf', ...
    'Kb', ...
    'WT', ...
    't0', ...
    'Iterations', ...
    'InitialError', ...
    'FinalError', ...
    'DeltaLog10', ...
    'SelectedMaxError', ...
    'GlobalMaxError', ...
    'Status'});

fprintf('\n\n');
fprintf('============================================\n');
fprintf('ИТОГОВАЯ ТАБЛИЦА ВСЕХ ЭКСПЕРИМЕНТОВ\n');
fprintf('============================================\n');

disp(summaryTable);

fprintf('\n============================================\n');
fprintf('ВСЕ ПРОВЕРКИ ЗАВЕРШЕНЫ\n');
fprintf('Построение графиков не выполнялось.\n');
fprintf('============================================\n');

end


%% =========================================================
% 7. СОЗДАНИЕ РАЗРЕЖЕННЫХ НАБЛЮДЕНИЙ
% ==========================================================

function [Mobs,act,mask] = makeSparseObs(M,variable,sp)

Np = size(M,1);

mask = false(Np,1);

% Первое измерение присутствует.
% Далее каждое k-е измерение.

mask(1:sp.k:Np) = true;

Mobs = zeros(Np,5);

% Наблюдается только выбранная координата.

Mobs(mask,variable) = M(mask,variable);

% Воздействие только в точках наблюдений.

act = mask;

end


%% =========================================================
% 8. ВОЗВРАТНАЯ СИНХРОНИЗАЦИЯ
% ==========================================================

function res = sync_return_sparse( ...
    M,Mobs,act,x0_s,Kf,Kb, ...
    h,max_iter,tol,p,s,variable,fl)

N = size(M,1)-1;

cf = Kf(:);
cb = -Kb(:);

z5 = zeros(5,1);

%% Начальная ошибка

e0 = norm(x0_s(:)-M(1,:)',2);

%% Начальное состояние ведомой системы

sl = x0_s(:);

%% Подготовка массивов

F = zeros(N+1,5);
B = zeros(N+1,5);

F_last = nan(N+1,5);
B_last = nan(N+1,5);

err_iter = nan(max_iter,1);

status = 'maxiter';

n_it = 0;

FinalError = NaN;
DeltaLog10 = NaN;

selected_error = NaN;
global_error = NaN;

iteration_change = NaN;

%% =========================================================
% ИТЕРАЦИОННЫЙ ПРОЦЕСС
% ==========================================================

for it = 1:max_iter

    %% -----------------------------------------------------
    % 1. ПРЯМОЙ ПРОХОД
    % ------------------------------------------------------

    F(1,:) = sl';

    for n = 1:N

        if act(n)

            Kn = cf;

        else

            Kn = z5;

        end

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',h,Kn,Mobs(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end


    %% -----------------------------------------------------
    % 2. ОБРАТНЫЙ ПРОХОД
    % ------------------------------------------------------

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        if act(n)

            Kn = cb;

        else

            Kn = z5;

        end

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-h,Kn,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end


    %% -----------------------------------------------------
    % 3. ОШИБКИ СИНХРОНИЗАЦИИ
    % ------------------------------------------------------

    E = F-M;

    % Максимальная ошибка выбранной координаты.

    selected_error = max(abs(E(:,variable)));

    % Евклидова ошибка всей системы.

    global_vector_error = sqrt(sum(E.^2,2));

    global_error = max(global_vector_error);


    %% -----------------------------------------------------
    % 4. ИТОГОВАЯ ОШИБКА ПО DELTALOG10
    % ------------------------------------------------------

    FinalError = norm(B(1,:)'-M(1,:)',2);

    DeltaLog10 = log10( ...
        max(FinalError,realmin)/max(e0,realmin));


    %% -----------------------------------------------------
    % 5. ИЗМЕНЕНИЕ НАЧАЛЬНОГО СОСТОЯНИЯ
    % ------------------------------------------------------

    sl_new = B(1,:)';

    iteration_change = norm(sl_new-sl,2);

    err_iter(it) = iteration_change;

    n_it = it;

    F_last = F;
    B_last = B;


    %% -----------------------------------------------------
    % 6. ПРОВЕРКА ЧИСЛЕННОЙ КОРРЕКТНОСТИ
    % ------------------------------------------------------

    if ~isfinite(FinalError) || ...
            ~isfinite(DeltaLog10) || ...
            ~isfinite(iteration_change) || ...
            ~isfinite(global_error)

        status = 'diverged';
        break;

    end


    %% -----------------------------------------------------
    % 7. КРИТЕРИЙ ОСТАНОВКИ
    % ------------------------------------------------------

    sl = sl_new;

    if iteration_change < tol

        status = 'converged';
        break;

    end

end


%% =========================================================
% ФОРМИРОВАНИЕ РЕЗУЛЬТАТОВ
% ==========================================================

res.F = F_last;
res.B = B_last;

res.e0 = e0;

res.FinalError = FinalError;
res.DeltaLog10 = DeltaLog10;

res.selected_error = selected_error;
res.global_error = global_error;

res.iteration_change = iteration_change;

res.err_iter = err_iter(1:max(n_it,1));

res.n_it = n_it;

res.status = status;

res.Mobs = Mobs;
res.act = act;

end


%% =========================================================
% 9. ЧИСЛЕННЫЙ ШАГ ИНТЕГРИРОВАНИЯ СИСТЕМЫ
% ==========================================================

function vn = kd_step_5d_sync(v,h,K,M,p,s)

a = p.a;
b = p.b;
c = p.c;
d = p.d;
e = p.e;
m = p.m;
n = p.n;

v = v(:);
K = K(:);
M = M(:);

err = M-v;

h1 = h*s;
h2 = h*(1-s);

x = v(1);
y = v(2);
z = v(3);
u = v(4);
w = v(5);

%% Первый проход

xs = x+h1*(a*(y-x)+b*u+K(1)*err(1));
ys = y+h1*(c*xs+d*y-xs*z+w+K(2)*err(2));
zs = z+h1*(xs*ys-e*z+K(3)*err(3));
us = u+h1*(-m*xs-m*ys^3+K(4)*err(4));
ws = w+h1*(-n*ys*zs+K(5)*err(5));

%% Второй проход

wn = ws+h2*(-n*ys*zs+K(5)*err(5));
un = us+h2*(-m*xs-m*ys^3+K(4)*err(4));
zn = (zs+h2*(xs*ys+K(3)*err(3)))/(1+h2*e);
yn = (ys+h2*(c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);
xn = (xs+h2*(a*yn+b*un+K(1)*err(1)))/(1+h2*a);
vn = [xn;yn;zn;un;wn];
end
