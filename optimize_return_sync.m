function optimize_return_sync_niu()
clc;
close all;

% x' = a(y-x) + b*u
% y' = c*x + d*y - x*z + v
% z' = x*y - e*z
% u' = -m*x - m*y^3
% v' = -n*y*z

p.a = 1;
p.b = 7;
p.c = 9;
p.d = 2;
p.e = 6;
p.m = 3;
p.n = 7;

dt = 0.0001;
s  = 0.5;

T       = 1500;
t_trans = 1000;

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 0.5;
tol    = 1e-14;

vnames = {'x','y','z','u','v'};

% 1 - x 2 - y 3 - z 4 - u 5 - v

variable = 4;

if variable < 1 || variable > 5 || variable ~= round(variable)
    error('Номер переменной должен быть от 1 до 5.');
end

fprintf('\n========================================\n');
fprintf('ОПТИМИЗАЦИЯ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ\n');
fprintf('Система: Mechekef-Meddour\n');
fprintf('Исследуемая переменная: %s\n',vnames{variable});
fprintf('========================================\n');

fprintf('\nПараметры системы:\n');
fprintf('a = %g, b = %g, c = %g, d = %g\n', ...
    p.a,p.b,p.c,p.d);
fprintf('e = %g, m = %g, n = %g\n', ...
    p.e,p.m,p.n);

fprintf('\nНачальные условия:\n');
disp(x0_m');


% Коэффициенты прямого прохода
Kf_values = [0.5 1 1.6 2 4];

% Коэффициенты обратного прохода
Kb_values = [2 4 8 12 20 36];

% Продолжительность окна, секунды
WT_values = [0.3 0.5 0.7 1.0];

% Время начала окна, секунды
t0_values = 1000:40:1460;

% Максимальное количество итераций при поиске
max_iter_search = 50;

% Максимальное количество итераций при проверке
max_iter_final = 1000;

% Количество лучших вариантов для уточнения
refine_top = 5;

% Шаги уточняющего поиска
refine_Kf = 0.2;
refine_Kb = 0.5;
refine_WT = 0.05;
refine_t0 = 5;

%% =========================================================
% 4. ПАПКА РЕЗУЛЬТАТОВ

save_folder = fullfile(pwd,'results', ['OPTIMIZATION_',vnames{variable}]);

if ~exist(save_folder,'dir')
    mkdir(save_folder);
end

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local');
end

fprintf('\nДоступно рабочих процессов: %d\n',pool.NumWorkers);

%% =========================================================
% 6. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ
fprintf('\nРасчёт ведущей системы...\n');

N_total = round(T/dt);
N_trans = round(t_trans/dt);

% Сохраняем участок от t_trans до T включительно
Xm = zeros(N_total-N_trans+1,5);

master = x0_m;

saveIndex = 0;

for n = 1:N_total

    master = kd_step_5d_sync(master,dt,zeros(5,1), ...
                             zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы на шаге %d.',n);
    end

    if n >= N_trans
        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';
    end

    if mod(n,max(1,round(N_total/100))) == 0
        fprintf('\rВедущая система: %6.2f %%', ...
            100*n/N_total);
    end

end

fprintf('\nВедущая система рассчитана.\n');

clear master;

%% =========================================================
% 7. ФОРМИРОВАНИЕ КОМБИНАЦИЙ ПАРАМЕТРОВ

[A,B,C,D] = ndgrid(Kf_values,Kb_values, WT_values,t0_values);
candidates = [A(:),B(:),C(:),D(:)];
valid = candidates(:,4) >= t_trans & candidates(:,4)+candidates(:,3) <= T;
candidates = candidates(valid,:);

fprintf('\nКоличество комбинаций первого этапа: %d\n', size(candidates,1));

%% =========================================================
% 8. ПЕРВЫЙ ЭТАП: ГРУБЫЙ ПОИСК
fprintf('\nПервый этап оптимизации...\n');
scores1 = runSearch(candidates,Xm,dt,p,s, ...
    variable,offset,t_trans,max_iter_search,tol);
results1 = [candidates,scores1];

% Удаление недопустимых результатов
results1 = results1(isfinite(results1(:,5)),:);

if isempty(results1)
    error('Не удалось получить ни одной допустимой комбинации.');
end

% Сортировка по целевой функции
results1 = sortrows(results1,5);

fprintf('\nЛучшие результаты первого этапа:\n');

disp(array2table(results1(1:min(10,size(results1,1)),:), ...
    'VariableNames',{'Kf','Kb','WT','t0', ...
    'Score','SelectedError','GlobalError','Iterations'}));

%% =========================================================
% 9. ВТОРОЙ ЭТАП: УТОЧНЕНИЕ
% ==========================================================

fprintf('\nВторой этап: уточнение параметров...\n');

nTop = min(refine_top,size(results1,1));

refined = [];

for j = 1:nTop

    best_local = results1(j,1:4);

    kf = unique(max(0,best_local(1)+ (-1:1)*refine_Kf));
    kb = unique(max(0,best_local(2)+ (-1:1)*refine_Kb));
    wt = unique(max(dt,best_local(3)+ (-1:1)*refine_WT));
    t0 = unique(best_local(4)+ (-1:1)*refine_t0);

    [A,B,C,D] = ndgrid(kf,kb,wt,t0);

    local = [A(:),B(:),C(:),D(:)];
    valid = local(:,4) >= t_trans & local(:,4)+local(:,3) <= T;
    refined = [refined; local(valid,:)];

end

% Исключаем повторяющиеся комбинации
refined = unique(refined,'rows');

% Исключаем уже проверенные комбинации
[~,ia] = setdiff(refined,candidates,'rows','stable');
refined = refined(ia,:);

fprintf('Количество комбинаций уточнения: %d\n', ...
    size(refined,1));

if ~isempty(refined)
    scores2 = runSearch(refined,Xm,dt,p,s, variable,offset,t_trans,max_iter_search,tol);
    results2 = [refined,scores2];
    results2 = results2(isfinite(results2(:,5)),:);
    results1 = [results1;results2];

end

results1 = sortrows(results1,5);


best = results1(1,:);

Kf_best = best(1);
Kb_best = best(2);
WT_best = best(3);
t0_best = best(4);

fprintf('\n========================================\n');
fprintf('ОПТИМАЛЬНЫЕ ПАРАМЕТРЫ\n');
fprintf('========================================\n');

fprintf('Переменная: %s\n',vnames{variable});
fprintf('Kf = %.8g\n',Kf_best);
fprintf('Kb = %.8g\n',Kb_best);
fprintf('WT = %.8g с\n',WT_best);
fprintf('t0 = %.8g с\n',t0_best);

fprintf('Ошибка выбранной координаты: %.5e\n',best(6));
fprintf('Ошибка всех координат: %.5e\n',best(7));
fprintf('Итераций при поиске: %.0f\n',best(8));


% 11. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕЙ КОМБИНАЦИИ

N = round(WT_best/dt);
i0 = round((t0_best-t_trans)/dt)+1;
M = Xm(i0:i0+N,:);

% Обратная связь только по выбранной координате
Kf = zeros(5,1);
Kb = zeros(5,1);

Kf(variable) = Kf_best;
Kb(variable) = Kb_best;

% Начальное состояние ведомой системы
x0_s = M(1,:)' + offset;

fprintf('\nПолная проверка найденного решения...\n');

res = sync_return_detailed(M,x0_s,Kf,Kb, ...
    dt,max_iter_final,tol,p,s,variable);

fprintf('\nСтатус: %s\n',res.status);
fprintf('Количество итераций: %d\n',res.n_it);
fprintf('Ошибка выбранной переменной: %.5e\n', res.selected_error);
fprintf('Максимальная ошибка системы: %.5e\n', res.global_error);

%% =========================================================
% 12. ГРАФИКИ
% ==========================================================

t = (0:N)*dt;

fig = figure('Color','w','Position',[100 100 1200 800]);

% Синхронизация выбранной координаты
subplot(2,2,1);

plot(t,M(:,variable),'r','LineWidth',1.5);
hold on;
plot(t,res.F(:,variable),'b--','LineWidth',1.2);

xlabel('Время, с');
ylabel(vnames{variable});
title('Синхронизация выбранной переменной');
legend('Ведущая','Ведомая','Location','best');
grid on;

% Ошибка прямого прохода
subplot(2,2,2);

semilogy(t,max(res.ef,1e-16),'LineWidth',1.3);

xlabel('Время, с');
ylabel('Ошибка');
title('Ошибка прямого прохода');
grid on;

% Ошибка обратного прохода
subplot(2,2,3);

semilogy(t,max(res.eb,1e-16),'LineWidth',1.3);

set(gca,'XDir','reverse');

xlabel('Время, с');
ylabel('Ошибка');
title('Ошибка обратного прохода');
grid on;

% Сходимость итерационного процесса
subplot(2,2,4);

semilogy(1:res.n_it, max(res.err_iter,1e-16),'ko-');

xlabel('Итерация');
ylabel('Ошибка выбранной координаты');
title('Сходимость');
grid on;

sgtitle(['Оптимизация по переменной ',vnames{variable}]);

saveas(fig,fullfile(save_folder,'BEST_RESULT.png'));
savefig(fig,fullfile(save_folder,'BEST_RESULT.fig'));

%% =========================================================
% 13. СОХРАНЕНИЕ РЕЗУЛЬТАТОВ
% ==========================================================

resultTable = array2table(results1, 'VariableNames',{'Kf','Kb','WT','t0', ...
    'Score','SelectedError','GlobalError','Iterations'});

writetable(resultTable, fullfile(save_folder,'ALL_RESULTS.csv'));

save(fullfile(save_folder,'BEST_RESULT.mat'), ...
    'res','best','resultTable','M','Kf','Kb', ...
    'WT_best','t0_best','variable','dt','p','s');

fprintf('\n========================================\n');
fprintf('ОПТИМИЗАЦИЯ ЗАВЕРШЕНА\n');
fprintf('Результаты: %s\n',save_folder);
fprintf('========================================\n');

end


%% =========================================================
% 14. ПОИСК ОПТИМАЛЬНЫХ ПАРАМЕТРОВ
% ==========================================================

function scores = runSearch(cand,Xm,dt,p,s, ...
    variable,offset,t_trans,maxIter,tol)

count = size(cand,1);


scores = inf(count,4);
progress = 0;
lastPercent = -1;

dq = parallel.pool.DataQueue;
afterEach(dq,@updateProgress);

fprintf('Проверка %d комбинаций...\n',count);

parfor ii = 1:count

    kf = cand(ii,1);
    kb = cand(ii,2);
    WT = cand(ii,3);
    t0 = cand(ii,4);

    Nlocal = round(WT/dt);
    i0local = round((t0-t_trans)/dt)+1;

    if Nlocal < 1 || i0local < 1 || ...
            i0local+Nlocal > size(Xm,1)

        send(dq,1);
        continue;

    end

    Mlocal = Xm(i0local:i0local+Nlocal,:);

    % Ненулевой коэффициент только у выбранной координаты
    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(variable) = kf;
    Kb_local(variable) = kb;

    x0 = Mlocal(1,:)' + offset;

    try
        r = evaluateCandidate(Mlocal,x0, Kf_local,Kb_local,dt,maxIter, tol,p,s,variable);
        scores(ii,:) = [r.score, r.selected_error, r.global_error, r.n_it];

    catch ME
        scores(ii,:) = [inf inf inf 0];

        if ii == 1
            warning('Ошибка расчёта кандидата: %s',ME.message);
        end

    end

    send(dq,1);

end

fprintf('\nВычисления завершены.\n');

    function updateProgress(~)

        progress = progress+1;
        percent = floor(100*progress/count);
        if percent > lastPercent

            fprintf('\rВыполнение: %3d %% (%d/%d)', percent,progress,count);

            lastPercent = percent;

        end

    end

end


%% =========================================================
% 15. ОДИН ШАГ ИНТЕГРИРОВАНИЯ НОВОЙ СИСТЕМЫ
function vn = kd_step_5d_sync(v,dt,K,M,p,s)

a = p.a;
b = p.b;
c = p.c;
d = p.d;
e = p.e;
m = p.m;
n = p.n;

% Приведение векторов к столбцам
v = v(:);
K = K(:);
M = M(:);

% Ошибка между ведущей и ведомой системами
err = M-v;

% Разбиение шага
h1 = dt*s;
h2 = dt*(1-s);

% Исходные координаты
x = v(1);
y = v(2);
z = v(3);
u = v(4);
w = v(5);

% x -> y -> z -> u -> v

xs = x+h1*( a*(y-x)+b*u+K(1)*err(1));
ys = y+h1*( c*xs+d*y-xs*z+w+K(2)*err(2));
zs = z+h1*( xs*ys-e*z+K(3)*err(3));
us = u+h1*( -m*xs-m*ys^3+K(4)*err(4));
ws = w+h1*( -n*ys*zs+K(5)*err(5));

% v -> u -> z -> y -> x

wn = ws+h2*( -n*ys*zs+K(5)*err(5));
un = us+h2*( -m*xs-m*ys^3+K(4)*err(4));
% z: неявный учёт линейного члена -e*z
zn = (zs+h2*( xs*ys+K(3)*err(3)))/(1+h2*e);
% y: неявный учёт линейного члена d*y
yn = (ys+h2*( c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);
% x: неявный учёт линейного члена -a*x
xn = (xs+h2*( a*yn+b*un+K(1)*err(1)))/(1+h2*a);

% Итоговое состояние
vn = [xn;yn;zn;un;wn];

end


%% =========================================================
% 16. ОЦЕНКА ОДНОЙ КОМБИНАЦИИ ПАРАМЕТРОВ

function r = evaluateCandidate(M,x0,Kf,Kb,dt, maxIter,tol,p,s,variable)

N = size(M,1)-1;

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

F = zeros(N+1,5);
B = zeros(N+1,5);

status = 'maxiter';

selected_error = inf;
global_error = inf;

for it = 1:maxIter

    % ------------------------------------------------------
    % Прямой проход
    F(1,:) = sl';

    for n = 1:N
        F(n+1,:) = kd_step_5d_sync( F(n,:)',dt,cf,M(n,:)',p,s)';
        if any(~isfinite(F(n+1,:))) || any(abs(F(n+1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % Обратный проход
    B(N+1,:) = F(N+1,:);
    for n = N+1:-1:2
        B(n-1,:) = kd_step_5d_sync( B(n,:)',-dt,cb,M(n,:)',p,s)';
        if any(~isfinite(B(n-1,:))) || any(abs(B(n-1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % Расчёт ошибок
    E = abs(F-M);

    selected_error = max(E(:,variable));
    global_error = max(E(:));

    % Новое начальное условие
    sl = B(1,:)';

    if selected_error < tol
        status = 'ok';
        break;

    end

end

% ----------------------------------------------------------
% Целевая функция

if strcmp(status,'diverged') || ~isfinite(selected_error) || ~isfinite(global_error)
    score = inf;

else
    score = log10(max(selected_error,1e-16)) + 0.05*log10(max(global_error,1e-16)) + 0.0001*it;
end

r.score = score;
r.selected_error = selected_error;
r.global_error = global_error;
r.n_it = it;
r.status = status;

end


%% =========================================================
% 17. ПОДРОБНАЯ ПРОВЕРКА ЛУЧШЕГО РЕЗУЛЬТАТА

function res = sync_return_detailed(M,x0,Kf,Kb, dt,maxIter,tol,p,s,variable)

N = size(M,1)-1;
cf = Kf(:);
cb = -Kb(:);
sl = x0(:);
F = zeros(N+1,5);
B = zeros(N+1,5);

ef = zeros(1,N+1);
eb = zeros(1,N+1);
err_iter = zeros(maxIter,1);

status = 'maxiter';
n_it = 0;

for it = 1:maxIter

    % ------------------------------------------------------
    % Прямой проход
    F(1,:) = sl';
    for n = 1:N
        F(n+1,:) = kd_step_5d_sync( F(n,:)',dt,cf,M(n,:)',p,s)';
        if any(~isfinite(F(n+1,:))) || any(abs(F(n+1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % Обратный проход
    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2
        B(n-1,:) = kd_step_5d_sync( B(n,:)',-dt,cb,M(n,:)',p,s)';
        if any(~isfinite(B(n-1,:))) || any(abs(B(n-1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % Расчёт ошибок

    ef = sqrt(sum((F-M).^2,2))';
    eb = sqrt(sum((B-M).^2,2))';

    E = abs(F-M);
    err_iter(it) = max(E(:,variable));
    n_it = it;

    % Обновление начального условия
    sl = B(1,:)';

    if err_iter(it) < tol

        status = 'ok';
        break;
    end
end

% ----------------------------------------------------------
% Результаты
res.F = F;
res.B = B;
res.ef = ef;
res.eb = eb;
res.err_iter = err_iter(1:n_it);
res.n_it = n_it;
res.status = status;
res.selected_error = max(abs( F(:,variable)-M(:,variable)));
res.global_error = max(abs(F(:)-M(:)));

end
