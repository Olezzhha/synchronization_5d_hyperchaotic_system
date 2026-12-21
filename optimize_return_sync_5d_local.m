function optimize_return_sync_5d_local()

clc;
close all;

p.a = 1;
p.b = 7;
p.c = 9;
p.d = 2;
p.e = 6;
p.m = 3;
p.n = 7;

dt = 0.0001;
s  = 0.5;

T       = 2000;
t_trans = 1400;

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 0.5;
tol = 1e-14;
vnames = {'x','y','z','u','v'};

%% =========================================================
% 2. ИСХОДНЫЕ ХОРОШИЕ КОМБИНАЦИИ
% ==========================================================

cases(1).name = 'x';
cases(1).WT = 0.7;
cases(1).t0 = 1840;
cases(1).Kf = 0.5;
cases(1).Kb = 36;

cases(2).name = 'y';
cases(2).WT = 0.75;
cases(2).t0 = 1960;
cases(2).Kf = 4;
cases(2).Kb = 2;

cases(3).name = 'z';
cases(3).WT = 0.35;
cases(3).t0 = 1720;
cases(3).Kf = 4.2;
cases(3).Kb = 19.5;

cases(4).name = 'u';
cases(4).WT = 0.3;
cases(4).t0 = 1440;
cases(4).Kf = 0.7;
cases(4).Kb = 20.5;

cases(5).name = 'v';
cases(5).WT = 0.7;
cases(5).t0 = 1720;
cases(5).Kf = 1.6;
cases(5).Kb = 20;

% Первый этап: грубый поиск.
% Для каждого параметра проверяются три значения.

coarse_Kf = [0.85 1.00 1.15];
coarse_Kb = [0.85 1.00 1.15];
coarse_WT = [-0.03 0 0.03];
coarse_t0 = [-15 0 15];

% Второй этап: уточнение около лучших комбинаций.

refine_Kf = [0.97 1.00 1.03];
refine_Kb = [0.97 1.00 1.03];
refine_WT = [-0.01 0 0.01];
refine_t0 = [-5 0 5];

% Количество лучших вариантов первого этапа,
% вокруг которых будет проводиться уточнение.

refine_top = 3;

% Количество кандидатов для окончательной проверки.

verify_top = 5;

% Количество итераций на каждом этапе.

max_iter_search = 50;
max_iter_refine = 100;
max_iter_final  = 1000;

target_delta = -12;

% Минимальная допустимая продолжительность окна.

min_WT = 0.01;
save_folder = fullfile(pwd, 'results','LOCAL_OPTIMIZATION_5D');
if ~exist(save_folder,'dir')
    mkdir(save_folder);
end

%% =========================================================
% 5. ПАРАЛЛЕЛЬНЫЙ ПУЛ
% ==========================================================

desired_workers = 4;

pool = gcp('nocreate');
if isempty(pool)
    parpool('local',desired_workers);
else
    fprintf('Используется существующий пул: %d процессов\n', ...
        pool.NumWorkers);
end

pool = gcp('nocreate');

fprintf('\nКоличество рабочих процессов: %d\n', ...
    pool.NumWorkers);

%% =========================================================
% 6. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ
% ==========================================================

fprintf('\n========================================\n');
fprintf('РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ\n');
fprintf('========================================\n');

N_total = round(T/dt);
N_trans = round(t_trans/dt);
Xm = zeros(N_total-N_trans+1,5);
master = x0_m;
saveIndex = 0;

for n = 1:N_total

    master = kd_step_5d_sync( ...
        master,dt,zeros(5,1),zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы.');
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
% 7. ОБЩИЙ ЦИКЛ ПО ПЯТИ КООРДИНАТАМ

all_results = struct([]);

for variable = 1:5

    fprintf('\n\n');
    fprintf('========================================\n');
    fprintf('ОПТИМИЗАЦИЯ КООРДИНАТЫ %s\n', ...
        upper(vnames{variable}));
    fprintf('========================================\n');

    seed = [ cases(variable).Kf, cases(variable).Kb, ...
        cases(variable).WT, cases(variable).t0];

    fprintf('\nИсходные параметры:\n');
    fprintf('Kf = %.8g\n',seed(1));
    fprintf('Kb = %.8g\n',seed(2));
    fprintf('WT = %.8g\n',seed(3));
    fprintf('t0 = %.8g\n',seed(4));

    %% -----------------------------------------------------
    % Первый этап: грубый поиск

    fprintf('\nПервый этап: грубый локальный поиск...\n');
    candidates1 = makeCandidates( ...
        seed,coarse_Kf,coarse_Kb, ...
        coarse_WT,coarse_t0, ...
        dt,t_trans,T,min_WT);

    fprintf('Количество комбинаций: %d\n', ...
        size(candidates1,1));

    scores1 = runSearch( ...
        candidates1,Xm,dt,p,s, ...
        variable,offset,max_iter_search,tol);

    results1 = [candidates1,scores1];

    results1 = results1( ...
        isfinite(results1(:,5)),:);

    if isempty(results1)

        warning('Для координаты %s не найдено допустимых решений.', ...
            vnames{variable});

        continue;

    end

    results1 = sortrows(results1,[5 7]);

    fprintf('\nЛучшие результаты первого этапа:\n');

    disp(array2table( ...
        results1(1:min(5,size(results1,1)),:), ...
        'VariableNames',{ ...
        'Kf','Kb','WT','t0', ...
        'DeltaLog10','ErrorRatio', ...
        'GlobalError','SelectedError','Iterations'}));

    %% -----------------------------------------------------
    % Второй этап: уточнение
    % ------------------------------------------------------

    fprintf('\nВторой этап: уточнение параметров...\n');

    nTop = min(refine_top,size(results1,1));

    candidates2 = [];

    for j = 1:nTop

        local_seed = results1(j,1:4);

        local_candidates = makeCandidates( ...
            local_seed,refine_Kf,refine_Kb, ...
            refine_WT,refine_t0, ...
            dt,t_trans,T,min_WT);

        candidates2 = [candidates2;local_candidates];

    end

    candidates2 = unique(candidates2,'rows');

    % Удаляем комбинации, проверенные на первом этапе.

    [~,ia] = setdiff( ...
        candidates2,candidates1,'rows','stable');

    candidates2 = candidates2(ia,:);

    fprintf('Количество новых комбинаций: %d\n', ...
        size(candidates2,1));

    if ~isempty(candidates2)

        scores2 = runSearch( ...
            candidates2,Xm,dt,p,s, ...
            variable,offset,max_iter_refine,tol);

        results2 = [candidates2,scores2];

        results2 = results2( ...
            isfinite(results2(:,5)),:);

        results_all = [results1;results2];

    else

        results2 = [];
        results_all = results1;

    end

    results_all = sortrows(results_all,[5 7]);

    %% -----------------------------------------------------
    % Сохраняем результаты двух этапов
    % ------------------------------------------------------

    result_folder = fullfile(save_folder,vnames{variable});

    if ~exist(result_folder,'dir')
        mkdir(result_folder);
    end

    table_all = array2table(results_all, ...
        'VariableNames',{ ...
        'Kf','Kb','WT','t0', ...
        'DeltaLog10','ErrorRatio', ...
        'GlobalError','SelectedError','Iterations'});

    writetable(table_all, ...
        fullfile(result_folder,'SEARCH_RESULTS.csv'));

    %% -----------------------------------------------------
    % Третий этап: окончательная проверка
    % ------------------------------------------------------

    fprintf('\nОкончательная проверка лучших комбинаций...\n');

    nVerify = min(verify_top,size(results_all,1));

    candidates_final = results_all(1:nVerify,1:4);

    scores_final = runSearch( ...
        candidates_final,Xm,dt,p,s, ...
        variable,offset,max_iter_final,tol);

    results_final = [candidates_final,scores_final];

    results_final = results_final( ...
        isfinite(results_final(:,5)),:);

    if isempty(results_final)

        warning('Окончательная проверка не дала результатов.');
        continue;

    end

    results_final = sortrows(results_final,[5 7]);

    best = results_final(1,:);

    %% -----------------------------------------------------
    % Полная проверка лучшего варианта
    % ------------------------------------------------------

    Kf_best = best(1);
    Kb_best = best(2);
    WT_best = best(3);
    t0_best = best(4);

    N = round(WT_best/dt);

    i0 = round((t0_best-t_trans)/dt)+1;

    M = Xm(i0:i0+N,:);

    Kf = zeros(5,1);
    Kb = zeros(5,1);

    Kf(variable) = Kf_best;
    Kb(variable) = Kb_best;

    x0_s = M(1,:)' + offset;

    fprintf('\nПолная проверка лучшей комбинации...\n');

    res = sync_return_detailed( ...
        M,x0_s,Kf,Kb,dt,max_iter_final, ...
        tol,p,s,variable,target_delta);

    %% -----------------------------------------------------
    % Вывод результата
    % ------------------------------------------------------

    fprintf('\n========================================\n');
    fprintf('ЛУЧШИЙ РЕЗУЛЬТАТ: %s\n',upper(vnames{variable}));
    fprintf('========================================\n');

    fprintf('Kf = %.10g\n',Kf_best);
    fprintf('Kb = %.10g\n',Kb_best);
    fprintf('WT = %.10g\n',WT_best);
    fprintf('t0 = %.10g\n',t0_best);

    fprintf('\nНачальная ошибка e0: %.12e\n',res.e0);
    fprintf('Итоговая ошибка e1:  %.12e\n',res.e1);
    fprintf('Отношение e1/e0:     %.12e\n',res.error_ratio);
    fprintf('DeltaLog10:           %.12f\n',res.delta_log10);

    fprintf('\nМаксимальная ошибка выбранной координаты: %.12e\n', ...
        res.selected_error);

    fprintf('Максимальная ошибка всей системы: %.12e\n', ...
        res.global_error);

    fprintf('Количество итераций: %d\n',res.n_it);
    fprintf('Статус: %s\n',res.status);

    if res.delta_log10 <= target_delta

        fprintf('\nЦЕЛЕВОЙ УРОВЕНЬ ДОСТИГНУТ: DeltaLog10 <= %.2f\n', ...
            target_delta);

    else

        fprintf('\nЦелевой уровень %.2f пока не достигнут.\n', ...
            target_delta);

    end

    %% -----------------------------------------------------
    % Сохранение результатов
    % ------------------------------------------------------

    final_table = array2table(results_final, ...
        'VariableNames',{ ...
        'Kf','Kb','WT','t0', ...
        'DeltaLog10','ErrorRatio', ...
        'GlobalError','SelectedError','Iterations'});

    writetable(final_table, ...
        fullfile(result_folder,'FINAL_VERIFICATION.csv'));

    save(fullfile(result_folder,'BEST_RESULT.mat'), ...
        'res','best','results_all','results_final', ...
        'M','Kf','Kb','WT_best','t0_best', ...
        'variable','dt','p','s');

    %% -----------------------------------------------------
    % Графики
    % ------------------------------------------------------

    makePlots(res,M,dt,variable, ...
        result_folder,vnames{variable});

    %% -----------------------------------------------------
    % Сводная информация
    % ------------------------------------------------------

    all_results(variable).Variable = vnames{variable};
    all_results(variable).Kf = Kf_best;
    all_results(variable).Kb = Kb_best;
    all_results(variable).WT = WT_best;
    all_results(variable).t0 = t0_best;

    all_results(variable).e0 = res.e0;
    all_results(variable).e1 = res.e1;

    all_results(variable).ErrorRatio = res.error_ratio;
    all_results(variable).DeltaLog10 = res.delta_log10;

    all_results(variable).GlobalError = res.global_error;
    all_results(variable).SelectedError = res.selected_error;

    all_results(variable).Iterations = res.n_it;
    all_results(variable).Status = res.status;

end

%% =========================================================
% 8. ОБЩАЯ ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

fprintf('\n\n========================================\n');
fprintf('ОБЩИЕ РЕЗУЛЬТАТЫ ОПТИМИЗАЦИИ\n');
fprintf('========================================\n');

if isempty(all_results)

    warning('Нет результатов для формирования итоговой таблицы.');
    return;

end

valid = arrayfun(@(x) isfield(x,'Variable'),all_results);

all_results = all_results(valid);

if isempty(all_results)
    warning('Нет успешно обработанных координат.');
    return;
end

summary_table = struct2table(all_results);

disp(summary_table);

writetable(summary_table, ...
    fullfile(save_folder,'SUMMARY_ALL_VARIABLES.csv'));

save(fullfile(save_folder,'ALL_RESULTS.mat'), ...
    'summary_table','all_results','cases', ...
    'p','dt','s','T','t_trans');

fprintf('\n========================================\n');
fprintf('ОПТИМИЗАЦИЯ ЗАВЕРШЕНА\n');
fprintf('Результаты сохранены в:\n%s\n',save_folder);
fprintf('========================================\n');

end


%% =========================================================
% 9. ФОРМИРОВАНИЕ ЛОКАЛЬНЫХ КОМБИНАЦИЙ
% ==========================================================

function candidates = makeCandidates( ...
    seed,Kf_values,Kb_values,WT_offsets, ...
    t0_offsets,dt,t_trans,T,min_WT)

kf = seed(1)*Kf_values;
kb = seed(2)*Kb_values;

wt = seed(3)+WT_offsets;
t0 = seed(4)+t0_offsets;

kf = max(kf,0);
kb = max(kb,0);

wt = max(wt,min_WT);

% Приведение времени к сетке интегрирования.

wt = round(wt/dt)*dt;
t0 = round(t0/dt)*dt;

[A,B,C,D] = ndgrid(kf,kb,wt,t0);

candidates = [A(:),B(:),C(:),D(:)];

% Исключение окон за границами траектории.

valid = candidates(:,3) >= min_WT & ...
        candidates(:,4) >= t_trans & ...
        candidates(:,4)+candidates(:,3) <= T;

candidates = candidates(valid,:);

candidates = unique(candidates,'rows');

end


%% =========================================================
% 10. ПАРАЛЛЕЛЬНЫЙ ПЕРЕБОР КАНДИДАТОВ
% ==========================================================

function scores = runSearch( ...
    candidates,Xm,dt,p,s,variable, ...
    offset,maxIter,tol)

count = size(candidates,1);

% Столбцы:
% DeltaLog10
% ErrorRatio
% GlobalError
% SelectedError
% Iterations

scores = inf(count,5);

if count == 0
    return;
end

progress = 0;
lastPercent = -1;

dq = parallel.pool.DataQueue;

afterEach(dq,@updateProgress);

fprintf('\nПроверяется %d комбинаций...\n',count);

parfor ii = 1:count

    kf = candidates(ii,1);
    kb = candidates(ii,2);
    WT = candidates(ii,3);
    t0 = candidates(ii,4);

    Nlocal = round(WT/dt);

    i0local = round((t0-XmTimeStart(Xm,dt,t0))/dt)+1;

    % Индекс начала окна определяется относительно t_trans.
    % t_trans восстанавливается из первого времени поиска
    % и передаётся через вспомогательную переменную ниже.

    % Корректный индекс задаётся отдельно через t0 и
    % сохранённое начало временного интервала.

    i0local = round((t0 - evalin('caller','t_trans'))/dt)+1;

    if Nlocal < 1 || i0local < 1 || ...
            i0local+Nlocal > size(Xm,1)

        send(dq,1);
        continue;

    end

    Mlocal = Xm(i0local:i0local+Nlocal,:);

    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(variable) = kf;
    Kb_local(variable) = kb;

    x0 = Mlocal(1,:)' + offset;

    try

        r = evaluateCandidate( ...
            Mlocal,x0,Kf_local,Kb_local, ...
            dt,maxIter,tol,p,s,variable);

        scores(ii,:) = [ ...
            r.delta_log10, ...
            r.error_ratio, ...
            r.global_error, ...
            r.selected_error, ...
            r.n_it];

    catch

        scores(ii,:) = [inf inf inf inf 0];

    end

    send(dq,1);

end

fprintf('\nПеребор завершён.\n');

    function updateProgress(~)

        progress = progress+1;

        percent = floor(100*progress/count);

        if percent > lastPercent

            fprintf('\rВыполнение: %3d %% (%d/%d)', ...
                percent,progress,count);

            lastPercent = percent;

        end

    end

end


%% =========================================================
% 11. ОЦЕНКА ОДНОЙ КОМБИНАЦИИ
% ==========================================================

function r = evaluateCandidate( ...
    M,x0,Kf,Kb,dt,maxIter,tol,p,s,variable)

N = size(M,1)-1;

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

F = zeros(N+1,5);
B = zeros(N+1,5);

status = 'maxiter';

e0 = norm(x0(:)-M(1,:)',2);

e1 = inf;
error_ratio = inf;
delta_log10 = inf;

selected_error = inf;
global_error = inf;

n_it = 0;

for it = 1:maxIter

    %% Прямой проход

    F(1,:) = sl';

    for n = 1:N

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,cf,M(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% Обратный проход

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,cb,M(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% Ошибки траектории

    E = abs(F-M);

    selected_error = max(E(:,variable));
    global_error = max(E(:));

    %% Ошибка возврата

    e1 = norm(B(1,:)'-M(1,:)',2);

    error_ratio = e1/e0;

    % Ограничение снизу на уровне машинной точности.
    % Не позволяет получить искусственно бесконечно
    % отрицательное значение при e1 = 0.

    numerical_floor = eps(max(1,norm(M(1,:),2)));

    delta_log10 = log10(max(error_ratio, ...
        numerical_floor/e0));

    n_it = it;

    %% Обновление начального состояния

    sl = B(1,:)';

    %% Условие остановки

    if selected_error < tol

        status = 'tol_reached';
        break;

    end

end

if strcmp(status,'diverged')

    selected_error = inf;
    global_error = inf;
    e1 = inf;
    error_ratio = inf;
    delta_log10 = inf;

end

r.e0 = e0;
r.e1 = e1;

r.error_ratio = error_ratio;
r.delta_log10 = delta_log10;

r.selected_error = selected_error;
r.global_error = global_error;

r.n_it = n_it;
r.status = status;

end


%% =========================================================
% 12. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕЙ КОМБИНАЦИИ
% ==========================================================

function res = sync_return_detailed( ...
    M,x0,Kf,Kb,dt,maxIter,tol,p,s, ...
    variable,target_delta)

N = size(M,1)-1;

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

F = zeros(N+1,5);
B = zeros(N+1,5);

ef = zeros(1,N+1);
eb = zeros(1,N+1);

err_iter = zeros(maxIter,1);

e0 = norm(x0(:)-M(1,:)',2);

status = 'maxiter';
n_it = 0;

for it = 1:maxIter

    %% Прямой проход

    F(1,:) = sl';

    for n = 1:N

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,cf,M(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% Обратный проход

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,cb,M(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% Ошибки прямого и обратного проходов

    ef = sqrt(sum((F-M).^2,2))';
    eb = sqrt(sum((B-M).^2,2))';

    E = abs(F-M);

    err_iter(it) = max(E(:,variable));

    %% Ошибка возврата

    e1 = norm(B(1,:)'-M(1,:)',2);

    error_ratio = e1/e0;

    numerical_floor = eps(max(1,norm(M(1,:),2)));

    delta_log10 = log10(max(error_ratio, ...
        numerical_floor/e0));

    n_it = it;

    %% Обновление начального состояния

    sl = B(1,:)';

    if err_iter(it) < tol

        status = 'tol_reached';
        break;

    end

end

%% Итоговые показатели

if strcmp(status,'diverged')

    e1 = inf;
    error_ratio = inf;
    delta_log10 = inf;

end

res.F = F;
res.B = B;

res.ef = ef;
res.eb = eb;

res.err_iter = err_iter(1:n_it);

res.e0 = e0;
res.e1 = e1;

res.error_ratio = error_ratio;
res.delta_log10 = delta_log10;

res.n_it = n_it;
res.status = status;

res.selected_error = max(abs( ...
    F(:,variable)-M(:,variable)));

res.global_error = max(abs(F(:)-M(:)));

res.target_reached = delta_log10 <= target_delta;

end


%% =========================================================
% 13. ГРАФИКИ
% ==========================================================

function makePlots(res,M,dt,variable,folder,name)

N = size(M,1)-1;

t = (0:N)*dt;

%% Графики

fig = figure('Color','w', ...
    'Position',[100 100 1300 850]);

%% 1. Ведущая и ведомая системы

subplot(2,2,1);
plot(t,M(:,variable),'r','LineWidth',1.4);
hold on;

plot(t,res.F(:,variable),'b--','LineWidth',1.2);

xlabel('Время, с');
ylabel(name);

title(['Синхронизация координаты ',name]);
legend('Ведущая','Ведомая','Location','best');
grid on;

%% 2. Ошибка прямого прохода

subplot(2,2,2);
semilogy(t,max(res.ef,1e-16),'LineWidth',1.3);
xlabel('Время, с');
ylabel('Ошибка');
title('Ошибка прямого прохода');

grid on;

%% 3. Ошибка обратного прохода
subplot(2,2,3);

semilogy(t,max(res.eb,1e-16),'LineWidth',1.3);
set(gca,'XDir','reverse');
xlabel('Время, с');
ylabel('Ошибка');
title('Ошибка обратного прохода');

grid on;

%% 4. Сходимость

subplot(2,2,4);
semilogy(1:res.n_it, max(res.err_iter,1e-16),'k-','LineWidth',1.3);

xlabel('Итерация');
ylabel('Максимальная ошибка координаты');
title('Итерационный процесс');
grid on;

sgtitle(sprintf('%s: DeltaLog10 = %.6f',name,res.delta_log10));

saveas(fig,fullfile(folder,'BEST_RESULT.png'));
savefig(fig,fullfile(folder,'BEST_RESULT.fig'));
close(fig);

%% Отдельный график ошибки возврата

fig2 = figure('Color','w');
bar([res.e0,res.e1]);
set(gca,'YScale','log');
xticklabels({'e_0','e_1'});
ylabel('Ошибка');
title(sprintf('%s: отношение e_1/e_0 = %.4e',name,res.error_ratio));
grid on;
saveas(fig2,fullfile(folder,'RETURN_ERROR.png'));
close(fig2);

end


%% =========================================================
% 14. ОДИН ШАГ ИНТЕГРИРОВАНИЯ

function vn = kd_step_5d_sync(v,dt,K,M,p,s)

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

h1 = dt*s;
h2 = dt*(1-s);

x = v(1);
y = v(2);
z = v(3);
u = v(4);
w = v(5);

%% Первый проход: x -> y -> z -> u -> v

xs = x+h1*( a*(y-x)+b*u+K(1)*err(1));
ys = y+h1*( c*xs+d*y-xs*z+w+K(2)*err(2));
zs = z+h1*( xs*ys-e*z+K(3)*err(3));
us = u+h1*( -m*xs-m*ys^3+K(4)*err(4));
ws = w+h1*( -n*ys*zs+K(5)*err(5));

%% Второй проход: v -> u -> z -> y -> x

wn = ws+h2*( -n*ys*zs+K(5)*err(5));
un = us+h2*( -m*xs-m*ys^3+K(4)*err(4));
zn = (zs+h2*( xs*ys+K(3)*err(3)))/(1+h2*e);
yn = (ys+h2*( c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);
xn = (xs+h2*( a*yn+b*un+K(1)*err(1)))/(1+h2*a);
vn = [xn;yn;zn;un;wn];
end
