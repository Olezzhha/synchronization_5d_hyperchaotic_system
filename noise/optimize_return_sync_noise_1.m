function optimize_return_sync_noise()

clc;
close all;

variables = 5:5;
vnames = {'x','y','z','u','v'};

for variable = variables

    fprintf('\n\n');
    fprintf('====================================================\n');
    fprintf('ОПТИМИЗАЦИЯ ДЛЯ ПЕРЕМЕННОЙ %s\n',vnames{variable});
    fprintf('====================================================\n');

    optimize_return_sync_noise_one(variable);

end
end


function optimize_return_sync_noise_one(variable)

vnames = {'x','y','z','u','v'};

p.a = 1;
p.b = 7;
p.c = 9;
p.d = 2;
p.e = 6;
p.m = 3;
p.n = 7;

dt = 0.0001;
s = 0.5;

T = 1500;
t_trans = 1000;

x0_m = [0.1;0.1;0.1;0.1;0.1];

offset = 1;

if variable < 1 || variable > 5 || variable ~= round(variable)
    error('Номер переменной должен быть от 1 до 5.');
end

%% ПАРАМЕТРЫ ШУМА

snr_values = [100 80 60];
noise_seed = 12345;

%% ПАРАМЕТРЫ ИТЕРАЦИЙ

max_iter_search = 40;
max_iter_final = 700;


Kf_values = [0.5 1 1.6 2 4];
Kb_values = [2 4 8 12 20 36];

WT_values = [0.3 0.5 0.7 1.0];
t0_values = 1000:40:1460;

refine_top = 5;

refine_Kf = 0.2;
refine_Kb = 0.5;
refine_WT = 0.05;
refine_t0 = 5;

fl = 1e-14;

fprintf('\nПеременная: %s\n',vnames{variable});
fprintf('Итераций при поиске: %d\n',max_iter_search);
fprintf('Итераций при финальной проверке: %d\n',max_iter_final);

%% ПАРАЛЛЕЛЬНЫЙ ПУЛ

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local');
end

fprintf('\nРабочих процессов: %d\n',pool.NumWorkers);

%% =========================================================
% 2. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ
% ==========================================================

fprintf('\nРасчёт ведущей системы...\n');

N_total = round(T/dt);
N_trans = round(t_trans/dt);

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;
saveIndex = 0;

for n = 1:N_total

    master = kd_step_5d_sync( ...
        master,dt,zeros(5,1),zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы на шаге %d.',n);
    end

    if n >= N_trans
        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';
    end

    if mod(n,max(1,round(N_total/100))) == 0
        fprintf('\rВедущая система: %.1f %%',100*n/N_total);
    end

end

fprintf('\nВедущая траектория рассчитана.\n');

clear master;

%% =========================================================
% 3. ПОДГОТОВКА AWGN
% ==========================================================

yclean = Xm(:,variable);

Psig = mean(yclean.^2);

rng(noise_seed);
wn = randn(size(yclean));

fprintf('\nМощность сигнала: %.6e\n',Psig);
fprintf('СКО сигнала: %.6e\n',std(yclean));

%% =========================================================
% 4. ПАПКИ РЕЗУЛЬТАТОВ
% ==========================================================

resultsRoot = fullfile(pwd,'results_noise_article');

if ~exist(resultsRoot,'dir')
    mkdir(resultsRoot);
end

variableFolder = fullfile(resultsRoot,vnames{variable});

if ~exist(variableFolder,'dir')
    mkdir(variableFolder);
end

fprintf('\nПапка результатов:\n%s\n',variableFolder);

nS = numel(snr_values);

summary = nan(nS,13);
statuses = repmat({'not_run'},nS,1);

%% =========================================================
% 5. ЦИКЛ ПО УРОВНЯМ ШУМА
% ==========================================================

for is = 1:nS

    snr = snr_values(is);

    sigma_n = sqrt(Psig/10^(snr/10));

    ynoisy = yclean + sigma_n*wn;

    tag = sprintf('%gdB',snr);

    fprintf('\n\n');
    fprintf('====================================================\n');
    fprintf('SNR = %g дБ\n',snr);
    fprintf('====================================================\n');

    fprintf('СКО шума sigma_n = %.8e\n',sigma_n);

    save_folder = fullfile(variableFolder, ...
        sprintf('OPTIMIZATION_%s_SNR_%s',vnames{variable},tag));

    if ~exist(save_folder,'dir')
        mkdir(save_folder);
    end

    %% -----------------------------------------------------
    % 5.1. ГРУБЫЙ ПОИСК — 50 ИТЕРАЦИЙ
    % ------------------------------------------------------

    [A,B,C,D] = ndgrid( ...
        Kf_values,Kb_values,WT_values,t0_values);

    candidates = [A(:),B(:),C(:),D(:)];

    valid = candidates(:,4) >= t_trans & ...
            candidates(:,4)+candidates(:,3) <= T;

    candidates = candidates(valid,:);

    fprintf('\nГрубый поиск: %d комбинаций\n',size(candidates,1));

    scores1 = runSearch( ...
        candidates,Xm,ynoisy,dt,p,s, ...
        variable,offset,t_trans,max_iter_search);

    results1 = [candidates,scores1];

    results1 = results1(isfinite(results1(:,5)),:);

    if isempty(results1)

        warning('Не найдено допустимых комбинаций.');

        statuses{is} = 'no_valid';
        continue;

    end

    results1 = sortrows(results1,5);

    fprintf('\nЛучшие результаты грубого поиска:\n');

    disp(array2table( ...
        results1(1:min(10,size(results1,1)),:), ...
        'VariableNames',{ ...
        'Kf','Kb','WT','t0','Score','FinalError', ...
        'DeltaLog10','SelectedError','GlobalError','Iterations'}));

    %% -----------------------------------------------------
    % 5.2. ЛОКАЛЬНОЕ УТОЧНЕНИЕ — 50 ИТЕРАЦИЙ
    % ------------------------------------------------------

    fprintf('\nЛокальное уточнение параметров...\n');

    nTop = min(refine_top,size(results1,1));

    refined = [];

    for j = 1:nTop

        best_local = results1(j,1:4);

        kf = unique(max(0,best_local(1) + ...
            (-1:1)*refine_Kf));

        kb = unique(max(0,best_local(2) + ...
            (-1:1)*refine_Kb));

        wt = unique(max(dt,best_local(3) + ...
            (-1:1)*refine_WT));

        t0 = unique(best_local(4) + ...
            (-1:1)*refine_t0);

        [A,B,C,D] = ndgrid(kf,kb,wt,t0);

        local = [A(:),B(:),C(:),D(:)];

        valid = local(:,4) >= t_trans & ...
                local(:,4)+local(:,3) <= T;

        refined = [refined;local(valid,:)];

    end

    refined = unique(refined,'rows');

    [~,ia] = setdiff(refined,candidates,'rows','stable');

    refined = refined(ia,:);

    fprintf('Комбинаций локального уточнения: %d\n', ...
        size(refined,1));

    if ~isempty(refined)

        scores2 = runSearch( ...
            refined,Xm,ynoisy,dt,p,s, ...
            variable,offset,t_trans,max_iter_search);

        results2 = [refined,scores2];

        results2 = results2(isfinite(results2(:,5)),:);

        results1 = [results1;results2];

    end

    results1 = sortrows(results1,5);

    %% -----------------------------------------------------
    % 5.3. ОТБОР ПЯТИ ЛУЧШИХ КАНДИДАТОВ
    % ------------------------------------------------------

    nFinal = min(5,size(results1,1));

    finalCandidates = results1(1:nFinal,1:4);

    fprintf('\nКандидаты для проверки на 500 итерациях:\n');

    disp(array2table(finalCandidates, ...
        'VariableNames',{'Kf','Kb','WT','t0'}));

    %% -----------------------------------------------------
    % 5.4. ФИНАЛЬНАЯ ПРОВЕРКА — 500 ИТЕРАЦИЙ
    % ------------------------------------------------------

    fprintf('\nФинальная проверка пяти кандидатов...\n');

    finalScores = runSearch( ...
        finalCandidates,Xm,ynoisy,dt,p,s, ...
        variable,offset,t_trans,max_iter_final);

    finalResults = [finalCandidates,finalScores];

    finalResults = finalResults(isfinite(finalResults(:,5)),:);

    if isempty(finalResults)

        warning('Финальная проверка не дала результатов.');

        statuses{is} = 'no_valid_final';
        continue;

    end

    % Выбор лучшего кандидата выполняется по результатам
    % 500 итераций.

    finalResults = sortrows(finalResults,5);

    best = finalResults(1,:);

    Kf_best = best(1);
    Kb_best = best(2);
    WT_best = best(3);
    t0_best = best(4);

    %% -----------------------------------------------------
    % 5.5. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕГО РЕЗУЛЬТАТА
    % ------------------------------------------------------

    N = round(WT_best/dt);

    i0 = round((t0_best-t_trans)/dt)+1;

    M = Xm(i0:i0+N,:);

    yobs = ynoisy(i0:i0+N);

    Kf = zeros(5,1);
    Kb = zeros(5,1);

    Kf(variable) = Kf_best;
    Kb(variable) = Kb_best;

    x0_s = M(1,:)'+offset;

    fprintf('\nПолная проверка лучшей комбинации...\n');

    res = sync_return_detailed( ...
        M,yobs,x0_s,Kf,Kb,dt,max_iter_final, ...
        p,s,variable,fl);

    %% -----------------------------------------------------
    % 5.6. ВЫВОД РЕЗУЛЬТАТОВ
    % ------------------------------------------------------

    fprintf('\n====================================================\n');
    fprintf('ЛУЧШИЙ РЕЗУЛЬТАТ: SNR = %g дБ\n',snr);
    fprintf('====================================================\n');

    fprintf('Переменная: %s\n',vnames{variable});

    fprintf('Kf = %.8g\n',Kf_best);
    fprintf('Kb = %.8g\n',Kb_best);
    fprintf('WT = %.8g с\n',WT_best);
    fprintf('t0 = %.8g с\n',t0_best);

    fprintf('\nИтераций поиска: %d\n',max_iter_search);
    fprintf('Итераций финальной проверки: %d\n',res.n_it);

    fprintf('\ne0 = %.8e\n',res.e0);
    fprintf('e1 = %.8e\n',res.FinalError);

    fprintf('DeltaLog10 = %.8f\n',res.DeltaLog10);

    fprintf('\nМаксимальная ошибка выбранной координаты: %.8e\n', ...
        res.selected_error);

    fprintf('Максимальная покоординатная ошибка всех координат: %.8e\n', ...
        res.global_error);

    fprintf('Изменение начального состояния между итерациями: %.8e\n', ...
        res.iteration_change);

    fprintf('СКО ошибки траекторий на последней итерации: %.8e\n', ...
        res.rms_error_iter(end));

    fprintf('СКО шума sigma_n: %.8e\n',sigma_n);

    fprintf('Статус: %s\n',res.status);

    %% -----------------------------------------------------
    % 5.7. ГРАФИК BEST_RESULT
    % ------------------------------------------------------

    t_arr = (0:N)*dt;

    eF = abs(res.F-M);
    eB = abs(res.B-M);

    fig = figure( ...
        'Color','w', ...
        'Position',[100 100 1400 850], ...
        'Visible','off');

    %% 1. СИНХРОНИЗАЦИЯ ВЫБРАННОЙ КООРДИНАТЫ

    subplot(2,2,1);

    plot(t_arr,M(:,variable), ...
        'r-', ...
        'LineWidth',1.4, ...
        'DisplayName','Ведущая (чистая)');

    hold on;

    plot(t_arr,yobs, ...
        'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.8, ...
        'DisplayName','Зашумлённое наблюдение');

    plot(t_arr,res.F(:,variable), ...
        'b--', ...
        'LineWidth',1.1, ...
        'DisplayName','Ведомая');

    xlabel('Время в окне, с');
    ylabel(vnames{variable});

    grid on;
    legend('Location','best');

    title(sprintf( ...
        'Синхронизация по координате %s', ...
        vnames{variable}));

    %% 2. ПОКОМПОНЕНТНЫЕ ОШИБКИ — ПРЯМОЙ ПРОХОД

    subplot(2,2,2);

    colors = {'r','g','b','m','k'};

    for k = 1:5

        semilogy(t_arr,max(eF(:,k),fl), ...
            'Color',colors{k}, ...
            'LineWidth',1.2, ...
            'DisplayName',['e_',vnames{k}]);

        hold on;

    end

    xlabel('Время в окне, с');
    ylabel('Абсолютная ошибка');

    grid on;
    grid minor;

    legend('Location','best','FontSize',8);

    title('Ошибка синхронизации — прямой проход');

    %% 3. ПОКОМПОНЕНТНЫЕ ОШИБКИ — ОБРАТНЫЙ ПРОХОД

    subplot(2,2,3);

    for k = 1:5

        semilogy(t_arr,max(eB(:,k),fl), ...
            'Color',colors{k}, ...
            'LineWidth',1.2, ...
            'DisplayName',['e_',vnames{k}]);

        hold on;

    end

    set(gca,'XDir','reverse');

    xlabel('Время в окне, с (обратный проход)');
    ylabel('Абсолютная ошибка');

    grid on;
    grid minor;

    legend('Location','best','FontSize',8);

    title('Ошибка синхронизации — обратный проход');

    %% 4. СХОДИМОСТЬ ВСЕХ ПЯТИ КООРДИНАТ ПО ИТЕРАЦИЯМ

    subplot(2,2,4);

    iterations = 1:res.n_it;

    for k = 1:5

        semilogy(iterations,max(res.evar(:,k),fl), ...
            'Color',colors{k}, ...
            'LineWidth',1.3, ...
            'DisplayName',['e_',vnames{k}]);

        hold on;

    end

    xlabel('Номер итерации');
    ylabel('Максимальная абсолютная ошибка');

    grid on;
    grid minor;

    legend('Location','best','FontSize',8);

    title('Сходимость всех пяти координат по итерациям');

    sgtitle(sprintf( ...
        'Возвратная синхронизация по %s, SNR = %g дБ\nKf = %.4g, Kb = %.4g, WT = %.3f с, t0 = %.2f с', ...
        vnames{variable},snr,Kf_best,Kb_best,WT_best,t0_best));

    saveas(fig,fullfile(save_folder,'BEST_RESULT.png'));

    savefig(fig,fullfile(save_folder,'BEST_RESULT.fig'));

    close(fig);

    %% -----------------------------------------------------
    % 5.8. ОТДЕЛЬНЫЙ ГРАФИК RMS ОШИБКИ И УРОВНЯ ШУМА
    % ------------------------------------------------------

    fig_rms = figure( ...
        'Color','w', ...
        'Position',[100 100 1100 650], ...
        'Visible','off');

    iterations = 1:res.n_it;

    semilogy(iterations, ...
        max(res.rms_error_iter,fl), ...
        'ko', ...
        'MarkerFaceColor','k', ...
        'MarkerSize',5, ...
        'LineStyle','none', ...
        'DisplayName','||RMS(e)||');

    hold on;

    yline(sigma_n, ...
        '--', ...
        'Color',[0.55 0.55 0.55], ...
        'LineWidth',1.5, ...
        'DisplayName','\sigma_{noise}');

    xlabel('Номер итерации');
    ylabel('Амплитуда ошибки');

    title(sprintf( ...
        'RMS ошибки синхронизации и уровень шума: %s, SNR = %g дБ', ...
        vnames{variable},snr));

    grid on;
    grid minor;

    legend('Location','best');

    saveas(fig_rms, ...
        fullfile(save_folder,'RMS_NOISE_COMPARISON.png'));

    savefig(fig_rms, ...
        fullfile(save_folder,'RMS_NOISE_COMPARISON.fig'));

    close(fig_rms);

    %% -----------------------------------------------------
    % 5.9. СОХРАНЕНИЕ РЕЗУЛЬТАТОВ
    % ------------------------------------------------------

    resultTable = array2table(finalResults, ...
        'VariableNames',{ ...
        'Kf','Kb','WT','t0','Score','FinalError', ...
        'DeltaLog10','SelectedError','GlobalError','Iterations'});

    writetable(resultTable, ...
        fullfile(save_folder,'FINAL_CANDIDATES.csv'));

    summary(is,:) = [ ...
        snr,Kf_best,Kb_best,WT_best,t0_best, ...
        res.e0,res.FinalError,res.DeltaLog10, ...
        res.selected_error,res.global_error, ...
        res.n_it,best(5),res.iteration_change];

    statuses{is} = res.status;

    save(fullfile(save_folder,'BEST_RESULT.mat'), ...
        'res','best','resultTable','M','yobs','Kf','Kb', ...
        'variable','dt','p','s','snr','sigma_n','noise_seed', ...
        'max_iter_search','max_iter_final');

end

%% =========================================================
% 6. ИТОГОВАЯ ТАБЛИЦА ПО ВСЕМ SNR
% ==========================================================

sumTable = array2table(summary, ...
    'VariableNames',{ ...
    'SNR_dB','Kf','Kb','WT','t0','e0','FinalError', ...
    'DeltaLog10','SelectedMaxError','GlobalMaxError', ...
    'Iterations','OptimizationScore','IterationChange'});

sumTable.Status = statuses;

fprintf('\n====================================================\n');
fprintf('ИТОГОВАЯ ТАБЛИЦА ДЛЯ %s\n',vnames{variable});
fprintf('====================================================\n');

disp(sumTable);

writetable(sumTable, ...
    fullfile(variableFolder, ...
    sprintf('SUMMARY_DELTA_%s.csv',vnames{variable})));

save(fullfile(variableFolder, ...
    sprintf('SUMMARY_DELTA_%s.mat',vnames{variable})), ...
    'sumTable','max_iter_search','max_iter_final');

fprintf('\nОптимизация переменной %s завершена.\n', ...
    vnames{variable});

end


%% =========================================================
% 7. ПАРАЛЛЕЛЬНЫЙ ПОИСК
% ==========================================================

function scores = runSearch(cand,Xm,ynoisy,dt,p,s, ...
    variable,offset,t_trans,nIterations)

count = size(cand,1);

% Столбцы:
% 1 Score
% 2 FinalError
% 3 DeltaLog10
% 4 SelectedError
% 5 GlobalError
% 6 Iterations

scores = inf(count,6);

if count == 0
    return;
end

progress = 0;
lastPercent = -1;

dq = parallel.pool.DataQueue;

afterEach(dq,@updateProgress);

fprintf('\nПроверка %d комбинаций...\n',count);
fprintf('Для каждой комбинации выполняется до %d итераций.\n', ...
    nIterations);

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

    yLocal = ynoisy(i0local:i0local+Nlocal);

    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(variable) = kf;
    Kb_local(variable) = kb;

    x0 = Mlocal(1,:)'+offset;

    try

        r = evaluateCandidate( ...
            Mlocal,yLocal,x0,Kf_local,Kb_local, ...
            dt,nIterations,p,s,variable);

        if strcmp(r.status,'diverged')

            scores(ii,:) = inf(1,6);

        else

            scores(ii,:) = [ ...
                r.score, ...
                r.FinalError, ...
                r.DeltaLog10, ...
                r.selected_error, ...
                r.global_error, ...
                r.n_it];

        end

    catch

        scores(ii,:) = inf(1,6);

    end

    send(dq,1);

end

fprintf('\nПоиск завершён.\n');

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
% 8. ОЦЕНКА ОДНОЙ КОМБИНАЦИИ
% ==========================================================

function r = evaluateCandidate(M,yobs,x0,Kf,Kb, ...
    dt,nIterations,p,s,variable)

N = size(M,1)-1;

Mobs = M;
Mobs(:,variable) = yobs(:);

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

e0 = norm(x0(:)-M(1,:)',2);

if e0 < 1e-16
    error('Начальная ошибка слишком мала.');
end

F = zeros(N+1,5);
B = zeros(N+1,5);

status = 'fixed_iterations';

FinalError = inf;
DeltaLog10 = inf;

selected_error = inf;
global_error = inf;

iteration_change = inf;

n_it = 0;

for it = 1:nIterations

    %% ПРЯМОЙ ПРОХОД

    F(1,:) = sl';

    for n = 1:N

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,cf,Mobs(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% ОБРАТНЫЙ ПРОХОД

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,cb,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% ОШИБКИ ПРЯМОГО ПРОХОДА

    E = abs(F-M);

    selected_error = max(E(:,variable));
    global_error = max(E(:));

    %% ОСНОВНОЙ КРИТЕРИЙ
    % Не изменён: ошибка после обратного прохода.

    FinalError = norm(B(1,:)'-M(1,:)',2);

    DeltaLog10 = log10( ...
        max(FinalError,realmin)/max(e0,realmin));

    if ~isfinite(DeltaLog10) || ...
            ~isfinite(global_error)

        status = 'diverged';
        break;

    end

    %% ИЗМЕНЕНИЕ НАЧАЛЬНОГО СОСТОЯНИЯ

    sl_new = B(1,:)';

    iteration_change = norm(sl_new-sl,2);

    sl = sl_new;

    n_it = it;

end

%% ЦЕЛЕВАЯ ФУНКЦИЯ

if strcmp(status,'diverged') || ...
        n_it ~= nIterations || ...
        ~isfinite(DeltaLog10)

    score = inf;

else

    score = DeltaLog10;

end

r.score = score;

r.FinalError = FinalError;
r.DeltaLog10 = DeltaLog10;

r.selected_error = selected_error;
r.global_error = global_error;

r.iteration_change = iteration_change;

r.n_it = n_it;
r.status = status;

end


%% =========================================================
% 9. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕЙ КОМБИНАЦИИ
% ==========================================================

function res = sync_return_detailed(M,yobs,x0,Kf,Kb, ...
    dt,nIterations,p,s,variable,fl)

N = size(M,1)-1;

Mobs = M;
Mobs(:,variable) = yobs(:);

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

e0 = norm(x0(:)-M(1,:)',2);

F = zeros(N+1,5);
B = zeros(N+1,5);

ef = zeros(1,N+1);
eb = zeros(1,N+1);

% Максимальная абсолютная ошибка каждой координаты
% на каждой итерации.
evar = nan(nIterations,5);

% RMS ошибки между прямой траекторией ведомой
% системы и чистой ведущей траекторией.
rms_error_iter = nan(nIterations,1);

err_iter = nan(nIterations,1);

status = 'fixed_iterations';

n_it = 0;

iteration_change = inf;

FinalError = inf;
DeltaLog10 = inf;

selected_error = inf;
global_error = inf;

for it = 1:nIterations

    %% ПРЯМОЙ ПРОХОД

    F(1,:) = sl';

    for n = 1:N

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,cf,Mobs(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% ОБРАТНЫЙ ПРОХОД

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,cb,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% ОШИБКИ ПОЛНЫХ ТРАЕКТОРИЙ

    ef = sqrt(sum((F-M).^2,2))';
    eb = sqrt(sum((B-M).^2,2))';

    %% ПОКОМПОНЕНТНЫЕ ОШИБКИ

    E = abs(F-M);

    selected_error = max(E(:,variable));
    global_error = max(E(:));

    %% МАКСИМАЛЬНАЯ ОШИБКА КАЖДОЙ КООРДИНАТЫ
    % Используется только для графика сходимости.

    evar(it,:) = max(E,[],1);

    %% RMS ОШИБКА ТРАЕКТОРИИ
    % Считается по всем точкам окна и всем пяти координатам.
    % Сравнение проводится с чистой ведущей траекторией M.

    rms_error_iter(it) = sqrt(mean((F(:)-M(:)).^2));

    %% ИТОГОВАЯ ОШИБКА ПОСЛЕ ОБРАТНОГО ПРОХОДА
    % Основной критерий оставлен без изменений.

    FinalError = norm(B(1,:)'-M(1,:)',2);

    DeltaLog10 = log10( ...
        max(FinalError,realmin)/max(e0,realmin));

    %% ИЗМЕНЕНИЕ НАЧАЛЬНОГО СОСТОЯНИЯ

    sl_new = B(1,:)';

    iteration_change = norm(sl_new-sl,2);

    err_iter(it) = iteration_change;

    sl = sl_new;

    n_it = it;

end

if ~strcmp(status,'diverged') && n_it == nIterations
    status = 'fixed_iterations';
end

%% РЕЗУЛЬТАТЫ

res.F = F;
res.B = B;

res.ef = ef;
res.eb = eb;

res.evar = evar(1:n_it,:);

res.rms_error_iter = rms_error_iter(1:n_it);

res.err_iter = err_iter(1:n_it);

res.n_it = n_it;
res.status = status;

res.e0 = e0;

res.FinalError = FinalError;
res.DeltaLog10 = DeltaLog10;

res.selected_error = selected_error;
res.global_error = global_error;

res.iteration_change = iteration_change;

end


%% =========================================================
% 10. ЧИСЛЕННЫЙ ШАГ 5D СИСТЕМЫ
% ==========================================================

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

xs = x+h1*(a*(y-x)+b*u+K(1)*err(1));

ys = y+h1*(c*xs+d*y-xs*z+w+K(2)*err(2));

zs = z+h1*(xs*ys-e*z+K(3)*err(3));

us = u+h1*(-m*xs-m*ys^3+K(4)*err(4));

ws = w+h1*(-n*ys*zs+K(5)*err(5));

wn = ws+h2*(-n*ys*zs+K(5)*err(5));

un = us+h2*(-m*xs-m*ys^3+K(4)*err(4));

zn = (zs+h2*(xs*ys+K(3)*err(3)))/(1+h2*e);

yn = (ys+h2*(c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);

xn = (xs+h2*(a*yn+b*un+K(1)*err(1)))/(1+h2*a);

vn = [xn;yn;zn;un;wn];

end