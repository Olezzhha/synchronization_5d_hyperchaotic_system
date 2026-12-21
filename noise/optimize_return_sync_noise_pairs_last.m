function optimize_return_sync_noise_pairs()

clc;
close all;

vnames = {'x','y','z','u','v'};

% Пары координат: каждая строка — два одновременно наблюдаемых канала.
pairs = {
    'y-v', 2, 5;
    'y-u', 2, 4;
    'y-x', 2, 1;
    'z-v', 3, 5;
    'x-v', 1, 5;
    'y-z', 2, 3
};

snr_values = [100 80];

for ip = 1:size(pairs,1)

    pairName = pairs{ip,1};
    k1 = pairs{ip,2};
    k2 = pairs{ip,3};
    fprintf('\n\n');
    fprintf('====================================================\n');
    fprintf('ОПТИМИЗАЦИЯ ДЛЯ ПАРЫ %s\n',pairName);
    fprintf('====================================================\n');
    optimize_return_sync_noise_pair( ...
        pairName,k1,k2,vnames,snr_values);
end
end

function optimize_return_sync_noise_pair( pairName,k1,k2,vnames,snr_values)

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

noise_seed = 12345;

%% ИТЕРАЦИИ

max_iter_search = 30;
max_iter_final = 500;

%% ГРУБЫЙ ПОИСК
% Независимые коэффициенты для двух координат.

Kf_values = [0.5 1 2 4];
Kb_values = [2 4 8 12 20 36];

WT_values = [0.3 0.5 0.7 1.0];
t0_values = 1000:50:1450;

%% ЛОКАЛЬНОЕ УТОЧНЕНИЕ

refine_top = 3;

refine_Kf = 0.2;
refine_Kb = 0.5;
refine_WT = 0.05;
refine_t0 = 5;

fl = 1e-14;

fprintf('\nПара: %s (%s и %s)\n', ...
    pairName,vnames{k1},vnames{k2});

fprintf('SNR: ');
fprintf('%g dB ',snr_values);
fprintf('\n');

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
% 3. ПОДГОТОВКА ДВУХ НЕЗАВИСИМЫХ ШУМОВЫХ КАНАЛОВ
% ==========================================================

yclean1 = Xm(:,k1);
yclean2 = Xm(:,k2);

P1 = mean(yclean1.^2);
P2 = mean(yclean2.^2);

rng(noise_seed);

noise1 = randn(size(yclean1));
noise2 = randn(size(yclean2));

fprintf('\nМощность сигнала %s: %.6e\n',vnames{k1},P1);
fprintf('Мощность сигнала %s: %.6e\n',vnames{k2},P2);

%% =========================================================
% 4. ПАПКИ РЕЗУЛЬТАТОВ
% ==========================================================

resultsRoot = fullfile(pwd,'results_noise_pairs');

if ~exist(resultsRoot,'dir')
    mkdir(resultsRoot);
end

pairFolder = fullfile(resultsRoot,pairName);

if ~exist(pairFolder,'dir')
    mkdir(pairFolder);
end

fprintf('\nПапка результатов:\n%s\n',pairFolder);

nS = numel(snr_values);

summary = nan(nS,16);
statuses = repmat({'not_run'},nS,1);

%% =========================================================
% 5. ЦИКЛ ПО УРОВНЯМ ШУМА
% ==========================================================

for is = 1:nS

    snr = snr_values(is);

    sigma1 = sqrt(P1/10^(snr/10));
    sigma2 = sqrt(P2/10^(snr/10));

    ynoisy1 = yclean1 + sigma1*noise1;
    ynoisy2 = yclean2 + sigma2*noise2;

    % Общий RMS-уровень шума двух каналов.
    sigma_noise_pair = sqrt((sigma1^2+sigma2^2)/2);

    tag = sprintf('%gdB',snr);

    fprintf('\n\n');
    fprintf('====================================================\n');
    fprintf('ПАРА %s, SNR = %g дБ\n',pairName,snr);
    fprintf('====================================================\n');

    fprintf('sigma_%s = %.8e\n',vnames{k1},sigma1);
    fprintf('sigma_%s = %.8e\n',vnames{k2},sigma2);
    fprintf('Общий RMS-уровень шума пары = %.8e\n', ...
        sigma_noise_pair);

    save_folder = fullfile(pairFolder, ...
        sprintf('SNR_%s',tag));

    if ~exist(save_folder,'dir')
        mkdir(save_folder);
    end

    %% -----------------------------------------------------
    % 5.1. ОБЪЕДИНЕНИЕ ДВУХ ЗАШУМЛЁННЫХ КАНАЛОВ
    % ------------------------------------------------------

    Ynoisy = [ynoisy1,ynoisy2];

    %% -----------------------------------------------------
    % 5.2. ГРУБЫЙ ПОИСК — 50 ИТЕРАЦИЙ
    % ------------------------------------------------------

    fprintf('\nФормирование сетки параметров...\n');

    [A,B,C,D,E,G] = ndgrid( ...
        Kf_values,Kf_values, ...
        Kb_values,Kb_values, ...
        WT_values,t0_values);

    candidates = [ ...
        A(:),B(:),C(:),D(:),E(:),G(:)];

    % Столбцы:
    % Kf1 Kf2 Kb1 Kb2 WT t0

    valid = candidates(:,6) >= t_trans & ...
            candidates(:,6)+candidates(:,5) <= T;

    candidates = candidates(valid,:);

    fprintf('Грубый поиск: %d комбинаций\n', ...
        size(candidates,1));

    scores1 = runPairSearch( ...
        candidates,Xm,Ynoisy,dt,p,s, ...
        k1,k2,offset,t_trans,max_iter_search);

    results1 = [candidates,scores1];

    results1 = results1(isfinite(results1(:,7)),:);

    if isempty(results1)

        warning('Для пары %s не найдено допустимых комбинаций.', ...
            pairName);

        statuses{is} = 'no_valid';
        continue;

    end

    results1 = sortrows(results1,7);

    fprintf('\nЛучшие результаты грубого поиска:\n');

    disp(array2table( ...
        results1(1:min(10,size(results1,1)),:), ...
        'VariableNames',{ ...
         'Kf1','Kf2','Kb1','Kb2','WT','t0', ...
        'Score','FinalError','DeltaLog10', ...
        'SelectedError1','SelectedError2', ...
        'GlobalError','Iterations'}));
    %% -----------------------------------------------------
    % 5.3. ЛОКАЛЬНОЕ УТОЧНЕНИЕ — 50 ИТЕРАЦИЙ
    % ------------------------------------------------------

    fprintf('\nЛокальное уточнение параметров...\n');

    nTop = min(refine_top,size(results1,1));

    refined = [];

    for j = 1:nTop

        best_local = results1(j,1:6);

        kf1 = unique(max(0,best_local(1)+ ...
            (-1:1)*refine_Kf));

        kf2 = unique(max(0,best_local(2)+ ...
            (-1:1)*refine_Kf));

        kb1 = unique(max(0,best_local(3)+ ...
            (-1:1)*refine_Kb));

        kb2 = unique(max(0,best_local(4)+ ...
            (-1:1)*refine_Kb));

        wt = unique(max(dt,best_local(5)+ ...
            (-1:1)*refine_WT));

        t0 = unique(best_local(6)+ ...
            (-1:1)*refine_t0);

        [A,B,C,D,E,G] = ndgrid( ...
            kf1,kf2,kb1,kb2,wt,t0);

        local = [ ...
            A(:),B(:),C(:),D(:),E(:),G(:)];

        valid = local(:,6) >= t_trans & ...
                local(:,6)+local(:,5) <= T;

        refined = [refined;local(valid,:)];

    end

    refined = unique(refined,'rows');

    [~,ia] = setdiff(refined,candidates,'rows','stable');

    refined = refined(ia,:);

    fprintf('Комбинаций локального уточнения: %d\n', ...
        size(refined,1));

    if ~isempty(refined)

        scores2 = runPairSearch( ...
            refined,Xm,Ynoisy,dt,p,s, ...
            k1,k2,offset,t_trans,max_iter_search);

        results2 = [refined,scores2];

        results2 = results2(isfinite(results2(:,7)),:);

        results1 = [results1;results2];

    end

    results1 = sortrows(results1,7);

    %% -----------------------------------------------------
    % 5.4. ОТБОР ПЯТИ ЛУЧШИХ КАНДИДАТОВ
    % ------------------------------------------------------

    nFinal = min(5,size(results1,1));

    finalCandidates = results1(1:nFinal,1:6);

    fprintf('\nКандидаты для проверки на 500 итерациях:\n');

    disp(array2table(finalCandidates, ...
        'VariableNames',{ ...
        'Kf1','Kf2','Kb1','Kb2','WT','t0'}));

    %% -----------------------------------------------------
    % 5.5. ФИНАЛЬНАЯ ПРОВЕРКА — 500 ИТЕРАЦИЙ
    % ------------------------------------------------------

    fprintf('\nФинальная проверка пяти кандидатов...\n');

    finalScores = runPairSearch( ...
        finalCandidates,Xm,Ynoisy,dt,p,s, ...
        k1,k2,offset,t_trans,max_iter_final);

    finalResults = [finalCandidates,finalScores];

    finalResults = finalResults(isfinite(finalResults(:,7)),:);

    if isempty(finalResults)

        warning('Финальная проверка не дала результатов.');

        statuses{is} = 'no_valid_final';
        continue;

    end

    % Выбираем лучший результат именно по 500 итерациям.

    finalResults = sortrows(finalResults,7);

    best = finalResults(1,:);

    Kf1_best = best(1);
    Kf2_best = best(2);

    Kb1_best = best(3);
    Kb2_best = best(4);

    WT_best = best(5);
    t0_best = best(6);

    %% -----------------------------------------------------
    % 5.6. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕЙ КОМБИНАЦИИ
    % ------------------------------------------------------

    N = round(WT_best/dt);

    i0 = round((t0_best-t_trans)/dt)+1;

    M = Xm(i0:i0+N,:);

    yobs1 = ynoisy1(i0:i0+N);
    yobs2 = ynoisy2(i0:i0+N);

    Yobs = [yobs1,yobs2];

    Kf = zeros(5,1);
    Kb = zeros(5,1);

    Kf(k1) = Kf1_best;
    Kf(k2) = Kf2_best;

    Kb(k1) = Kb1_best;
    Kb(k2) = Kb2_best;

    x0_s = M(1,:)'+offset;

    fprintf('\nПолная проверка лучшей комбинации...\n');

    res = sync_return_pair_detailed( ...
        M,Yobs,x0_s,Kf,Kb,dt,max_iter_final, ...
        p,s,k1,k2,fl);

    %% -----------------------------------------------------
    % 5.7. ВЫВОД РЕЗУЛЬТАТОВ
    % ------------------------------------------------------

    fprintf('\n====================================================\n');
    fprintf('ЛУЧШИЙ РЕЗУЛЬТАТ ДЛЯ ПАРЫ %s, SNR = %g дБ\n', ...
        pairName,snr);
    fprintf('====================================================\n');

    fprintf('Kf_%s = %.8g\n',vnames{k1},Kf1_best);
    fprintf('Kf_%s = %.8g\n',vnames{k2},Kf2_best);

    fprintf('Kb_%s = %.8g\n',vnames{k1},Kb1_best);
    fprintf('Kb_%s = %.8g\n',vnames{k2},Kb2_best);

    fprintf('WT = %.8g с\n',WT_best);
    fprintf('t0 = %.8g с\n',t0_best);

    fprintf('\nИтераций поиска: %d\n',max_iter_search);
    fprintf('Итераций финальной проверки: %d\n',res.n_it);

    fprintf('\ne0 = %.8e\n',res.e0);
    fprintf('e1 = %.8e\n',res.FinalError);

    fprintf('DeltaLog10 = %.8f\n',res.DeltaLog10);

    fprintf('\nМаксимальная ошибка первой координаты: %.8e\n', ...
        res.selected_error1);

    fprintf('Максимальная ошибка второй координаты: %.8e\n', ...
        res.selected_error2);

    fprintf('Максимальная покоординатная ошибка всей системы: %.8e\n', ...
        res.global_error);

    fprintf('RMS ошибки траекторий на последней итерации: %.8e\n', ...
        res.rms_error_iter(end));

    fprintf('RMS шума пары: %.8e\n',sigma_noise_pair);

    fprintf('Изменение начального состояния: %.8e\n', ...
        res.iteration_change);

    fprintf('Статус: %s\n',res.status);

    %% -----------------------------------------------------
    % 5.8. ГРАФИК BEST_RESULT
    % ------------------------------------------------------

    t_arr = (0:N)*dt;

    eF = abs(res.F-M);
    eB = abs(res.B-M);

    fig = figure( ...
        'Color','w', ...
        'Position',[100 100 1400 850], ...
        'Visible','off');

    colors = {'r','g','b','m','k'};

    %% 1. СИНХРОНИЗАЦИЯ ДВУХ НАБЛЮДАЕМЫХ КООРДИНАТ

    subplot(2,2,1);

    plot(t_arr,M(:,k1), ...
        'r-', ...
        'LineWidth',1.3, ...
        'DisplayName',['Ведущая ',vnames{k1}]);

    hold on;

    plot(t_arr,yobs1, ...
        'Color',[0.75 0.45 0.45], ...
        'LineWidth',0.8, ...
        'DisplayName',['Зашумлённая ',vnames{k1}]);

    plot(t_arr,res.F(:,k1), ...
        'r--', ...
        'LineWidth',1.1, ...
        'DisplayName',['Ведомая ',vnames{k1}]);

    plot(t_arr,M(:,k2), ...
        'b-', ...
        'LineWidth',1.3, ...
        'DisplayName',['Ведущая ',vnames{k2}]);

    plot(t_arr,yobs2, ...
        'Color',[0.45 0.65 0.85], ...
        'LineWidth',0.8, ...
        'DisplayName',['Зашумлённая ',vnames{k2}]);

    plot(t_arr,res.F(:,k2), ...
        'b--', ...
        'LineWidth',1.1, ...
        'DisplayName',['Ведомая ',vnames{k2}]);

    xlabel('Время в окне, с');
    ylabel('Значение координат');

    grid on;
    legend('Location','best','FontSize',7);

    title(sprintf('Синхронизация по паре %s',pairName));

    %% 2. ПОКОМПОНЕНТНЫЕ ОШИБКИ — ПРЯМОЙ ПРОХОД

    subplot(2,2,2);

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
        'Возвратная синхронизация по паре %s, SNR = %g дБ\nKf = [%.3g; %.3g], Kb = [%.3g; %.3g], WT = %.3f с, t0 = %.2f с', ...
        pairName,snr,Kf1_best,Kf2_best,Kb1_best,Kb2_best, ...
        WT_best,t0_best));

    saveas(fig,fullfile(save_folder,'BEST_RESULT.png'));

    savefig(fig,fullfile(save_folder,'BEST_RESULT.fig'));

    close(fig);

    %% -----------------------------------------------------
    % 5.9. RMS-ОШИБКА И УРОВЕНЬ ШУМА
    % ------------------------------------------------------

    fig_rms = figure( ...
        'Color','w', ...
        'Position',[100 100 1100 650], ...
        'Visible','off');

    iterations = 1:res.n_it;

    semilogy(iterations,max(res.rms_error_iter,fl), ...
        'ko', ...
        'MarkerFaceColor','k', ...
        'MarkerSize',5, ...
        'LineStyle','none', ...
        'DisplayName','||RMS(e)||');

    hold on;

    yline(sigma_noise_pair, ...
        '--', ...
        'Color',[0.55 0.55 0.55], ...
        'LineWidth',1.5, ...
        'DisplayName','\sigma_{noise}');

    xlabel('Номер итерации');
    ylabel('Амплитуда ошибки');

    title(sprintf( ...
        'RMS ошибки и уровень шума: пара %s, SNR = %g дБ', ...
        pairName,snr));

    grid on;
    grid minor;

    legend('Location','best');

    saveas(fig_rms, ...
        fullfile(save_folder,'RMS_NOISE_COMPARISON.png'));

    savefig(fig_rms, ...
        fullfile(save_folder,'RMS_NOISE_COMPARISON.fig'));

    close(fig_rms);

    %% -----------------------------------------------------
    % 5.10. СОХРАНЕНИЕ РЕЗУЛЬТАТОВ
    % ------------------------------------------------------

    resultTable = array2table(finalResults, ...
    'VariableNames',{ ...
    'Kf1','Kf2','Kb1','Kb2','WT','t0', ...
    'Score','FinalError','DeltaLog10', ...
    'SelectedError1','SelectedError2', ...
    'GlobalError','Iterations'});

    writetable(resultTable, ...
        fullfile(save_folder,'FINAL_CANDIDATES.csv'));

    summary(is,:) = [ ...
        snr, ...
        Kf1_best,Kf2_best,Kb1_best,Kb2_best, ...
        WT_best,t0_best, ...
        res.e0,res.FinalError,res.DeltaLog10, ...
        res.selected_error1,res.selected_error2, ...
        res.global_error,res.n_it, ...
        best(7),res.iteration_change];

    statuses{is} = res.status;

    save(fullfile(save_folder,'BEST_RESULT.mat'), ...
        'res','best','resultTable','M','Yobs','Kf','Kb', ...
        'k1','k2','pairName','dt','p','s','snr', ...
        'sigma1','sigma2','sigma_noise_pair','noise_seed', ...
        'max_iter_search','max_iter_final');

end

%% =========================================================
% 6. ИТОГОВАЯ ТАБЛИЦА ПО ДВУМ SNR
% ==========================================================

sumTable = array2table(summary, ...
    'VariableNames',{ ...
    'SNR_dB', ...
    'Kf1','Kf2','Kb1','Kb2', ...
    'WT','t0','e0','FinalError','DeltaLog10', ...
    'SelectedError1','SelectedError2', ...
    'GlobalMaxError','Iterations', ...
    'OptimizationScore','IterationChange'});

sumTable.Status = statuses;

fprintf('\n====================================================\n');
fprintf('ИТОГОВАЯ ТАБЛИЦА ДЛЯ ПАРЫ %s\n',pairName);
fprintf('====================================================\n');

disp(sumTable);

writetable(sumTable, ...
    fullfile(pairFolder, ...
    sprintf('SUMMARY_%s.csv',pairName)));

save(fullfile(pairFolder, ...
    sprintf('SUMMARY_%s.mat',pairName)), ...
    'sumTable','max_iter_search','max_iter_final');

fprintf('\nОптимизация пары %s завершена.\n',pairName);

end


%% =========================================================
% 7. ПАРАЛЛЕЛЬНЫЙ ПОИСК ДЛЯ ДВУХ КООРДИНАТ
% ==========================================================

function scores = runPairSearch(cand,Xm,Ynoisy,dt,p,s, ...
    k1,k2,offset,t_trans,nIterations)

count = size(cand,1);

% Столбцы scores:
% 1 Score
% 2 FinalError
% 3 DeltaLog10
% 4 SelectedError1
% 5 SelectedError2
% 6 GlobalError
% 7 Iterations

scores = inf(count,7);

if count == 0
    return;
end

progress = 0;
lastPercent = -1;

dq = parallel.pool.DataQueue;

afterEach(dq,@updateProgress);

fprintf('\nПроверка %d комбинаций...\n',count);
fprintf('Итераций для каждой комбинации: %d\n',nIterations);

parfor ii = 1:count

    kf1 = cand(ii,1);
    kf2 = cand(ii,2);

    kb1 = cand(ii,3);
    kb2 = cand(ii,4);

    WT = cand(ii,5);
    t0 = cand(ii,6);

    Nlocal = round(WT/dt);

    i0local = round((t0-t_trans)/dt)+1;

    if Nlocal < 1 || i0local < 1 || ...
            i0local+Nlocal > size(Xm,1)

        send(dq,1);
        continue;

    end

    Mlocal = Xm(i0local:i0local+Nlocal,:);

    Ylocal = Ynoisy(i0local:i0local+Nlocal,:);

    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(k1) = kf1;
    Kf_local(k2) = kf2;

    Kb_local(k1) = kb1;
    Kb_local(k2) = kb2;

    x0 = Mlocal(1,:)'+offset;

    try

        r = evaluatePairCandidate( ...
            Mlocal,Ylocal,x0,Kf_local,Kb_local, ...
            dt,nIterations,p,s,k1,k2);

        if strcmp(r.status,'diverged')

            scores(ii,:) = inf(1,7);

        else

            scores(ii,:) = [ ...
                r.score, ...
                r.FinalError, ...
                r.DeltaLog10, ...
                r.selected_error1, ...
                r.selected_error2, ...
                r.global_error, ...
                r.n_it];

        end

    catch

        scores(ii,:) = inf(1,7);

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

function r = evaluatePairCandidate(M,Yobs,x0,Kf,Kb, ...
    dt,nIterations,p,s,k1,k2)

N = size(M,1)-1;

Mobs = M;

Mobs(:,k1) = Yobs(:,1);
Mobs(:,k2) = Yobs(:,2);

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

selected_error1 = inf;
selected_error2 = inf;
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

    selected_error1 = max(E(:,k1));
    selected_error2 = max(E(:,k2));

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

r.selected_error1 = selected_error1;
r.selected_error2 = selected_error2;

r.global_error = global_error;

r.iteration_change = iteration_change;

r.n_it = n_it;
r.status = status;

end


%% =========================================================
% 9. ПОЛНАЯ ПРОВЕРКА ЛУЧШЕЙ КОМБИНАЦИИ
% ==========================================================

function res = sync_return_pair_detailed(M,Yobs,x0,Kf,Kb, ...
    dt,nIterations,p,s,k1,k2,fl)

N = size(M,1)-1;

Mobs = M;

Mobs(:,k1) = Yobs(:,1);
Mobs(:,k2) = Yobs(:,2);

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

e0 = norm(x0(:)-M(1,:)',2);

F = zeros(N+1,5);
B = zeros(N+1,5);

ef = zeros(1,N+1);
eb = zeros(1,N+1);

evar = nan(nIterations,5);

rms_error_iter = nan(nIterations,1);

err_iter = nan(nIterations,1);

status = 'fixed_iterations';

n_it = 0;

iteration_change = inf;

FinalError = inf;
DeltaLog10 = inf;

selected_error1 = inf;
selected_error2 = inf;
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

    selected_error1 = max(E(:,k1));
    selected_error2 = max(E(:,k2));

    global_error = max(E(:));

    %% МАКСИМАЛЬНАЯ ОШИБКА КАЖДОЙ КООРДИНАТЫ

    evar(it,:) = max(E,[],1);

    %% RMS ОШИБКА ПО ВСЕМ ПЯТИ КООРДИНАТАМ
    % Сравнение ведомой траектории с чистой ведущей.

    rms_error_iter(it) = sqrt(mean((F(:)-M(:)).^2));

    %% ОСНОВНОЙ КРИТЕРИЙ
    % Ошибка после обратного прохода — без изменений.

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

res.selected_error1 = selected_error1;
res.selected_error2 = selected_error2;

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