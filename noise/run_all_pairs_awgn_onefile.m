function run_all_pairs_awgn_onefile()
% RUN_ALL_PAIRS_AWGN_ONEFILE
% Полный перебор направленных пар координат для возвратной синхронизации
% 5D системы Pan с AWGN в одной из двух наблюдаемых координат.
% Исключаются оба направления пары x-u:
%   noisy=x, clean=u
%   noisy=u, clean=x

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
s = 0.5;

T = 1500;
t_trans = 1000;

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 1;
tol = 1e-14;

vnames = {'x','y','z','u','v'};

% Уровни SNR, дБ
SNR_values = [80 100];

%% 2. НАСТРОЙКИ НОЧНОГО ПОИСКА
Kf_values = [0 0.5 1 1.6 2 4];
Kb_values = [0 2 4 8 12 20 36];

WT_values = [0.3 0.5 0.7 1.0];
t0_values = 1000:40:1460;

max_iter_search = 50;
max_iter_final = 1000;

refine_top = 3;

refine_Kf = 0.2;
refine_Kb = 0.5;
refine_WT = 0.05;
refine_t0 = 5;

%% 3. ФОРМИРОВАНИЕ СПИСКА НАПРАВЛЕННЫХ ПАР

excluded_pairs = [
    1 4;   % x зашумлена, u чистая
    4 1    % u зашумлена, x чистая
];

pairs = zeros(0,2);

for noisy = 1:5
    for clean = 1:5

        if noisy == clean
            continue;
        end

        if ismember([noisy clean],excluded_pairs,'rows')
            continue;
        end

        pairs(end+1,:) = [noisy clean]; %#ok<AGROW>
    end
end

fprintf('\n====================================================\n');
fprintf('ПЕРЕБОР ПАР AWGN ДЛЯ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ\n');
fprintf('====================================================\n');
fprintf('Количество направленных пар: %d\n',size(pairs,1));
fprintf('SNR: ');
fprintf('%g dB  ',SNR_values);
fprintf('\n');
fprintf('Итераций предварительного поиска: %d\n',max_iter_search);
fprintf('Итераций итоговой проверки: %d\n',max_iter_final);

%% 4. ПАПКА РЕЗУЛЬТАТОВ И ВОЗОБНОВЛЕНИЕ

root_folder = fullfile(pwd,'results','ALL_PAIRS_AWGN');

if ~exist(root_folder,'dir')
    mkdir(root_folder);
end

summary_file = fullfile(root_folder,'ALL_PAIRS_SUMMARY.csv');

summary_all = makeEmptySummary();

if exist(summary_file,'file')
    try
        summary_all = readtable(summary_file);
        fprintf('\nНайдена общая таблица. Будут использованы сохранённые результаты.\n');
    catch
        warning('Не удалось прочитать старую общую таблицу. Создаётся новая.');
        summary_all = makeEmptySummary();
    end
end

%% 5. ПАРАЛЛЕЛЬНЫЙ ПУЛ

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local');
end

fprintf('Рабочих процессов: %d\n',pool.NumWorkers);

%% 6. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ ОДИН РАЗ

fprintf('\nРасчёт чистой ведущей системы...\n');

N_total = round(T/dt);
N_trans = round(t_trans/dt);

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;
saveIndex = 0;

progressStep = max(1,round(N_total/100));

for n = 1:N_total

    master = kd_step_5d_sync(master,dt, ...
        zeros(5,1),zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы на шаге %d.',n);
    end

    if n >= N_trans
        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';
    end

    if mod(n,progressStep)==0
        fprintf('\rВедущая система: %5.1f %%',100*n/N_total);
    end
end

fprintf('\nВедущая система рассчитана. Размер массива: %d x %d\n', ...
    size(Xm,1),size(Xm,2));

clear master;

%% 7. ПЕРЕБОР ВСЕХ ПАР

for pairIndex = 1:size(pairs,1)

    noisy_variable = pairs(pairIndex,1);
    clean_variable = pairs(pairIndex,2);

    pair_name = sprintf('%s_%s', ...
        vnames{noisy_variable},vnames{clean_variable});

    pair_folder = fullfile(root_folder, ...
        ['OPTIMIZATION_AWGN_',pair_name]);

    if ~exist(pair_folder,'dir')
        mkdir(pair_folder);
    end

    fprintf('\n\n');
    fprintf('####################################################\n');
    fprintf('ПАРА %d ИЗ %d: noisy=%s, clean=%s\n', ...
        pairIndex,size(pairs,1), ...
        vnames{noisy_variable},vnames{clean_variable});
    fprintf('####################################################\n');

    for snr_index = 1:numel(SNR_values)

        SNR_dB = SNR_values(snr_index);

        save_folder = fullfile(pair_folder, ...
            sprintf('SNR_%gdB',SNR_dB));

        if ~exist(save_folder,'dir')
            mkdir(save_folder);
        end

        checkpoint_file = fullfile(save_folder,'BEST_RESULT.mat');

        % Если эта пара и SNR уже полностью рассчитаны, пропускаем.
        if exist(checkpoint_file,'file')
            try
                loaded = load(checkpoint_file,'summary_row');
                if isfield(loaded,'summary_row')
                    summary_all = upsertSummary(summary_all,loaded.summary_row);
                    writetable(summary_all,summary_file);
                    fprintf('\nУже рассчитано: %s, SNR=%g dB. Пропуск.\n', ...
                        pair_name,SNR_dB);
                    continue;
                end
            catch
                warning('Повреждён checkpoint %s. Эксперимент будет рассчитан заново.', ...
                    checkpoint_file);
            end
        end

        fprintf('\n--------------------------------------------\n');
        fprintf('Пара %s, SNR = %g dB\n',pair_name,SNR_dB);
        fprintf('--------------------------------------------\n');

        %% 7.1. ФОРМИРОВАНИЕ AWGN

        % Фиксированный seed для воспроизводимости каждой пары и SNR.
        rng(1000*pairIndex + 10*SNR_dB,'twister');

        Mnoise = Xm;

        signal_power = mean(Xm(:,noisy_variable).^2);
        noise_power = signal_power/10^(SNR_dB/10);
        noise_sigma = sqrt(noise_power);

        noise = zeros(size(Xm));
        noise(:,noisy_variable) = noise_sigma*randn(size(Xm,1),1);

        Mnoise(:,noisy_variable) = ...
            Xm(:,noisy_variable)+noise(:,noisy_variable);

        % Вторая наблюдаемая координата остаётся чистой.
        Mnoise(:,clean_variable) = Xm(:,clean_variable);

        fprintf('Зашумлённая координата: %s\n',vnames{noisy_variable});
        fprintf('Чистая координата: %s\n',vnames{clean_variable});
        fprintf('Мощность сигнала: %.6e\n',signal_power);
        fprintf('Мощность шума: %.6e\n',noise_power);
        fprintf('СКО шума: %.6e\n',noise_sigma);

        noiseTable = array2table([Xm Mnoise noise], ...
            'VariableNames',{ ...
            'True_x','True_y','True_z','True_u','True_v', ...
            'Observed_x','Observed_y','Observed_z', ...
            'Observed_u','Observed_v', ...
            'Noise_x','Noise_y','Noise_z','Noise_u','Noise_v'});

        writetable(noiseTable,fullfile(save_folder,'NOISY_DATA.csv'));

        %% 7.2. ЭТАП 1: ПОИСК КОЭФФИЦИЕНТОВ ЗАШУМЛЁННОГО КАНАЛА

        fprintf('\nЭТАП 1: поиск noisy-канала...\n');

        [A,B,C,D] = ndgrid( ...
            Kf_values,Kb_values,WT_values,t0_values);

        candidates1 = [ ...
            A(:),B(:), ...
            zeros(numel(A),1),zeros(numel(A),1), ...
            C(:),D(:)];

        valid = candidates1(:,6)>=t_trans & ...
            candidates1(:,6)+candidates1(:,5)<=T;

        candidates1 = candidates1(valid,:);

        fprintf('Кандидатов этапа 1: %d\n',size(candidates1,1));

        scores1 = runSearch(candidates1,Xm,Mnoise, ...
            dt,p,s,noisy_variable,clean_variable, ...
            offset,t_trans,max_iter_search,tol);

        results1 = [candidates1 scores1];
        results1 = results1(isfinite(results1(:,7)),:);

        if isempty(results1)
            warning('Этап 1 не дал допустимых результатов для %s, SNR=%g.', ...
                pair_name,SNR_dB);
            continue;
        end

        results1 = sortrows(results1,7);

        %% 7.3. ЭТАП 2: ПОИСК КОЭФФИЦИЕНТОВ ЧИСТОГО КАНАЛА

        fprintf('\nЭТАП 2: поиск clean-канала...\n');

        best_stage1 = results1(1,:);

        [A,B,C,D] = ndgrid( ...
            Kf_values,Kb_values,WT_values,t0_values);

        candidates2 = [ ...
            best_stage1(1)*ones(numel(A),1), ...
            best_stage1(2)*ones(numel(A),1), ...
            A(:),B(:),C(:),D(:)];

        valid = candidates2(:,6)>=t_trans & ...
            candidates2(:,6)+candidates2(:,5)<=T;

        candidates2 = candidates2(valid,:);

        fprintf('Кандидатов этапа 2: %d\n',size(candidates2,1));

        scores2 = runSearch(candidates2,Xm,Mnoise, ...
            dt,p,s,noisy_variable,clean_variable, ...
            offset,t_trans,max_iter_search,tol);

        results2 = [candidates2 scores2];
        results2 = results2(isfinite(results2(:,7)),:);

        if isempty(results2)
            warning('Этап 2 не дал допустимых результатов для %s, SNR=%g.', ...
                pair_name,SNR_dB);
            continue;
        end

        results2 = sortrows(results2,7);

        %% 7.4. СОВМЕСТНОЕ ЛОКАЛЬНОЕ УТОЧНЕНИЕ

        fprintf('\nЭТАП 3: совместное уточнение...\n');

        results_all = [results1;results2];
        results_all = sortrows(results_all,7);

        nTop = min(refine_top,size(results_all,1));
        refined = zeros(0,6);

        for j = 1:nTop

            base = results_all(j,1:6);

            kfn = unique(max(0,base(1)+(-1:1)*refine_Kf));
            kbn = unique(max(0,base(2)+(-1:1)*refine_Kb));
            kfc = unique(max(0,base(3)+(-1:1)*refine_Kf));
            kbc = unique(max(0,base(4)+(-1:1)*refine_Kb));

            wt = unique(max(dt,base(5)+(-1:1)*refine_WT));
            t0local = unique(base(6)+(-1:1)*refine_t0);

            [A,B,C,D,E,F] = ndgrid(kfn,kbn,kfc,kbc,wt,t0local);

            local = [A(:),B(:),C(:),D(:),E(:),F(:)];

            valid = local(:,6)>=t_trans & ...
                local(:,6)+local(:,5)<=T;

            refined = [refined;local(valid,:)]; %#ok<AGROW>
        end

        refined = unique(refined,'rows');

        checked = [candidates1;candidates2];
        [~,ia] = setdiff(refined,checked,'rows','stable');
        refined = refined(ia,:);

        fprintf('Кандидатов уточнения: %d\n',size(refined,1));

        if ~isempty(refined)

            scores3 = runSearch(refined,Xm,Mnoise, ...
                dt,p,s,noisy_variable,clean_variable, ...
                offset,t_trans,max_iter_search,tol);

            results3 = [refined scores3];
            results3 = results3(isfinite(results3(:,7)),:);

            if ~isempty(results3)
                results_all = [results_all;results3]; %#ok<AGROW>
            end
        end

        results_all = sortrows(results_all,7);

        %% 7.5. ЛУЧШЕЕ РЕШЕНИЕ

        best = results_all(1,:);

        Kf_noisy_best = best(1);
        Kb_noisy_best = best(2);
        Kf_clean_best = best(3);
        Kb_clean_best = best(4);
        WT_best = best(5);
        t0_best = best(6);

        fprintf('\nЛУЧШИЕ ПАРАМЕТРЫ:\n');
        fprintf('Kf_noisy = %.10g\n',Kf_noisy_best);
        fprintf('Kb_noisy = %.10g\n',Kb_noisy_best);
        fprintf('Kf_clean = %.10g\n',Kf_clean_best);
        fprintf('Kb_clean = %.10g\n',Kb_clean_best);
        fprintf('WT = %.10g\n',WT_best);
        fprintf('t0 = %.10g\n',t0_best);
        fprintf('Поисковая глобальная ошибка = %.6e\n',best(10));

        %% 7.6. ПОЛНАЯ ПРОВЕРКА НА max_iter_final

        N = round(WT_best/dt);
        i0 = round((t0_best-t_trans)/dt)+1;

        Mtrue = Xm(i0:i0+N,:);
        Mwindow = Mnoise(i0:i0+N,:);

        Kf = zeros(5,1);
        Kb = zeros(5,1);

        Kf(noisy_variable) = Kf_noisy_best;
        Kb(noisy_variable) = Kb_noisy_best;

        Kf(clean_variable) = Kf_clean_best;
        Kb(clean_variable) = Kb_clean_best;

        x0_s = Mtrue(1,:)'+offset;

        fprintf('\nИтоговая проверка: %d итераций...\n',max_iter_final);

        res = sync_return_detailed( ...
            Mtrue,Mwindow,x0_s,Kf,Kb,dt,max_iter_final, ...
            tol,p,s,noisy_variable,clean_variable);

        fprintf('Статус: %s\n',res.status);
        fprintf('Итераций: %d\n',res.n_it);
        fprintf('Ошибка noisy: %.6e\n',res.noisy_error);
        fprintf('Ошибка clean: %.6e\n',res.clean_error);
        fprintf('Глобальная покоординатная ошибка: %.6e\n',res.global_error);
        fprintf('Максимальная евклидова ошибка: %.6e\n',res.euclidean_error);

        %% 7.7. СОХРАНЕНИЕ ТАБЛИЦЫ КАНДИДАТОВ

        resultTable = array2table(results_all, ...
            'VariableNames',{ ...
            'Kf_noisy','Kb_noisy','Kf_clean','Kb_clean', ...
            'WT','t0','Score','NoisyError','CleanError', ...
            'GlobalError','Iterations'});

        writetable(resultTable,fullfile(save_folder,'ALL_RESULTS.csv'));

        %% 7.8. ГРАФИКИ

        t = (0:N)'*dt;

        fig = figure('Visible','off','Color','w', ...
            'Position',[50 50 1500 950]);

        subplot(2,3,1);
        plot(t,Mtrue(:,noisy_variable),'r','LineWidth',1.3);
        hold on;
        plot(t,Mwindow(:,noisy_variable),'Color',[0.65 0.65 0.65]);
        plot(t,res.F(:,noisy_variable),'b--','LineWidth',1.1);
        xlabel('Время, с');
        ylabel(vnames{noisy_variable});
        title(['Зашумлённый канал: ',vnames{noisy_variable}]);
        legend('Истинная ведущая','Наблюдение с шумом','Ведомая', ...
            'Location','best');
        grid on;

        subplot(2,3,2);
        plot(t,Mtrue(:,clean_variable),'r','LineWidth',1.3);
        hold on;
        plot(t,Mwindow(:,clean_variable),'Color',[0.3 0.65 0.3]);
        plot(t,res.F(:,clean_variable),'b--','LineWidth',1.1);
        xlabel('Время, с');
        ylabel(vnames{clean_variable});
        title(['Чистый канал: ',vnames{clean_variable}]);
        legend('Истинная ведущая','Чистое наблюдение','Ведомая', ...
            'Location','best');
        grid on;

        subplot(2,3,3);
        global_error_t = sqrt(sum((res.F-Mtrue).^2,2));
        semilogy(t,max(global_error_t,1e-16),'LineWidth',1.2);
        xlabel('Время, с');
        ylabel('Евклидова ошибка');
        title('Ошибка по всем пяти переменным');
        grid on;

        subplot(2,3,4);
        backward_error = sqrt(sum((res.B-Mtrue).^2,2));
        semilogy(t,max(backward_error,1e-16),'LineWidth',1.2);
        set(gca,'XDir','reverse');
        xlabel('Время, с');
        ylabel('Евклидова ошибка');
        title('Ошибка обратного прохода');
        grid on;

        subplot(2,3,5);
        semilogy(1:res.n_it,max(res.err_iter,1e-16), ...
            'ko-','LineWidth',1.0,'MarkerSize',3);
        xlabel('Итерация');
        ylabel('Глобальная ошибка');
        title('Сходимость возвратного процесса');
        grid on;

        subplot(2,3,6);
        semilogy(t,max(res.E(:,noisy_variable),1e-16), ...
            'r','LineWidth',1.2);
        hold on;
        semilogy(t,max(res.E(:,clean_variable),1e-16), ...
            'b','LineWidth',1.2);
        xlabel('Время, с');
        ylabel('Абсолютная ошибка');
        title('Ошибки выбранных координат');
        legend(['Noisy: ',vnames{noisy_variable}], ...
            ['Clean: ',vnames{clean_variable}],'Location','best');
        grid on;

        sgtitle(sprintf('Пара %s (шум), %s (чистая), SNR=%g dB', ...
            vnames{noisy_variable},vnames{clean_variable},SNR_dB));

        saveas(fig,fullfile(save_folder,'BEST_RESULT.png'));
        savefig(fig,fullfile(save_folder,'BEST_RESULT.fig'));
        close(fig);

        %% 7.9. ИТОГОВАЯ СТРОКА И CHECKPOINT

        summary_row = table( ...
            string(pair_name), ...
            string(vnames{noisy_variable}), ...
            string(vnames{clean_variable}), ...
            SNR_dB, ...
            Kf_noisy_best,Kb_noisy_best, ...
            Kf_clean_best,Kb_clean_best, ...
            WT_best,t0_best, ...
            res.noisy_error,res.clean_error, ...
            res.global_error,res.euclidean_error, ...
            res.n_it,string(res.status), ...
            'VariableNames',{ ...
            'Pair','NoisyVariable','CleanVariable','SNR_dB', ...
            'Kf_noisy','Kb_noisy','Kf_clean','Kb_clean', ...
            'WT','t0','NoisyError','CleanError', ...
            'GlobalError','EuclideanError','Iterations','Status'});

        % Сначала сохраняется полный MAT-файл. Его наличие означает,
        % что данный эксперимент завершён и его можно пропустить при
        % повторном запуске программы.
        save(checkpoint_file, ...
            'res','best','results_all','resultTable', ...
            'Mtrue','Mwindow','Kf','Kb','WT_best','t0_best', ...
            'Kf_noisy_best','Kb_noisy_best', ...
            'Kf_clean_best','Kb_clean_best', ...
            'noisy_variable','clean_variable','SNR_dB', ...
            'dt','p','s','noise_sigma','signal_power', ...
            'noise_power','noise','Xm','Mnoise','x0_s', ...
            'summary_row','-v7.3');

        summary_all = upsertSummary(summary_all,summary_row);
        writetable(summary_all,summary_file);

        fprintf('\nСохранено: %s\n',save_folder);
        fprintf('Общая таблица обновлена: %s\n',summary_file);

    end
end

%% 8. ФИНАЛЬНЫЙ ОТЧЁТ

fprintf('\n\n====================================================\n');
fprintf('ПЕРЕБОР ВСЕХ ПАР ЗАВЕРШЁН\n');
fprintf('====================================================\n');

if ~isempty(summary_all)
    disp(summary_all);
    writetable(summary_all,summary_file);
end

fprintf('Результаты находятся в:\n%s\n',root_folder);
fprintf('====================================================\n');

end


%% =========================================================
% ВСПОМОГАТЕЛЬНАЯ ФУНКЦИЯ: ПУСТАЯ ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

function T = makeEmptySummary()

T = table( ...
    strings(0,1),strings(0,1),strings(0,1), ...
    zeros(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    zeros(0,1),strings(0,1), ...
    'VariableNames',{ ...
    'Pair','NoisyVariable','CleanVariable','SNR_dB', ...
    'Kf_noisy','Kb_noisy','Kf_clean','Kb_clean', ...
    'WT','t0','NoisyError','CleanError', ...
    'GlobalError','EuclideanError','Iterations','Status'});

end


%% =========================================================
% ВСПОМОГАТЕЛЬНАЯ ФУНКЦИЯ: ОБНОВЛЕНИЕ СТРОКИ SUMMARY
% ==========================================================

function T = upsertSummary(T,newRow)

if isempty(T)
    T = newRow;
    return;
end

same = T.Pair==newRow.Pair & T.SNR_dB==newRow.SNR_dB;
T(same,:) = [];
T = [T;newRow];

end


%% =========================================================
% ПАРАЛЛЕЛЬНЫЙ ПОИСК КАНДИДАТОВ
% ==========================================================

function scores = runSearch(cand,Xm,Mnoise, ...
    dt,p,s,noisy_variable,clean_variable, ...
    offset,t_trans,maxIter,tol)

count = size(cand,1);

% Столбцы:
% [Score, NoisyError, CleanError, GlobalError, Iterations]
scores = inf(count,5);

if count==0
    return;
end

fprintf('Проверка %d комбинаций...\n',count);

parfor ii = 1:count

    kfn = cand(ii,1);
    kbn = cand(ii,2);
    kfc = cand(ii,3);
    kbc = cand(ii,4);
    WT = cand(ii,5);
    t0 = cand(ii,6);

    Nlocal = round(WT/dt);
    i0local = round((t0-t_trans)/dt)+1;

    if Nlocal<1 || i0local<1 || ...
            i0local+Nlocal>size(Xm,1)
        continue;
    end

    Mtrue_local = Xm(i0local:i0local+Nlocal,:);
    Mobs_local = Mnoise(i0local:i0local+Nlocal,:);

    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(noisy_variable) = kfn;
    Kb_local(noisy_variable) = kbn;
    Kf_local(clean_variable) = kfc;
    Kb_local(clean_variable) = kbc;

    x0 = Mtrue_local(1,:)'+offset;

    try
        r = evaluateCandidate( ...
            Mtrue_local,Mobs_local,x0, ...
            Kf_local,Kb_local,dt,maxIter, ...
            tol,p,s,noisy_variable,clean_variable);

        scores(ii,:) = [ ...
            r.score,r.noisy_error,r.clean_error, ...
            r.global_error,r.n_it];

    catch
        scores(ii,:) = [inf inf inf inf 0];
    end
end

fprintf('Поиск завершён.\n');

end


%% =========================================================
% ОДИН ШАГ ИНТЕГРИРОВАНИЯ 5D СИСТЕМЫ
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

% Прямой проход
xs = x+h1*(a*(y-x)+b*u+K(1)*err(1));
ys = y+h1*(c*xs+d*y-xs*z+w+K(2)*err(2));
zs = z+h1*(xs*ys-e*z+K(3)*err(3));
us = u+h1*(-m*xs-m*ys^3+K(4)*err(4));
ws = w+h1*(-n*ys*zs+K(5)*err(5));

% Обратный проход
wn = ws+h2*(-n*ys*zs+K(5)*err(5));
un = us+h2*(-m*xs-m*ys^3+K(4)*err(4));
zn = (zs+h2*(xs*ys+K(3)*err(3)))/(1+h2*e);
yn = (ys+h2*(c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);
xn = (xs+h2*(a*yn+b*un+K(1)*err(1)))/(1+h2*a);

vn = [xn;yn;zn;un;wn];

end


%% =========================================================
% ОЦЕНКА ОДНОЙ КОМБИНАЦИИ ПАРАМЕТРОВ
% ==========================================================

function r = evaluateCandidate(Mtrue,Mobs,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s, ...
    noisy_variable,clean_variable)

res = sync_return_core(Mtrue,Mobs,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s, ...
    noisy_variable,clean_variable);

noisy_error = res.noisy_error;
clean_error = res.clean_error;
global_error = res.global_error;

if strcmp(res.status,'diverged') || ...
        ~isfinite(global_error) || ...
        ~isfinite(noisy_error) || ...
        ~isfinite(clean_error)

    score = inf;
else
    score = log10(max(global_error,1e-16)) + ...
        0.025*log10(max(noisy_error,1e-16)) + ...
        0.025*log10(max(clean_error,1e-16)) + ...
        0.0001*res.n_it;
end

r.score = score;
r.noisy_error = noisy_error;
r.clean_error = clean_error;
r.global_error = global_error;
r.n_it = res.n_it;
r.status = res.status;

end


%% =========================================================
% ОСНОВНОЙ РАСЧЁТ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ
% ==========================================================

function res = sync_return_core(Mtrue,Mobs,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s, ...
    noisy_variable,clean_variable)

N = size(Mtrue,1)-1;

cf = Kf(:);
cb = -Kb(:);

sl = x0(:);

F = zeros(N+1,5);
B = zeros(N+1,5);

err_iter = zeros(maxIter,1);

status = 'maxiter';
n_it = 0;

for it = 1:maxIter

    % ПРЯМОЙ ПРОХОД
    F(1,:) = sl';

    for n = 1:N

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,cf,Mobs(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || any(abs(F(n+1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ОБРАТНЫЙ ПРОХОД
    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,cb,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || any(abs(B(n-1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    % ОШИБКИ ОТНОСИТЕЛЬНО НЕЗАШУМЛЁННОЙ ВЕДУЩЕЙ СИСТЕМЫ
    E = abs(F-Mtrue);

    noisy_error = max(E(:,noisy_variable));
    clean_error = max(E(:,clean_variable));
    global_error = max(E(:));
    euclidean_error = max(sqrt(sum((F-Mtrue).^2,2)));

    err_iter(it) = global_error;
    n_it = it;

    % Новое начальное состояние для следующей итерации
    sl = B(1,:)';

    if global_error<tol
        status = 'ok';
        break;
    end
end

if strcmp(status,'diverged') || n_it==0

    noisy_error = inf;
    clean_error = inf;
    global_error = inf;
    euclidean_error = inf;
    E = inf(size(Mtrue));

end

res.F = F;
res.B = B;
res.E = E;
res.err_iter = err_iter(1:n_it);
res.n_it = n_it;
res.status = status;
res.noisy_error = noisy_error;
res.clean_error = clean_error;
res.global_error = global_error;
res.euclidean_error = euclidean_error;

end


%% =========================================================
% ПОДРОБНАЯ ИТОГОВАЯ ПРОВЕРКА
% ==========================================================

function res = sync_return_detailed(Mtrue,Mobs,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s, ...
    noisy_variable,clean_variable)

res = sync_return_core(Mtrue,Mobs,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s, ...
    noisy_variable,clean_variable);

res.ef = sqrt(sum((res.F-Mtrue).^2,2))';
res.eb = sqrt(sum((res.B-Mtrue).^2,2))';

end
