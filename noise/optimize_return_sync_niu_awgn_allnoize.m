
function optimize_return_sync_niu_awgn()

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

% 1 - x, 2 - y, 3 - z, 4 - u, 5 - v
variable = 2;

if variable < 1 || variable > 5 || variable ~= round(variable)
    error('Номер переменной должен быть от 1 до 5.');
end

% Уровни отношения сигнал/шум
SNR_values = [80 100];

% Для воспроизводимости шума
rng(42,'twister');

%% =========================================================
% 2. ПАРАМЕТРЫ ОПТИМИЗАЦИИ
Kf_values = [0.5 1 1.6 2 4];
Kb_values = [2 4 8 12 20 36];
WT_values = [0.3 0.5 0.7 1.0];
t0_values = 1000:40:1460;

max_iter_search = 50;
max_iter_final = 1000;

refine_top = 5;

refine_Kf = 0.2;
refine_Kb = 0.5;
refine_WT = 0.05;
refine_t0 = 5;

root_folder = fullfile(pwd,'results',['OPTIMIZATION_AWGN_',vnames{variable}]);
if ~exist(root_folder,'dir')
    mkdir(root_folder);
end

pool = gcp('nocreate');

if isempty(pool)
    pool = parpool('local');
end

fprintf('\nРабочих процессов: %d\n',pool.NumWorkers);

%% =========================================================
% 5. РАСЧЁТ ИСТИННОЙ ВЕДУЩЕЙ СИСТЕМЫ
fprintf('\nРасчёт ведущей системы...\n');

N_total = round(T/dt);
N_trans = round(t_trans/dt);

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;

saveIndex = 0;

for n = 1:N_total

    master = kd_step_5d_sync(master,dt, ...
        zeros(5,1),zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы.');
    end

    if n >= N_trans
        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';
    end

    if mod(n,max(1,round(N_total/100))) == 0
        fprintf('\rВедущая система: %.1f %%', ...
            100*n/N_total);
    end

end

fprintf('\nВедущая система рассчитана.\n');

clear master;

%% =========================================================
% 6. ОПТИМИЗАЦИЯ ДЛЯ КАЖДОГО УРОВНЯ SNR
% ==========================================================

all_results = table();

for snr_index = 1:length(SNR_values)

    SNR_dB = SNR_values(snr_index);

    fprintf('\n\n');
    fprintf('########################################\n');
    fprintf('ОПТИМИЗАЦИЯ AWGN: SNR = %g dB\n',SNR_dB);
    fprintf('########################################\n');

%% -----------------------------------------------------
% 6.1 ФОРМИРОВАНИЕ ЗАШУМЛЁННЫХ ДАННЫХ
% ------------------------------------------------------

% Исходная траектория
Mnoise = Xm;

% Мощность выбранной переменной
signal_power = mean(Xm(:,variable).^2);

% Мощность шума
noise_power = signal_power / 10^(SNR_dB/10);

% СКО шума
noise_sigma = sqrt(noise_power);

% Формирование AWGN только для выбранной координаты
noise = zeros(size(Xm));

noise(:,variable) = noise_sigma * ...
    randn(size(Xm,1),1);

% Добавление шума
Mnoise(:,variable) = ...
    Xm(:,variable) + noise(:,variable);

fprintf('\nУровень SNR: %.2f dB\n',SNR_dB);

fprintf('Зашумлённая переменная: %s\n', ...
    vnames{variable});

fprintf('Мощность сигнала: %.5e\n',signal_power);
fprintf('Мощность шума: %.5e\n',noise_power);
fprintf('СКО шума: %.5e\n',noise_sigma);

fprintf('\nКоличество наблюдений: %d из %d\n', ...
    size(Mnoise,1),size(Mnoise,1));

fprintf('Зашумлена только координата %s.\n', ...
    vnames{variable});

    %% -----------------------------------------------------
    % 6.2 ПАПКА ЭКСПЕРИМЕНТА
    % ------------------------------------------------------

    save_folder = fullfile(root_folder, ...
        sprintf('SNR_%gdB',SNR_dB));

    if ~exist(save_folder,'dir')
        mkdir(save_folder);
    end

    %% -----------------------------------------------------
    % 6.3 СОХРАНЕНИЕ ЗАШУМЛЁННЫХ ДАННЫХ
    % ------------------------------------------------------

    noiseTable = array2table( ...
        [Xm Mnoise noise], ...
        'VariableNames',{ ...
        'True_x','True_y','True_z','True_u','True_v', ...
        'Noisy_x','Noisy_y','Noisy_z','Noisy_u','Noisy_v', ...
        'Noise_x','Noise_y','Noise_z','Noise_u','Noise_v'});

    writetable(noiseTable, ...
        fullfile(save_folder,'NOISY_DATA.csv'));

    %% -----------------------------------------------------
    % 6.4 ФОРМИРОВАНИЕ КОМБИНАЦИЙ ПАРАМЕТРОВ
    % ------------------------------------------------------

    [A,B,C,D] = ndgrid(Kf_values,Kb_values, ...
        WT_values,t0_values);

    candidates = [A(:),B(:),C(:),D(:)];

    valid = candidates(:,4) >= t_trans & ...
        candidates(:,4)+candidates(:,3) <= T;

    candidates = candidates(valid,:);

    fprintf('\nКомбинаций первого этапа: %d\n', ...
        size(candidates,1));

    %% -----------------------------------------------------
    % 6.5 ПЕРВЫЙ ЭТАП ОПТИМИЗАЦИИ
    % ------------------------------------------------------

    fprintf('\nПервый этап оптимизации...\n');

    scores1 = runSearch(candidates,Xm,Mnoise, ...
        dt,p,s,variable,offset,t_trans, ...
        max_iter_search,tol);

    results1 = [candidates,scores1];

    results1 = results1(isfinite(results1(:,5)),:);

    if isempty(results1)
        warning('Для SNR = %g решений не найдено.',SNR_dB);
        continue;
    end

    results1 = sortrows(results1,5);

    fprintf('\nЛучшие результаты первого этапа:\n');

    disp(array2table( ...
        results1(1:min(10,size(results1,1)),:), ...
        'VariableNames',{'Kf','Kb','WT','t0', ...
        'Score','SelectedError','GlobalError','Iterations'}));

    %% -----------------------------------------------------
    % 6.6 ВТОРОЙ ЭТАП: УТОЧНЕНИЕ
    % ------------------------------------------------------

    fprintf('\nВторой этап оптимизации...\n');

    nTop = min(refine_top,size(results1,1));

    refined = [];

    for j = 1:nTop

        best_local = results1(j,1:4);

        kf = unique(max(0,best_local(1)+ ...
            (-1:1)*refine_Kf));

        kb = unique(max(0,best_local(2)+ ...
            (-1:1)*refine_Kb));

        wt = unique(max(dt,best_local(3)+ ...
            (-1:1)*refine_WT));

        t0 = unique(best_local(4)+ ...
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

    fprintf('Комбинаций уточнения: %d\n',size(refined,1));

    if ~isempty(refined)

        scores2 = runSearch(refined,Xm,Mnoise, ...
            dt,p,s,variable,offset,t_trans, ...
            max_iter_search,tol);

        results2 = [refined,scores2];

        results2 = results2(isfinite(results2(:,5)),:);

        results1 = [results1;results2];

    end

    results1 = sortrows(results1,5);

    %% -----------------------------------------------------
    % 6.7 ЛУЧШИЕ ПАРАМЕТРЫ
    % ------------------------------------------------------

    best = results1(1,:);

    Kf_best = best(1);
    Kb_best = best(2);
    WT_best = best(3);
    t0_best = best(4);

    fprintf('\n========================================\n');
    fprintf('ЛУЧШИЕ ПАРАМЕТРЫ: SNR = %g dB\n',SNR_dB);
    fprintf('========================================\n');

    fprintf('Kf = %.8g\n',Kf_best);
    fprintf('Kb = %.8g\n',Kb_best);
    fprintf('WT = %.8g\n',WT_best);
    fprintf('t0 = %.8g\n',t0_best);

    fprintf('Целевая ошибка: %.5e\n',best(5));
    fprintf('Ошибка выбранной координаты: %.5e\n',best(6));
    fprintf('Глобальная ошибка: %.5e\n',best(7));

    %% -----------------------------------------------------
    % 6.8 ПОЛНАЯ ПРОВЕРКА
    % ------------------------------------------------------

    N = round(WT_best/dt);

    i0 = round((t0_best-t_trans)/dt)+1;

    Mtrue = Xm(i0:i0+N,:);

    Mwindow = Mnoise(i0:i0+N,:);

    % Все точки являются наблюдаемыми
    mask_window = true(N+1,1);

    Kf = zeros(5,1);
    Kb = zeros(5,1);

    Kf(variable) = Kf_best;
    Kb(variable) = Kb_best;

    x0_s = Mtrue(1,:)' + offset;

    fprintf('\nПолная проверка на %d итерациях...\n', ...
        max_iter_final);

    res = sync_return_detailed( ...
        Mtrue,Mwindow,mask_window,x0_s, ...
        Kf,Kb,dt,max_iter_final,tol,p,s,variable);

    fprintf('\nСтатус: %s\n',res.status);
    fprintf('Итераций: %d\n',res.n_it);

    fprintf('Ошибка выбранной координаты: %.5e\n', ...
        res.selected_error);

    fprintf('Глобальная ошибка системы: %.5e\n', ...
        res.global_error);

    %% -----------------------------------------------------
    % 6.9 ГРАФИКИ
    % ------------------------------------------------------

    t = (0:N)*dt;

    fig = figure('Color','w', ...
        'Position',[100 100 1400 900]);

    % 1. Истинная и зашумлённая ведущая
    % вместе с ведомой системой

    subplot(2,2,1);

    plot(t,Mtrue(:,variable),'r','LineWidth',1.5);
    hold on;

    plot(t,Mwindow(:,variable),'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.7);

    plot(t,res.F(:,variable),'b--','LineWidth',1.2);

    xlabel('Время, с');
    ylabel(vnames{variable});

    title('Синхронизация зашумлённой системы');

    legend('Истинная ведущая', ...
        'Зашумлённая ведущая','Ведомая', ...
        'Location','best');

    grid on;

    % 2. Глобальная ошибка

    subplot(2,2,2);

    global_error_t = sqrt(sum((res.F-Mtrue).^2,2));

    semilogy(t,max(global_error_t,1e-16), ...
        'LineWidth',1.3);

    xlabel('Время, с');
    ylabel('Евклидова ошибка');

    title('Глобальная ошибка системы');

    grid on;

    % 3. Ошибка обратного прохода

    subplot(2,2,3);

    backward_error = sqrt(sum((res.B-Mtrue).^2,2));

    semilogy(t,max(backward_error,1e-16), ...
        'LineWidth',1.3);

    set(gca,'XDir','reverse');

    xlabel('Время, с');
    ylabel('Евклидова ошибка');

    title('Ошибка обратного прохода');

    grid on;

    % 4. Сходимость

    subplot(2,2,4);

    semilogy(1:res.n_it, ...
        max(res.err_iter,1e-16),'ko-');

    xlabel('Итерация');
    ylabel('Глобальная ошибка');

    title('Сходимость итерационного процесса');

    grid on;

    sgtitle(sprintf( ...
        'Возвратная синхронизация AWGN, SNR = %g dB', ...
        SNR_dB));

    saveas(fig,fullfile(save_folder,'BEST_RESULT.png'));

    savefig(fig,fullfile(save_folder,'BEST_RESULT.fig'));

    close(fig);

    %% -----------------------------------------------------
    % 6.10 СОХРАНЕНИЕ РЕЗУЛЬТАТОВ
    % ------------------------------------------------------

    resultTable = array2table(results1, ...
        'VariableNames',{'Kf','Kb','WT','t0', ...
        'Score','SelectedError','GlobalError','Iterations'});

    writetable(resultTable, ...
        fullfile(save_folder,'ALL_RESULTS.csv'));

save(fullfile(save_folder,'BEST_RESULT.mat'), ...
    'res','best','resultTable','Mtrue','Mwindow', ...
    'mask_window','Kf','Kb','WT_best','t0_best', ...
    'variable','SNR_dB','dt','p','s','noise_sigma', ...
    'signal_power','noise','Xm','Mnoise');

    newRow = table(SNR_dB,Kf_best,Kb_best,WT_best,t0_best, ...
        res.selected_error,res.global_error, ...
        res.n_it,string(res.status), ...
        'VariableNames',{'SNR_dB','Kf','Kb','WT','t0', ...
        'SelectedError','GlobalError','Iterations','Status'});

    all_results = [all_results;newRow];

    fprintf('\nРезультаты SNR = %g dB сохранены.\n',SNR_dB);

end

%% =========================================================
% 7. ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

fprintf('\n\n========================================\n');
fprintf('СРАВНЕНИЕ РЕЗУЛЬТАТОВ AWGN\n');
fprintf('========================================\n');

disp(all_results);

if ~isempty(all_results)

    writetable(all_results, ...
        fullfile(root_folder,'SUMMARY.csv'));

    save(fullfile(root_folder,'SUMMARY.mat'), ...
        'all_results');

end

fprintf('\n========================================\n');
fprintf('ОПТИМИЗАЦИЯ ЗАВЕРШЕНА\n');
fprintf('Результаты: %s\n',root_folder);
fprintf('========================================\n');

end


%% =========================================================
% 8. ПОИСК ПАРАМЕТРОВ
% ==========================================================

function scores = runSearch(cand,Xm,Mnoise, ...
    dt,p,s,variable,offset,t_trans,maxIter,tol)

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

    Mtrue = Xm(i0local:i0local+Nlocal,:);

    Mwindow = Mnoise(i0local:i0local+Nlocal,:);

    % Наблюдения имеются на каждом шаге
    mask_window = true(Nlocal+1,1);

    Kf_local = zeros(5,1);
    Kb_local = zeros(5,1);

    Kf_local(variable) = kf;
    Kb_local(variable) = kb;

    x0 = Mtrue(1,:)' + offset;

    try

        r = evaluateCandidate( ...
            Mtrue,Mwindow,mask_window,x0, ...
            Kf_local,Kb_local,dt,maxIter, ...
            tol,p,s,variable);

        scores(ii,:) = [r.score,r.selected_error, ...
            r.global_error,r.n_it];

    catch

        scores(ii,:) = [inf inf inf 0];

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
% 9. ОДИН ШАГ ИНТЕГРИРОВАНИЯ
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
% 10. ОЦЕНКА ОДНОЙ КОМБИНАЦИИ
% ==========================================================

function r = evaluateCandidate(Mtrue,Mobs,mask,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s,variable)

res = sync_return_core(Mtrue,Mobs,mask,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s,variable);

selected_error = res.selected_error;
global_error = res.global_error;

if strcmp(res.status,'diverged') || ...
        ~isfinite(global_error) || ...
        ~isfinite(selected_error)

    score = inf;

else

    score = log10(max(global_error,1e-16)) + ...
        0.05*log10(max(selected_error,1e-16)) + ...
        0.0001*res.n_it;

end

r.score = score;
r.selected_error = selected_error;
r.global_error = global_error;
r.n_it = res.n_it;
r.status = res.status;

end


%% =========================================================
% 11. ОСНОВНОЙ РАСЧЁТ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ
% ==========================================================

function res = sync_return_core(Mtrue,Mobs,mask,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s,variable)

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

    % ------------------------------------------------------
    % Прямой проход
    % ------------------------------------------------------

    F(1,:) = sl';

    for n = 1:N

        % Все данные наблюдаются
        K_current = cf;

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',dt,K_current,Mobs(n,:)',p,s)';

        if any(~isfinite(F(n+1,:))) || ...
                any(abs(F(n+1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % Обратный проход
    % ------------------------------------------------------

    B(N+1,:) = F(N+1,:);

    for n = N+1:-1:2

        K_current = cb;

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-dt,K_current,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    % ------------------------------------------------------
    % ОШИБКИ ОТНОСИТЕЛЬНО ИСТИННОЙ ТРАЕКТОРИИ
    % ------------------------------------------------------

    E = abs(F-Mtrue);

    selected_error = max(E(:,variable));

    global_error = max(E(:));

    err_iter(it) = global_error;

    n_it = it;

    % Обновление начального состояния
    sl = B(1,:)';

    if global_error < tol

        status = 'ok';
        break;

    end

end

if strcmp(status,'diverged')

    selected_error = inf;
    global_error = inf;

end

res.F = F;
res.B = B;

res.err_iter = err_iter(1:n_it);

res.n_it = n_it;
res.status = status;

res.selected_error = selected_error;
res.global_error = global_error;

end


%% =========================================================
% 12. ПОДРОБНАЯ ПРОВЕРКА
% ==========================================================

function res = sync_return_detailed(Mtrue,Mobs,mask,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s,variable)

res = sync_return_core(Mtrue,Mobs,mask,x0, ...
    Kf,Kb,dt,maxIter,tol,p,s,variable);

res.ef = sqrt(sum((res.F-Mtrue).^2,2))';

res.eb = sqrt(sum((res.B-Mtrue).^2,2))';

end
