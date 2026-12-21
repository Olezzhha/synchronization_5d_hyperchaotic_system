function return_sync_5d_experiments_graph()

clc;
clear;
close all;

p.a = 1;p.b = 7;p.c = 9;p.d = 2;p.e = 6;p.m = 3;p.n = 7;

s = 0.5;
h = 0.0001;

T = 1500;
t_trans = 1000;

N_total = round(T/h);
N_trans = round(t_trans/h);

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 1;

max_iter = 200;
tol = 1e-12;
fl = 1e-16;

vnames = {'x','y','z','u','v'};


cases(1).name = 'x';
cases(1).variable = 1;
cases(1).WT = 0.26;
cases(1).t0 = 1200;
cases(1).Kf = [4.5011; 0; 0; 0; 0];
cases(1).Kb = [29.517; 0; 0; 0; 0];

cases(2).name = 'y';
cases(2).variable = 2;
cases(2).WT = 0.47;
cases(2).t0 = 1240;
cases(2).Kf = [0; 4.074; 0; 0; 0];
cases(2).Kb = [0; 24.282; 0; 0; 0];

cases(3).name = 'z';
cases(3).variable = 3;
cases(3).WT = 0.98;
cases(3).t0 = 1200;
cases(3).Kf = [0; 0; 2.369; 0; 0];
cases(3).Kb = [0; 0; 9.476; 0; 0];

cases(4).name = 'u';
cases(4).variable = 4;
cases(4).WT = 0.29;
cases(4).t0 = 1440;
cases(4).Kf = [0; 0; 0; 0.82915; 0];
cases(4).Kb = [0; 0; 0; 17.948; 0];

cases(5).name = 'v';
cases(5).variable = 5;
cases(5).WT = 0.51;
cases(5).t0 = 1320;
cases(5).Kf = [0; 0; 0; 0; 4.6851];
cases(5).Kb = [0; 0; 0; 0; 13.944];

for ic = 1:numel(cases)

    if numel(cases(ic).Kf) ~= 5 || numel(cases(ic).Kb) ~= 5
        error('Векторы Kf и Kb должны иметь 5 элементов.');
    end

    if nnz(cases(ic).Kf) ~= 1 || nnz(cases(ic).Kb) ~= 1
        error('В каждом эксперименте должен быть один ненулевой коэффициент.');
    end

    if ~isequal(cases(ic).Kf ~= 0, cases(ic).Kb ~= 0)
        error('Прямой и обратный коэффициенты должны относиться к одной координате.');
    end

    if cases(ic).WT <= 0
        error('Длина временного окна должна быть положительной.');
    end

    if cases(ic).t0 < t_trans || cases(ic).t0 + cases(ic).WT > T
        error('Временное окно для %s выходит за границы расчёта.', ...
            cases(ic).name);
    end

end

% 4. ПАПКИ ДЛЯ РЕЗУЛЬТАТОВ


resultsRoot = fullfile(pwd,'results_original');

if ~exist(resultsRoot,'dir')
    mkdir(resultsRoot);
end

for ic = 1:numel(cases)
    caseFolder = fullfile(resultsRoot,cases(ic).name);
    if ~exist(caseFolder,'dir')
        mkdir(caseFolder);
    end

end

% 5. ЗАПУСК ПАРАЛЛЕЛЬНОГО ПУЛА

pool = gcp('nocreate');

if ~isempty(pool) && pool.NumWorkers ~= 4
    fprintf('Перезапуск пула для использования 4 процессов...\n');
    delete(pool);
    pool = [];

end

if isempty(pool)
    cluster = parcluster('local');
    if cluster.NumWorkers < 4
        error('Локальный профиль MATLAB поддерживает менее 4 процессов.');
    end
    pool = parpool(cluster,4);

end

fprintf('\n========================================\n');
fprintf('ПАРАЛЛЕЛЬНЫЕ ВЫЧИСЛЕНИЯ\n');
fprintf('Количество рабочих процессов: %d\n',pool.NumWorkers);
fprintf('========================================\n');

%% =========================================================
% 6. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ

fprintf('\nРасчёт ведущей системы...\n');

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;
z0 = zeros(5,1);

saveIndex = 0;

for k = 1:N_total

    master = kd_step_5d_sync(master,h,z0,z0,p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Ведущая система разошлась на шаге %d.',k);
    end

    if k >= N_trans
        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';

    end

    if mod(k,max(1,round(N_total/100))) == 0
        fprintf('\rРасчёт ведущей системы: %6.2f %%', 100*k/N_total);

    end

end

clear master;

fprintf('\nВедущая система рассчитана.\n');
fprintf('Общее время расчёта: %.2f с\n',T);
fprintf('Отброшено: %.2f с\n',t_trans);
fprintf('Длина оставшегося ряда: %.2f с\n',T-t_trans);

%% =========================================================
% 7. ВОЗВРАТНАЯ СИНХРОНИЗАЦИЯ

fprintf('\nЗапуск пяти экспериментов...\n');

results = cell(numel(cases),1);

parfor ic = 1:numel(cases)

    cs = cases(ic);

    WT_local = cs.WT;
    N_local = round(WT_local/h);

    i0 = round((cs.t0-t_trans)/h)+1;

    if i0 < 1 || i0+N_local > size(Xm,1)
        error('Окно для %s выходит за границы временного ряда.', cs.name);
    end

    % Фрагмент ведущей траектории.
    M_local = Xm(i0:i0+N_local,:);

    % Начальное состояние ведомой системы.
    x0_s_local = M_local(1,:)' + offset;

    % Номер наблюдаемой координаты.
    k_local = find(cs.Kf ~= 0,1);

    % Возвратная синхронизация.
    res_local = sync_return_5d( M_local, x0_s_local, cs.Kf, cs.Kb, ...
        h, N_local, max_iter, tol, p, s, k_local, fl);

    results{ic} = struct( 'res',res_local, 'M',M_local, 'cs',cs, ...
        'k',k_local, 'N',N_local);
end

fprintf('\nВсе параллельные расчёты завершены.\n');

%% =========================================================
% 8. ОБРАБОТКА РЕЗУЛЬТАТОВ И ПОСТРОЕНИЕ ГРАФИКОВ

for ic = 1:numel(cases)

    data = results{ic};
    res = data.res;
    M = data.M;
    cs = data.cs;
    k = data.k;
    N = data.N;

    caseFolder = fullfile(resultsRoot,cs.name);

    WT = cs.WT;
    n_it = res.n_it;

    t_arr = (0:N)*h;

    fprintf('\n------------------------------------------\n');
    fprintf('Синхронизация по переменной %s\n',cs.name);
    fprintf('Kf = %.8g\n',cs.Kf(k));
    fprintf('Kb = %.8g\n',cs.Kb(k));
    fprintf('WT = %.3f с, t0 = %.3f с\n',WT,cs.t0);

    %% Вывод статуса

    switch res.status
        case 'ok'
            fprintf('Синхронизация достигнута за %d итераций.\n',n_it);
        case 'diverged'
            fprintf('Обнаружена расходимость.\n');
            fprintf('Завершено итераций: %d\n',n_it);
        otherwise
            fprintf('Точность не достигнута за %d итераций.\n',n_it);
    end

    %% Вывод ошибок

    fprintf('\nРЕЗУЛЬТАТЫ ОЦЕНКИ ОШИБКИ\n');
    fprintf('Начальная ошибка e0: %.8e\n',res.e0);
    fprintf('Итоговая ошибка e1: %.8e\n',res.FinalError);
    fprintf('DeltaLog10: %.8f\n',res.DeltaLog10);
    fprintf('Максимальная общая ошибка: %.8e\n',res.global_error);
    fprintf('Ошибка выбранной координаты: %.8e\n',res.selected_error);
    fprintf('Количество итераций: %d\n',n_it);

    if res.DeltaLog10 < 0
        fprintf('Результат: начальная ошибка уменьшилась.\n');
    elseif res.DeltaLog10 > 0
        fprintf('Результат: начальная ошибка увеличилась.\n');
    else
        fprintf('Результат: начальная ошибка не изменилась.\n');
    end

    if n_it > 0
        fprintf('Последнее изменение начального состояния: %.8e\n',res.err_iter(end));
    end

    %% Сохранение численных результатов

    result_file = fullfile(caseFolder,['DATA_',cs.name,'.mat']);

    save(result_file,'res','M','cs','h','WT','tol','p','s','offset');

    if n_it == 0
        fprintf('Графики не построены: нет завершённых итераций.\n');
        continue;
    end

    %% Подготовка данных

    eF = max(abs(res.F-M),fl);
    eB = max(abs(res.B-M),fl);

    % Индексы реально сохранённых итераций.
    % Для графика RETURN оставляем прежний выбор снимков.

    savedIterations = res.FallIterations;

    snapshotIndices = unique(round(linspace( 1,numel(savedIterations),min(numel(savedIterations),6))));

    sel = savedIterations(snapshotIndices);

    %% =====================================================
    % ГРАФИК 1. RETURN

    fig = figure('Color','w', 'Position',[100 100 1400 800], 'Visible','off');

    % 1. Синхронизация выбранной координаты

    subplot(2,2,1);
    plot(t_arr,M(:,k), 'r-','LineWidth',1.4, 'DisplayName','Ведущая');
    hold on;

    plot(t_arr,res.F(:,k), 'b--', 'LineWidth',1.1, 'DisplayName','Ведомая (проход вперёд)');

    xlabel('t в окне, сек');
    ylabel(vnames{k});
    grid on;
    legend('Location','best');

    title(sprintf('%s(t), синхронизация по %s, последняя итерация', vnames{k},cs.name));

    % 2. Ошибка синхронизации: проход вперёд

    subplot(2,2,2);

    semilogy(t_arr,eF(:,1),'r-', 'LineWidth',1.2,'DisplayName','e_x');

    hold on;

    semilogy(t_arr,eF(:,2),'g-', 'LineWidth',1.2,'DisplayName','e_y');
    semilogy(t_arr,eF(:,3),'b-', 'LineWidth',1.2,'DisplayName','e_z');
    semilogy(t_arr,eF(:,4),'m-', 'LineWidth',1.2,'DisplayName','e_u');
    semilogy(t_arr,eF(:,5),'k-', 'LineWidth',1.2,'DisplayName','e_v');

    xlabel('t в окне, сек');
    ylabel('Абсолютная ошибка');
    grid on;
    legend('Location','best');

    title('Ошибка синхронизации, проход ВПЕРЁД');

    % 3. Ошибка синхронизации: проход назад

    subplot(2,2,3);
    semilogy(t_arr,eB(:,1),'r-', 'LineWidth',1.2,'DisplayName','e_x');
    hold on;

    semilogy(t_arr,eB(:,2),'g-', 'LineWidth',1.2,'DisplayName','e_y');
    semilogy(t_arr,eB(:,3),'b-', 'LineWidth',1.2,'DisplayName','e_z');
    semilogy(t_arr,eB(:,4),'m-', 'LineWidth',1.2,'DisplayName','e_u');
    semilogy(t_arr,eB(:,5),'k-', 'LineWidth',1.2,'DisplayName','e_v');

    set(gca,'XDir','reverse');

    xlabel('t в окне, сек (проход назад: от WT к 0)');
    ylabel('Абсолютная ошибка');

    grid on;
    legend('Location','best');

    title('Ошибка синхронизации, проход НАЗАД');

    % 4. Сходимость всех пяти координат по итерациям

    subplot(2,2,4);

    iterations = 1:n_it;

    semilogy(iterations,max(res.evar(:,1),fl), 'r-','LineWidth',1.3,'DisplayName','e_x');
    hold on;

    semilogy(iterations,max(res.evar(:,2),fl), 'g-','LineWidth',1.3,'DisplayName','e_y');
    semilogy(iterations,max(res.evar(:,3),fl),'b-','LineWidth',1.3,'DisplayName','e_z');
    semilogy(iterations,max(res.evar(:,4),fl),'m-','LineWidth',1.3,'DisplayName','e_u');
    semilogy(iterations,max(res.evar(:,5),fl), 'k-','LineWidth',1.3,'DisplayName','e_v');

    yline(1e-10,'--','10^{-10}', 'HandleVisibility','off');
    yline(1e-12,'--','10^{-12}', 'HandleVisibility','off');

    xlabel('Номер итерации');
    ylabel('Максимальная ошибка');

    grid on;
    grid minor;

    legend('Location','best','FontSize',8);
    title('Сходимость всех координат по итерациям');
    sgtitle(sprintf( 'Возвратная синхронизация по %s (Kf=%.4g, Kb=%.4g, WT=%.3f с, t0=%.2f с)', ...
        cs.name,cs.Kf(k),cs.Kb(k),WT,cs.t0));

    save_fig(fig,caseFolder,['RETURN_',cs.name]);

    %% =====================================================
    % ГРАФИК 2. DYNAMIC_ERROR — МНОЖЕСТВО ПРОХОДОВ
    % ======================================================

    fig2 = figure('Color','w', 'Position',[100 100 1100 650], 'Visible','off');

    % Используем все сохранённые итерации.
    % Эта часть оставлена без изменения.

    savedIterations = res.FallIterations;
    nSnapshots = numel(savedIterations);

    % Цветовая карта для разных итераций
    cols = parula(nSnapshots);

    hold on;
    for q = 1:nSnapshots
        it = savedIterations(q);
        % Прямой проход — сплошная линия
        semilogy(t_arr,max(res.ef(q,:),fl), '-','Color',cols(q,:),'LineWidth',1.2,'HandleVisibility','off');

        % Обратный проход — пунктирная линия
        semilogy(t_arr,max(res.eb(q,:),fl), '--', 'Color',cols(q,:), 'LineWidth',1.2, 'HandleVisibility','off');

    end

    % Обозначения направлений прохода
    plot(nan,nan,'k-', 'LineWidth',1.5,'DisplayName','Прямой проход');
    plot(nan,nan,'k--', 'LineWidth',1.5, 'DisplayName','Обратный проход');

    for q = 1:nSnapshots
        plot(nan,nan,'-', 'Color',cols(q,:), 'LineWidth',1.5, 'DisplayName',sprintf('Итерация %d',savedIterations(q)));
    end

    xlabel('t в окне, сек');
    ylabel('||e||');
    set(gca,'YScale','log');
    ax = gca;
    ax.YAxis.TickLabelFormat = '10^{%d}';
    grid on;
    grid minor;
    legend('Location','eastoutside','FontSize',8);
    title(sprintf( 'Динамика ошибки при возвратной синхронизации по %s (%d итераций)', ...
        cs.name,nSnapshots));

    save_fig(fig2,caseFolder,['DYNAMIC_ERROR_',cs.name]);

    %% =====================================================
    % ГРАФИК 3. STEPS — ПОДТЯГИВАНИЕ ВЕДОМОЙ СИСТЕМЫ
    % ======================================================

    fig3 = figure('Color','w','Position',[100 100 1500 800], 'Visible','off');
    tl = tiledlayout(2,3, 'TileSpacing','compact', 'Padding','compact');

    % Цвета пяти координат.
    base = lines(5);
    % Общие пределы оси Y для всех панелей.
    span = max(M(:))-min(M(:));
    if span == 0
        span = 1;
    end
    yl = [min(M(:))-0.3*span, max(M(:))+0.3*span];

    % Используем отдельный набор снимков для STEPS.
    % Итерации: 1, 3, 5, 10, 60 и последняя фактическая.

    stepsIterations = res.stepsIterations;
    nSteps = numel(stepsIterations);

    for q = 1:nSteps
        it = stepsIterations(q);
        % Траектория ведомой системы на выбранной итерации.
        Fi = squeeze(res.FallSteps(q,:,:));
        nexttile;
        hold on;

        % Ведущая система: толстые светлые линии.

        for j = 1:5
            plot(t_arr,M(:,j), '-','Color',0.5*base(j,:)+0.5, ...
                'LineWidth',2.5,'DisplayName',[vnames{j},' ведущая']);
        end

        % Ведомая система: пунктирные линии.
        for j = 1:5
            plot(t_arr,Fi(:,j), '--', 'Color',base(j,:),'LineWidth',1.3, ...
                'DisplayName',[vnames{j},' ведомая']);
        end

        ylim(yl);
        grid on;
        xlabel('t в окне, сек');
        ylabel('Амплитуда');
        title(sprintf('Итерация %d (max ошибка = %.1e)', it,res.err_iter(it)));
        if q == 1
            legend('Location','best','FontSize',7);
        end

    end

    title(tl,sprintf('Подтягивание ведомой к ведущей по итерациям, связь только по %s', ...
        cs.name));

    save_fig(fig3,caseFolder,['STEPS_',cs.name]);

    %% =====================================================
    % ГРАФИК 4. PHASE — ФАЗОВЫЙ ПОРТРЕТ
    % ======================================================

    fig4 = figure('Color','w', 'Position',[100 100 850 600], 'Visible','off');

    % Первая сохранённая итерация.
    F1 = squeeze(res.Fall(1,:,:));

    % Последняя итерация.
    % res.F содержит именно последнюю рассчитанную траекторию.
    Fn = res.F;
    plot3(M(:,1),M(:,2),M(:,3), '-', 'Color',[0.7 0.7 0.7],'LineWidth',3.5, ...
        'DisplayName','Ведущая');
    hold on;
    plot3(F1(:,1),F1(:,2),F1(:,3), 'r-','LineWidth',1.2,'DisplayName','Ведомая, итерация 1');
    plot3(Fn(:,1),Fn(:,2),Fn(:,3), 'b--', 'LineWidth',1.4, 'DisplayName',sprintf('Ведомая, итерация %d',n_it));

    % Начальная точка ведомой траектории.
    plot3(F1(1,1),F1(1,2),F1(1,3), 'ko', 'MarkerFaceColor','r','HandleVisibility','off');

    xlabel('x');
    ylabel('y');
    zlabel('z');
    grid on;
    view(35,25);
    legend('Location','best');
    title(sprintf('Фазовый портрет при возвратной синхронизации по %s', ...
        cs.name));
    save_fig(fig4,caseFolder,['PHASE_',cs.name]);

end

%% =========================================================
% 9. ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

summary = cell(numel(cases),12);

for ic = 1:numel(cases)

    data = results{ic};
    r = data.res;

    summary(ic,:) = { data.cs.name, data.cs.Kf(data.k), data.cs.Kb(data.k), ...
        data.cs.WT, data.cs.t0, r.n_it, r.e0, r.FinalError, r.DeltaLog10, ...
        r.selected_error, r.global_error, r.status};
end

summaryTable = cell2table(summary, 'VariableNames',{ ...
    'Variable', 'Kf', 'Kb', 'WT','t0','Iterations','InitialError', ...
    'FinalError', 'DeltaLog10','SelectedMaxError','GlobalMaxError','Status'});

fprintf('\n========================================\n');
fprintf('ИТОГОВАЯ ТАБЛИЦА\n');
fprintf('========================================\n');

disp(summaryTable);

writetable(summaryTable, fullfile(resultsRoot,'SUMMARY.csv'));

%% Сохранение всех результатов одним файлом.

save(fullfile(resultsRoot,'ALL_RESULTS.mat'), ...
    'results','summaryTable','cases','p','h','s', ...
    'T','t_trans','max_iter','tol','offset','fl');

fprintf('\n==========================================\n');
fprintf('ВСЕ ЭКСПЕРИМЕНТЫ ЗАВЕРШЕНЫ.\n');
fprintf('Результаты сохранены в:\n%s\n',resultsRoot);
fprintf('==========================================\n');

end

%% =========================================================
% 10. ФУНКЦИЯ СОХРАНЕНИЯ ГРАФИКОВ

function save_fig(fig,folder,name)
exportgraphics(fig, fullfile(folder,[name,'.png']), 'Resolution',300);
savefig(fig,fullfile(folder,[name,'.fig']));
close(fig);
end


%% =========================================================
% 11. ОДИН ШАГ ИНТЕГРИРОВАНИЯ СИСТЕМЫ

function vn = kd_step_5d_sync(v,h,K,M,par,s)

a = par.a;b = par.b;c = par.c;d = par.d;e = par.e;m = par.m;n = par.n;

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

%% Первый проход: x -> y -> z -> u -> v

xs = x+h1*(a*(y-x)+b*u+K(1)*err(1));
ys = y+h1*(c*xs+d*y-xs*z+w+K(2)*err(2));
zs = z+h1*(xs*ys-e*z+K(3)*err(3));
us = u+h1*(-m*xs-m*ys^3+K(4)*err(4));
ws = w+h1*(-n*ys*zs+K(5)*err(5));

%% Второй проход: v -> u -> z -> y -> x

wn = ws+h2*(-n*ys*zs+K(5)*err(5));
un = us+h2*(-m*xs-m*ys^3+K(4)*err(4));
zn = (zs+h2*(xs*ys+K(3)*err(3)))/(1+h2*e);
yn = (ys+h2*(c*xs-xs*zn+wn+K(2)*err(2)))/(1-h2*d);
xn = (xs+h2*(a*yn+b*un+K(1)*err(1)))/(1+h2*a);
vn = [xn;yn;zn;un;wn];

end


%% =========================================================
% 12. ФУНКЦИЯ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ
% ==========================================================

function res = sync_return_5d(M,x0_s,Kf,Kb,h,N,max_iter,tol,p,s,variable,fl)

cf = Kf(:);
cb = -Kb(:);

F = nan(N+1,5);
B = nan(N+1,5);

%% Начальная ошибка

e0 = norm(x0_s(:)-M(1,:)',2);

%% Набор итераций для DYNAMIC_ERROR

requestedSnapshots = unique(round(linspace(1,max_iter,20)));

FallCell = {};
efCell = {};
ebCell = {};

savedIterations = [];

%% Отдельный набор итераций для STEPS

% Сохраняем конкретные итерации:
% 1, 3, 5, 10, 60 и последнюю фактическую.

stepsRequested = [1 3 5 10 60];

FallStepsCell = {};
stepsSavedIterations = [];

%% Подготовка хранения ошибок

evar = nan(max_iter,5);
err_iter = nan(max_iter,1);

% Ошибки прямого и обратного проходов
% только по исследуемой координате.

forward_error_iter = nan(max_iter,1);
backward_error_iter = nan(max_iter,1);

%% Начальное состояние ведомой системы

sl = x0_s(:);

status = 'maxiter';

n_it = 0;

F_last = nan(N+1,5);
B_last = nan(N+1,5);

%% Итерационный процесс

for it = 1:max_iter

    %% Прямой проход

    F(1,:) = sl';

    for n = 1:N
        F(n+1,:) = kd_step_5d_sync(F(n,:)',h,cf,M(n,:)',p,s)';
        if any(~isfinite(F(n+1,:))) || any(abs(F(n+1,:))>1e8)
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
        B(n-1,:) = kd_step_5d_sync( B(n,:)',-h,cb,M(n,:)',p,s)';
        if any(~isfinite(B(n-1,:))) || any(abs(B(n-1,:))>1e8)
            status = 'diverged';
            break;
        end
    end

    if strcmp(status,'diverged')
        break;
    end

    %% Ошибки прямого и обратного проходов
    % По исследуемой координате.

    forward_error_iter(it) = max(abs(F(:,variable)-M(:,variable)));
    backward_error_iter(it) = max(abs( B(:,variable)-M(:,variable)));

    %% Ошибки прямой траектории по всем координатам

    E = abs(F-M);
    evar(it,:) = max(E,[],1);

    % Критерий остановки:
    % максимальная покоординатная ошибка прямого прохода.

    err_iter(it) = max(E(:));
    n_it = it;

    %% Евклидовы ошибки вдоль траектории

    ef_current = sqrt(sum((F-M).^2,2))';
    eb_current = sqrt(sum((B-M).^2,2))';

    %% Обновление последнего рассчитанного результата

    F_last = F;
    B_last = B;

    %% Проверка точности

    if err_iter(it) < tol
        status = 'ok';
    end

    %% Сохранение итераций для DYNAMIC_ERROR
    % Логика сохранения оставлена прежней.

    saveThisIteration = ismember(it,requestedSnapshots);
    if strcmp(status,'ok')
        saveThisIteration = true;
    end

    if saveThisIteration

        if isempty(savedIterations) || savedIterations(end) ~= it
            FallCell{end+1} = F;
            efCell{end+1} = ef_current;
            ebCell{end+1} = eb_current;
            savedIterations(end+1) = it;
        end
    end

    %% Отдельное сохранение итераций для STEPS

    saveThisStep = ismember(it,stepsRequested);

    if saveThisStep

        if isempty(stepsSavedIterations) || stepsSavedIterations(end) ~= it
            FallStepsCell{end+1} = F;
            stepsSavedIterations(end+1) = it;
        end
    end

    %% Переход к следующей итерации

    sl = B(1,:)';
    if strcmp(status,'ok')
        break;
    end

end

%% =========================================================
% ДОБАВЛЕНИЕ ПОСЛЕДНЕЙ ИТЕРАЦИИ
% ==========================================================

% Для DYNAMIC_ERROR.
% Последняя итерация добавляется, если ещё не сохранена.

if n_it > 0 && (isempty(savedIterations) || savedIterations(end) ~= n_it)

    FallCell{end+1} = F_last;
    efCell{end+1} = sqrt(sum((F_last-M).^2,2))';
    ebCell{end+1} = sqrt(sum((B_last-M).^2,2))';
    savedIterations(end+1) = n_it;
end

% Для STEPS.
% Последняя фактически выполненная итерация добавляется отдельно,
% если её ещё нет в наборе выбранных итераций.

if n_it > 0 && (isempty(stepsSavedIterations) ||stepsSavedIterations(end) ~= n_it)
    FallStepsCell{end+1} = F_last;

    stepsSavedIterations(end+1) = n_it;

end

%% =========================================================
% ФОРМИРОВАНИЕ МАССИВОВ DYNAMIC_ERROR
nSnapshots = numel(savedIterations);
Fall = nan(nSnapshots,N+1,5);
ef = nan(nSnapshots,N+1);
eb = nan(nSnapshots,N+1);

for q = 1:nSnapshots
    Fall(q,:,:) = reshape(FallCell{q},1,N+1,5);
    ef(q,:) = efCell{q};
    eb(q,:) = ebCell{q};
end

%% =========================================================
% ФОРМИРОВАНИЕ МАССИВОВ STEPS
nStepsSnapshots = numel(stepsSavedIterations);
FallSteps = nan(nStepsSnapshots,N+1,5);
for q = 1:nStepsSnapshots
    FallSteps(q,:,:) = reshape( FallStepsCell{q},1,N+1,5);
end

%% =========================================================
% ФОРМИРОВАНИЕ РЕЗУЛЬТАТА

res.F = F_last;
res.B = B_last;
res.err_iter = err_iter(1:n_it);
res.ef = ef;
res.eb = eb;

% Снимки для DYNAMIC_ERROR и PHASE.

res.Fall = Fall;
res.FallIterations = savedIterations;

% Отдельные снимки для STEPS.

res.FallSteps = FallSteps;
res.stepsIterations = stepsSavedIterations;
res.evar = evar(1:n_it,:);

% Сохранение ошибок прямого и обратного проходов.

res.forward_error_iter = forward_error_iter(1:n_it);
res.backward_error_iter = backward_error_iter(1:n_it);
res.status = status;
res.n_it = n_it;

%% Ошибки по отдельным координатам

if n_it > 0
    % Максимальная ошибка выбранной координаты.
    res.selected_error = max(abs( res.F(:,variable)-M(:,variable)));
    % Максимальная евклидова ошибка всей системы.
    global_error_curve = sqrt(sum((res.F-M).^2,2));
    res.global_error = max(global_error_curve);
else
    res.selected_error = NaN;
    res.global_error = NaN;
end

%% Итоговая ошибка по формуле DeltaLog10

res.e0 = e0;
res.FinalError = NaN;
res.DeltaLog10 = NaN;
if n_it > 0 && ~strcmp(status,'diverged')
    res.FinalError = norm(B_last(1,:)'-M(1,:)',2);
    res.DeltaLog10 = log10( max(res.FinalError,realmin) / max(res.e0,realmin));
end
end
