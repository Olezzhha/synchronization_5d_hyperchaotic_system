function return_sync_5d_sparse_validation()

clc;
close all;

p.a = 1;
p.b = 7;
p.c = 9;
p.d = 2;
p.e = 6;
p.m = 3;
p.n = 7;

s = 0.5;
h = 0.0001;

T = 1500;
t_trans = 1000;

x0_m = [0.1; 0.1; 0.1; 0.1; 0.1];

offset = 1;

max_iter = 1000;
tol = 1e-12;
fl = 1e-16;

vnames = {'x','y','z','u','v'};

sparse_factors = [2 5 10];

%% =========================================================
% 2. ПАРАМЕТРЫ ЭКСПЕРИМЕНТОВ

P2 = [
    4   36    0.35   1445;  % x
    4.2 36    0.5    1240;  % y
    4.2 20.5  1      1200;  % z
    0.5 11.5  0.7    1280;  % u
    4.2 20.5  0.5    1320   % v
];

P5 = [
    2   20.5  0.3    1440;  % x
    4.2 36.5  0.45   1240;  % y
    2   36    1      1200;  % z
    1.8 19.5  0.75   1280;  % u
    4.2 36.5  0.5    1320   % v
];

P10 = [
    1   36.5  0.3    1440;  % x
    4.2 36.5  0.45   1240;  % y
    4.2 36.5  0.3    1160;  % z
    1   36.5  0.75   1280;  % u
    4.2 36.5  0.3    1320   % v
];

parameters = {P2,P5,P10};


for iq = 1:length(sparse_factors)

    P = parameters{iq};

    if ~isequal(size(P),[5 4])
        error('Для q = %d требуется матрица 5x4.', ...
            sparse_factors(iq));
    end

    if any(~isfinite(P(:)))
        error(['Не все коэффициенты введены. ', ...
            'Проверьте матрицу для q = %d.'], ...
            sparse_factors(iq));
    end

    if any(P(:,1) <= 0) || any(P(:,2) <= 0) || ...
            any(P(:,3) <= 0)

        error('Kf, Kb и WT должны быть положительными.');
    end

    if any(P(:,4) < t_trans) || ...
            any(P(:,4)+P(:,3) > T)

        error('Некорректное временное окно для q = %d.', ...
            sparse_factors(iq));
    end

end

fprintf('\n========================================\n');
fprintf('ПРОВЕРКА ВВЕДЁННЫХ ПАРАМЕТРОВ\n');
fprintf('========================================\n');

for iq = 1:length(sparse_factors)

    fprintf('\nРазреженность q = %d\n',sparse_factors(iq));

    disp(array2table(parameters{iq}, ...
        'VariableNames',{'Kf','Kb','WT','t0'}, ...
        'RowNames',vnames));

end

%% =========================================================
% 4. ПАПКИ РЕЗУЛЬТАТОВ

resultsRoot = fullfile(pwd,'results_graph_sparse');

if ~exist(resultsRoot,'dir')
    mkdir(resultsRoot);
end

for iq = 1:length(sparse_factors)

    qFolder = fullfile(resultsRoot, ...
        sprintf('SPARSE_q%d',sparse_factors(iq)));

    if ~exist(qFolder,'dir')
        mkdir(qFolder);
    end

end

%% =========================================================
% 5. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ

fprintf('\n========================================\n');
fprintf('РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ\n');
fprintf('========================================\n');

N_total = round(T/h);
N_trans = round(t_trans/h);

Xm = zeros(N_total-N_trans+1,5);

master = x0_m;

saveIndex = 0;

for k = 1:N_total

    master = kd_step_5d_sync( ...
        master,h,zeros(5,1),zeros(5,1),p,s);

    if any(~isfinite(master)) || any(abs(master)>1e8)
        error('Расходимость ведущей системы.');
    end

    if k >= N_trans

        saveIndex = saveIndex+1;
        Xm(saveIndex,:) = master';

    end

    if mod(k,max(1,round(N_total/100))) == 0

        fprintf('\rРасчёт: %.1f %%',100*k/N_total);

    end

end

fprintf('\nВедущая система рассчитана.\n');

clear master;

%% =========================================================
% 6. ПОДГОТОВКА ИТОГОВОЙ ТАБЛИЦЫ

nCases = length(sparse_factors)*5;
summary = cell(nCases,15);
results = cell(length(sparse_factors),5);
row = 0;

%% =========================================================
% 7. ПРОВЕРКА РАЗРЕЖЕННЫХ ДАННЫХ
for iq = 1:length(sparse_factors)
    q = sparse_factors(iq);
    P = parameters{iq};
    fprintf('\n\n');
    fprintf('########################################\n');
    fprintf('РАЗРЕЖЕННОСТЬ q = %d\n',q);

    %% -----------------------------------------------------
    % 7.1 Формирование разреженной траектории
    mask = false(size(Xm,1),1);
    mask(1:q:end) = true;

    Mobs = zeros(size(Xm));
    Mobs(mask,:) = Xm(mask,:);

    observed_percent = 100*mean(mask);

    fprintf('\nКоличество измерений: %d из %d\n', ...
        sum(mask),length(mask));
    fprintf('Наблюдаемых данных: %.2f %%\n', ...
        observed_percent);
    fprintf('Пропуски заполнены нулями.\n');

    %% -----------------------------------------------------
    % 7.2 Папка текущей разреженности
    qFolder = fullfile(resultsRoot, sprintf('SPARSE_q%d',q));

    %% -----------------------------------------------------
    % 7.3 Проверка пяти координат

    for iv = 1:5
        variable = iv;
        Kf_value = P(iv,1);
        Kb_value = P(iv,2);
        WT = P(iv,3);
        t0 = P(iv,4);

        fprintf('\n----------------------------------------\n');

        fprintf('q = %d | Переменная %s\n',q,vnames{iv});

        fprintf('Kf = %.8g\n',Kf_value);
        fprintf('Kb = %.8g\n',Kb_value);
        fprintf('WT = %.6f с\n',WT);
        fprintf('t0 = %.6f с\n',t0);

        %% -------------------------------------------------
        % 7.4 Выбор временного окна

        N = round(WT/h);
        i0 = round((t0-t_trans)/h)+1;
        if i0 < 1 || i0+N > size(Xm,1)
            error('Окно для q=%d, %s выходит за границы.', ...
                q,vnames{iv});
        end

        % Истинная ведущая траектория.
        Mtrue = Xm(i0:i0+N,:);
        % Наблюдаемая траектория с нулями.
        Mwindow = Mobs(i0:i0+N,:);
        % Маска измерений.
        mask_window = mask(i0:i0+N);

        %% -------------------------------------------------
        % 7.5 Коэффициенты обратной связи
        Kf = zeros(5,1);
        Kb = zeros(5,1);

        Kf(variable) = Kf_value;
        Kb(variable) = Kb_value;

        %% -------------------------------------------------
        % 7.6 Начальное условие ведомой системы

        x0_s = Mtrue(1,:)' + offset;

        %% -------------------------------------------------
        % 7.7 Возвратная синхронизация
 
        fprintf('\nЗапуск возвратной синхронизации...\n');
        res = sync_return_5d_sparse( ...
            Mtrue,Mwindow,mask_window, ...
            x0_s,Kf,Kb,h,max_iter,tol,p,s,variable,fl);
        results{iq,iv} = res;

        %% -------------------------------------------------
        % 7.8 Вывод результатов

        fprintf('\nРЕЗУЛЬТАТЫ:\n');
        fprintf('Статус: %s\n',res.status);
        fprintf('Итераций: %d\n',res.n_it);
        fprintf('Начальная ошибка e0: %.8e\n',res.e0);
        fprintf('Итоговая ошибка e1: %.8e\n',res.FinalError);
        fprintf('DeltaLog10: %.8f\n',res.DeltaLog10);
        fprintf('Максимальная ошибка выбранной координаты: %.8e\n', ...
            res.selected_error);
        fprintf('Глобальная максимальная ошибка: %.8e\n', ...
            res.global_error);
        fprintf('Глобальная евклидова ошибка: %.8e\n', ...
            res.global_euclidean_error);

        if res.DeltaLog10 < 0
            fprintf('Начальная ошибка уменьшилась.\n');

        elseif res.DeltaLog10 > 0
            fprintf('Начальная ошибка увеличилась.\n');

        else
            fprintf('Начальная ошибка не изменилась.\n');

        end

        %% -------------------------------------------------
        % 7.9 Сохранение численных результатов

        save(fullfile(qFolder, ...
            sprintf('DATA_%s.mat',vnames{iv})), ...
            'res','Mtrue','Mwindow','mask_window', ...
            'Kf','Kb','WT','t0','q','variable', ...
            'h','tol','p','s','offset');

        %% -------------------------------------------------
        % 7.10 Если нет завершённых итераций

        if res.n_it == 0
            fprintf('Графики не построены: нет завершённых итераций.\n');
            row = row+1;
            summary(row,:) = { ...
                q,vnames{iv},observed_percent, ...
                Kf_value,Kb_value,WT,t0, ...
                res.n_it,res.e0,res.FinalError, ...
                res.DeltaLog10,res.selected_error, ...
                res.global_error,res.global_euclidean_error, ...
                res.status};
            continue;
        end

        %% -------------------------------------------------
        % 7.11 Подготовка данных для графиков
        n_it = res.n_it;
        t_arr = (0:N)*h;
        eF = max(abs(res.F-Mtrue),fl);
        eB = max(abs(res.B-Mtrue),fl);

        %% =================================================
        % ГРАФИК 1. CONVERGENCE

        fig0 = figure('Color','w', ...
            'Position',[100 100 1100 650], ...
            'Visible','off');
        hold on;

        lineStyles = {'-','--','-.',':','-'};
        for j = 1:5
            semilogy(1:n_it, ...
                max(res.evar(:,j),realmin), ...
                'LineWidth',1.5, ...
                'LineStyle',lineStyles{j}, ...
                'DisplayName',['e_',vnames{j}]);
        end

        yline(tol,'k--','LineWidth',1.2, ...
            'DisplayName','Порог точности');
        xlabel('Номер итерации');
        ylabel('Максимальная абсолютная ошибка');
        title(sprintf( ...
            'Сходимость всех переменных: %s, q = %d', ...
            vnames{iv},q));
        legend('Location','best');
        grid on;
        grid minor;
        save_fig(fig0,qFolder, ...
            sprintf('CONVERGENCE_%s',vnames{iv}));

        %% =================================================
        % ГРАФИК 2. RETURN

        fig = figure('Color','w', ...
            'Position',[100 100 1400 800], ...
            'Visible','off');

        % 1. Синхронизация выбранной координаты.
        subplot(2,2,1);
        plot(t_arr,Mtrue(:,variable), ...
            'r-', ...
            'LineWidth',1.4, ...
            'DisplayName','Ведущая');
        hold on;
        plot(t_arr,res.F(:,variable), ...
            'b--', ...
            'LineWidth',1.1, ...
            'DisplayName','Ведомая');
        xlabel('t в окне, сек');
        ylabel(vnames{variable});
        grid on;
        legend('Location','best');
        title(sprintf( ...
            '%s(t), синхронизация по %s, q = %d', ...
            vnames{variable},vnames{variable},q));

        % 2. Ошибка синхронизации: проход вперёд.

        subplot(2,2,2);
        semilogy(t_arr,eF(:,1),'r-', ...
            'LineWidth',1.2,'DisplayName','e_x');
        hold on;

        semilogy(t_arr,eF(:,2),'g-', ...
            'LineWidth',1.2,'DisplayName','e_y');
        semilogy(t_arr,eF(:,3),'b-', ...
            'LineWidth',1.2,'DisplayName','e_z');
        semilogy(t_arr,eF(:,4),'m-', ...
            'LineWidth',1.2,'DisplayName','e_u');
        semilogy(t_arr,eF(:,5),'k-', ...
            'LineWidth',1.2,'DisplayName','e_v');
        xlabel('t в окне, сек');
        ylabel('Абсолютная ошибка');

        grid on;
        legend('Location','best');
        title('Ошибка синхронизации, проход ВПЕРЁД');

        % 3. Ошибка синхронизации: проход назад.

        subplot(2,2,3);
        semilogy(t_arr,eB(:,1),'r-', ...
            'LineWidth',1.2,'DisplayName','e_x');
        hold on;

        semilogy(t_arr,eB(:,2),'g-', ...
            'LineWidth',1.2,'DisplayName','e_y');

        semilogy(t_arr,eB(:,3),'b-', ...
            'LineWidth',1.2,'DisplayName','e_z');

        semilogy(t_arr,eB(:,4),'m-', ...
            'LineWidth',1.2,'DisplayName','e_u');

        semilogy(t_arr,eB(:,5),'k-', ...
            'LineWidth',1.2,'DisplayName','e_v');

        set(gca,'XDir','reverse');

        xlabel('t в окне, сек (проход назад: от WT к 0)');
        ylabel('Абсолютная ошибка');

        grid on;
        legend('Location','best');

        title('Ошибка синхронизации, проход НАЗАД');

        % 4. Сходимость всех пяти координат.

        subplot(2,2,4);

        iterations = 1:n_it;

        semilogy(iterations,max(res.evar(:,1),fl), ...
            'r-','LineWidth',1.3,'DisplayName','e_x');

        hold on;

        semilogy(iterations,max(res.evar(:,2),fl), ...
            'g-','LineWidth',1.3,'DisplayName','e_y');

        semilogy(iterations,max(res.evar(:,3),fl), ...
            'b-','LineWidth',1.3,'DisplayName','e_z');

        semilogy(iterations,max(res.evar(:,4),fl), ...
            'm-','LineWidth',1.3,'DisplayName','e_u');

        semilogy(iterations,max(res.evar(:,5),fl), ...
            'k-','LineWidth',1.3,'DisplayName','e_v');

        yline(1e-10,'--','10^{-10}', ...
            'HandleVisibility','off');

        yline(1e-12,'--','10^{-12}', ...
            'HandleVisibility','off');

        xlabel('Номер итерации');
        ylabel('Максимальная ошибка');

        grid on;
        grid minor;

        legend('Location','best','FontSize',8);

        title('Сходимость всех координат по итерациям');

        sgtitle(sprintf( ...
            'Возвратная синхронизация по %s, q = %d (Kf=%.4g, Kb=%.4g, WT=%.3f с)', ...
            vnames{iv},q,Kf_value,Kb_value,WT));

        save_fig(fig,qFolder, ...
            sprintf('RETURN_%s',vnames{iv}));

        %% =================================================
        % ГРАФИК 3. DYNAMIC_ERROR
        % ==================================================

        fig2 = figure('Color','w', ...
            'Position',[100 100 1100 650], ...
            'Visible','off');

        % Используем все сохранённые итерации.
        % 20 равномерно распределённых снимков + последняя
        % фактически выполненная итерация.

        savedIterations = res.FallIterations;
        nSnapshots = numel(savedIterations);

        cols = parula(nSnapshots);

        hold on;

        for zq = 1:nSnapshots

            % Прямой проход — сплошная линия.

            semilogy(t_arr,max(res.ef(zq,:),fl), ...
                '-', ...
                'Color',cols(zq,:), ...
                'LineWidth',1.2, ...
                'HandleVisibility','off');

            % Обратный проход — пунктирная линия.

            semilogy(t_arr,max(res.eb(zq,:),fl), ...
                '--', ...
                'Color',cols(zq,:), ...
                'LineWidth',1.2, ...
                'HandleVisibility','off');

        end

        % Обозначения направлений прохода.

        plot(nan,nan,'k-', ...
            'LineWidth',1.5, ...
            'DisplayName','Прямой проход');

        plot(nan,nan,'k--', ...
            'LineWidth',1.5, ...
            'DisplayName','Обратный проход');

        % Легенда с номерами итераций.

        for zq = 1:nSnapshots

            plot(nan,nan,'-', ...
                'Color',cols(zq,:), ...
                'LineWidth',1.5, ...
                'DisplayName',sprintf( ...
                'Итерация %d',savedIterations(zq)));

        end

        xlabel('t в окне, сек');
        ylabel('||e||');

        set(gca,'YScale','log');

        ax = gca;
        ax.YAxis.TickLabelFormat = '10^{%d}';

        grid on;
        grid minor;

        legend('Location','eastoutside','FontSize',8);

        title(sprintf( ...
            'Динамика ошибки при возвратной синхронизации по %s, q = %d (%d снимков)', ...
            vnames{iv},q,nSnapshots));

        save_fig(fig2,qFolder, ...
            sprintf('DYNAMIC_ERROR_%s',vnames{iv}));

        %% =================================================
        % ГРАФИК 4. STEPS
        % ==================================================

        fig3 = figure('Color','w', ...
            'Position',[100 100 1500 800], ...
            'Visible','off');

        tl = tiledlayout(2,3, ...
            'TileSpacing','compact', ...
            'Padding','compact');

        base = lines(5);

        % Общие пределы оси Y.

        span = max(Mtrue(:))-min(Mtrue(:));

        if span == 0
            span = 1;
        end

        yl = [min(Mtrue(:))-0.3*span, ...
              max(Mtrue(:))+0.3*span];

        % Итерации для STEPS:
        % 1, 3, 5, 10, 60 и последняя фактическая.

        stepsIterations = res.stepsIterations;
        nSteps = numel(stepsIterations);

        for zq = 1:nSteps

            it = stepsIterations(zq);

            Fi = squeeze(res.FallSteps(zq,:,:));

            nexttile;
            hold on;

            % Ведущая система — толстые светлые линии.

            for j = 1:5

                plot(t_arr,Mtrue(:,j), ...
                    '-', ...
                    'Color',0.5*base(j,:)+0.5, ...
                    'LineWidth',2.5, ...
                    'DisplayName',[vnames{j},' ведущая']);

            end

            % Ведомая система — пунктирные линии.

            for j = 1:5

                plot(t_arr,Fi(:,j), ...
                    '--', ...
                    'Color',base(j,:), ...
                    'LineWidth',1.3, ...
                    'DisplayName',[vnames{j},' ведомая']);

            end

            ylim(yl);

            grid on;

            xlabel('t в окне, сек');
            ylabel('Амплитуда');

            title(sprintf( ...
                'Итерация %d (max ошибка = %.1e)', ...
                it,res.err_iter(it)));

            if zq == 1
                legend('Location','best','FontSize',7);
            end

        end

        title(tl,sprintf( ...
            'Подтягивание ведомой к ведущей по итерациям, q = %d, связь по %s', ...
            q,vnames{iv}));

        save_fig(fig3,qFolder, ...
            sprintf('STEPS_%s',vnames{iv}));

        %% =================================================
        % ГРАФИК 5. PHASE
        % ==================================================

        fig4 = figure('Color','w', ...
            'Position',[100 100 850 600], ...
            'Visible','off');

        % Первая сохранённая итерация.

        F1 = squeeze(res.Fall(1,:,:));

        % Последняя фактически рассчитанная итерация.

        Fn = res.F;

        plot3(Mtrue(:,1),Mtrue(:,2),Mtrue(:,3), ...
            '-', ...
            'Color',[0.7 0.7 0.7], ...
            'LineWidth',3.5, ...
            'DisplayName','Ведущая');

        hold on;

        plot3(F1(:,1),F1(:,2),F1(:,3), ...
            'r-', ...
            'LineWidth',1.2, ...
            'DisplayName','Ведомая, итерация 1');

        plot3(Fn(:,1),Fn(:,2),Fn(:,3), ...
            'b--', ...
            'LineWidth',1.4, ...
            'DisplayName',sprintf( ...
            'Ведомая, итерация %d',n_it));

        % Начальная точка ведомой траектории.

        plot3(F1(1,1),F1(1,2),F1(1,3), ...
            'ko', ...
            'MarkerFaceColor','r', ...
            'HandleVisibility','off');

        xlabel('x');
        ylabel('y');
        zlabel('z');

        grid on;
        view(35,25);

        legend('Location','best');

        title(sprintf( ...
            'Фазовый портрет при возвратной синхронизации по %s, q = %d', ...
            vnames{iv},q));

        save_fig(fig4,qFolder, ...
            sprintf('PHASE_%s',vnames{iv}));

        %% -------------------------------------------------
        % 7.12 Заполнение итоговой таблицы
        % --------------------------------------------------

        row = row+1;

        summary(row,:) = { ...
            q, ...
            vnames{iv}, ...
            observed_percent, ...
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
            res.global_euclidean_error, ...
            res.status};

    end

    %% -----------------------------------------------------
    % 7.13 Сводка для текущего коэффициента разреженности
    % ------------------------------------------------------

    firstRow = (iq-1)*5+1;
    lastRow = iq*5;

    currentSummary = summary(firstRow:lastRow,:);

    currentTable = cell2table(currentSummary, ...
        'VariableNames',{ ...
        'SparseFactor', ...
        'Variable', ...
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
        'GlobalEuclideanError', ...
        'Status'});

    fprintf('\n========================================\n');
    fprintf('СВОДКА ДЛЯ q = %d\n',q);
    fprintf('========================================\n');

    disp(currentTable);

    writetable(currentTable, ...
        fullfile(qFolder,'SUMMARY.csv'));

end

%% =========================================================
% 8. ОБЩАЯ ИТОГОВАЯ ТАБЛИЦА
% ==========================================================

summaryTable = cell2table(summary, ...
    'VariableNames',{ ...
    'SparseFactor', ...
    'Variable', ...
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
    'GlobalEuclideanError', ...
    'Status'});

fprintf('\n\n');
fprintf('========================================\n');
fprintf('ОБЩАЯ ИТОГОВАЯ СВОДКА\n');
fprintf('========================================\n');

disp(summaryTable);

%% =========================================================
% 9. СОХРАНЕНИЕ ОБЩИХ РЕЗУЛЬТАТОВ
% ==========================================================

writetable(summaryTable, ...
    fullfile(resultsRoot,'SUMMARY_ALL.csv'));

save(fullfile(resultsRoot,'ALL_RESULTS.mat'), ...
    'results','summaryTable','parameters', ...
    'sparse_factors','p','h','s','T', ...
    't_trans','max_iter','tol','offset','fl');

fprintf('\n========================================\n');
fprintf('ПРОВЕРКА ЗАВЕРШЕНА\n');
fprintf('Проверено экспериментов: %d\n',row);
fprintf('Результаты сохранены:\n%s\n',resultsRoot);
fprintf('========================================\n');

end


%% =========================================================
% 10. СОХРАНЕНИЕ ГРАФИКА
% ==========================================================

function save_fig(fig,folder,name)

exportgraphics(fig, ...
    fullfile(folder,[name,'.png']), ...
    'Resolution',300);

savefig(fig,fullfile(folder,[name,'.fig']));

close(fig);

end


%% =========================================================
% 11. ОДИН ШАГ ИНТЕГРИРОВАНИЯ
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
% 12. ВОЗВРАТНАЯ СИНХРОНИЗАЦИЯ ДЛЯ РАЗРЕЖЕННЫХ ДАННЫХ
% ==========================================================

function res = sync_return_5d_sparse( ...
    Mtrue,Mobs,mask,x0_s,Kf,Kb,h,max_iter,tol,p,s,variable,fl)

N = size(Mtrue,1)-1;

cf = Kf(:);
cb = -Kb(:);

F = nan(N+1,5);
B = nan(N+1,5);

%% Начальная ошибка

e0 = norm(x0_s(:)-Mtrue(1,:)',2);

%% Набор итераций для DYNAMIC_ERROR

% 20 равномерно распределённых итераций.

requestedSnapshots = unique(round(linspace(1,max_iter,20)));

FallCell = {};
efCell = {};
ebCell = {};

savedIterations = [];

%% Отдельный набор итераций для STEPS

stepsRequested = [1 3 5 10 60];

FallStepsCell = {};
stepsSavedIterations = [];

%% Подготовка хранения ошибок

evar = nan(max_iter,5);
err_iter = nan(max_iter,1);

sl = x0_s(:);

status = 'maxiter';

n_it = 0;

F_last = nan(N+1,5);
B_last = nan(N+1,5);

%% =========================================================
% ИТЕРАЦИОННЫЙ ПРОЦЕСС
% ==========================================================

for it = 1:max_iter

    %% Прямой проход

    F(1,:) = sl';

    for n = 1:N

        % Обратная связь только при наличии измерения.

        if mask(n)
            K_current = cf;
        else
            K_current = zeros(5,1);
        end

        F(n+1,:) = kd_step_5d_sync( ...
            F(n,:)',h,K_current,Mobs(n,:)',p,s)';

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

        if mask(n)
            K_current = cb;
        else
            K_current = zeros(5,1);
        end

        B(n-1,:) = kd_step_5d_sync( ...
            B(n,:)',-h,K_current,Mobs(n,:)',p,s)';

        if any(~isfinite(B(n-1,:))) || ...
                any(abs(B(n-1,:))>1e8)

            status = 'diverged';
            break;

        end

    end

    if strcmp(status,'diverged')
        break;
    end

    %% Ошибки относительно полной ведущей системы

    E = abs(F-Mtrue);

    evar(it,:) = max(E,[],1);

    err_iter(it) = max(E(:));

    n_it = it;

    %% Евклидовы ошибки вдоль траектории

    ef_current = sqrt(sum((F-Mtrue).^2,2))';

    eb_current = sqrt(sum((B-Mtrue).^2,2))';

    %% Обновление последнего рассчитанного результата

    F_last = F;
    B_last = B;

    %% Проверка сходимости

    if err_iter(it) < tol
        status = 'ok';
    end

    %% Сохранение итераций для DYNAMIC_ERROR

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

        if isempty(stepsSavedIterations) || ...
                stepsSavedIterations(end) ~= it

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


if n_it > 0 && ...
        (isempty(savedIterations) || savedIterations(end) ~= n_it)

    FallCell{end+1} = F_last;

    efCell{end+1} = sqrt(sum((F_last-Mtrue).^2,2))';

    ebCell{end+1} = sqrt(sum((B_last-Mtrue).^2,2))';

    savedIterations(end+1) = n_it;

end

% Для STEPS.

if n_it > 0 && ...
        (isempty(stepsSavedIterations) || ...
         stepsSavedIterations(end) ~= n_it)

    FallStepsCell{end+1} = F_last;

    stepsSavedIterations(end+1) = n_it;

end

%% =========================================================
% ФОРМИРОВАНИЕ МАССИВОВ DYNAMIC_ERROR
% ==========================================================

nSnapshots = numel(savedIterations);

Fall = nan(nSnapshots,N+1,5);

ef = nan(nSnapshots,N+1);

eb = nan(nSnapshots,N+1);

for q = 1:nSnapshots

    Fall(q,:,:) = reshape(FallCell{q},1,N+1,5);

    ef(q,:) = efCell{q};

    eb(q,:) = ebCell{q};

end

nStepsSnapshots = numel(stepsSavedIterations);
FallSteps = nan(nStepsSnapshots,N+1,5);
for q = 1:nStepsSnapshots
    FallSteps(q,:,:) = reshape( ...
        FallStepsCell{q},1,N+1,5);
end

%% =========================================================
% ФОРМИРОВАНИЕ РЕЗУЛЬТАТА

res.F = F_last;
res.B = B_last;
res.evar = evar(1:n_it,:);
res.err_iter = err_iter(1:n_it);
res.Fall = Fall;
res.FallIterations = savedIterations;
res.ef = ef;
res.eb = eb;

% Данные для STEPS.
res.FallSteps = FallSteps;
res.stepsIterations = stepsSavedIterations;

res.n_it = n_it;
res.status = status;

%% =========================================================
% ОШИБКИ СИНХРОНИЗАЦИИ
% ==========================================================

res.e0 = e0;

if n_it > 0

    E_final = abs(F_last-Mtrue);
    % Максимальная ошибка выбранной координаты.
    res.selected_error = max(E_final(:,variable));
    % Глобальная максимальная покоординатная ошибка.
    res.global_error = max(E_final(:));
    % Максимальная евклидова ошибка по времени.
    res.global_euclidean_error = max( ...
        sqrt(sum((F_last-Mtrue).^2,2)));
    % Итоговая ошибка после обратного прохода.
    res.FinalError = norm( ...
        B_last(1,:)'-Mtrue(1,:)',2);
    % Изменение ошибки в логарифмическом масштабе.
    res.DeltaLog10 = log10( ...
        max(res.FinalError,realmin)/max(e0,realmin));
else
    res.selected_error = inf;
    res.global_error = inf;
    res.global_euclidean_error = inf;
    res.FinalError = inf;
    res.DeltaLog10 = inf;
end
end
