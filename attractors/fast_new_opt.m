%% inspect_attractor_multi.m — вывод нескольких аттракторов по заданным наборам осей
clear; clc; close all;

%% 1. Настройки осмотра
t_trans  = 1230;                % Время переходного процесса (должно совпадать с расчётом)
axesList = [3 2 4; 1 3 2];      % Наборы осей для 3D: 1-й график (z, y, u), 2-й график (x, z, y)
thresh   = 1e-4;                % Порог выделения крупными точками
auto_find_all = false;          % true = найти ВСЕ sync_result_*.mat в папке results; false = выбрать вручную

p  = struct('a',1,'b',7,'c',9,'d',2,'e',6,'m',3,'n',7);
s  = 0.5;
X0 = [0.1; 0.1; 0.1; 0.1; 0.1];
vnames = {'x','y','z','u','v'};

%% 2. Выбор файлов результатов
fileList = {};
if auto_find_all
    found = dir(fullfile(pwd, 'results', '**', 'sync_result_*.mat'));
    for k = 1:numel(found)
        fileList{end+1} = fullfile(found(k).folder, found(k).name); %#ok<SAGROW>
    end
else
    startDir = fullfile(pwd, 'results');
    if ~exist(startDir, 'dir'), startDir = pwd; end
    [fNames, fPath] = uigetfile(fullfile(startDir, '*.mat'), ...
        'Выберите один или несколько файлов sync_result_*.mat (через Ctrl/Shift)', 'MultiSelect', 'on');
    if isequal(fNames, 0), return; end
    if ischar(fNames)
        fileList = {fullfile(fPath, fNames)};
    else
        for k = 1:numel(fNames)
            fileList{end+1} = fullfile(fPath, fNames{k}); %#ok<SAGROW>
        end
    end
end

if isempty(fileList)
    fprintf('Файлы не найдены.\n');
    return;
end
fprintf('Выбрано файлов для отрисовки: %d | Проекций на каждый файл: %d\n', ...
    numel(fileList), size(axesList, 1));

%% 3. Цикл построения графиков по всем выбранным файлам и всем проекциям
cached_dt   = NaN;
cached_Ntot = NaN;
M_cache     = [];
figCounter  = 0;

for fIdx = 1:numel(fileList)
    S = load(fileList{fIdx});
    
    eFull    = S.eFull;
    starts   = S.starts;
    variable = S.variable;
    Kf       = S.Kf;
    Kb       = S.Kb;
    WT       = S.WT;
    dt       = S.dt;
    if isfield(S, 'offset'), offset_val = S.offset; else, offset_val = NaN; end
    
    % Восстанавливаем траекторию M (переиспользуем из памяти, если параметры сетки совпадают)
    Ntr  = round(t_trans / dt);
    Ntot = Ntr + max(starts) + round(WT / dt) + 1;
    
    if ~isequal(dt, cached_dt) || Ntot > cached_Ntot
        fprintf('[%d/%d] Генерация траектории (dt = %g)...\n', fIdx, numel(fileList), dt);
        v = X0;
        M_cache = zeros(5, Ntot - Ntr + 1);
        for k = 0:Ntot
            if k >= Ntr, M_cache(:, k - Ntr + 1) = v; end
            if k == Ntot, break; end
            v = kd_step_5d(v, dt, p, s);
        end
        cached_dt   = dt;
        cached_Ntot = Ntot;
    end
    
    M = M_cache;
    bad    = ~isfinite(eFull);
    conv   = ~bad & (eFull <= thresh);
    unconv = ~bad & ~conv;
    errLog = log10(min(max(eFull, 1e-13), 10^0));
    
    % Внутренний цикл по строкам матрицы axesList
    for axRow = 1:size(axesList, 1)
        axesIdx = axesList(axRow, :);
        coords  = M(axesIdx, starts).';
        projStr = sprintf('%s-%s-%s', vnames{axesIdx(1)}, vnames{axesIdx(2)}, vnames{axesIdx(3)});
        
        figCounter = figCounter + 1;
        shift = (figCounter - 1) * 35;
        figTitle = sprintf('Аттрактор %d (%s): %s Kf=%.4g, Kb=%.4g, WT=%.3g', ...
            fIdx, projStr, vnames{variable}, Kf, Kb, WT);
        
        figure('Color', 'w', 'Position', [80 + shift, 100 + shift, 950, 650], 'Name', figTitle);
        hold on;
        
        if any(unconv)
            scatter3(coords(unconv,1), coords(unconv,2), coords(unconv,3), 4, errLog(unconv), 'filled');
        end
        if any(conv)
            scatter3(coords(conv,1), coords(conv,2), coords(conv,3), 10, errLog(conv), 'filled');
        end
        if any(bad)
            scatter3(coords(bad,1), coords(bad,2), coords(bad,3), 4, [0.6 0.6 0.6], 'filled');
        end
        
        colormap(turbo(256));
        cb = colorbar;
        cb.Label.String = 'log_{10} (ошибка по всем переменным)';
        if exist('clim','file'), clim([-13 0]); else, caxis([-13 0]); end
        
        xlabel(vnames{axesIdx(1)});
        ylabel(vnames{axesIdx(2)});
        zlabel(vnames{axesIdx(3)});
        
        if isfinite(offset_val)
            title(sprintf('Связь по %s (%s) K_f = %.4g, K_b = %.4g, WT = %.3g, offset = %.2g', ...
                vnames{variable}, projStr, Kf, Kb, WT, offset_val));
        else
            title(sprintf('Связь по %s (%s) K_f = %.4g, K_b = %.4g, WT = %.3g', ...
                vnames{variable}, projStr, Kf, Kb, WT));
        end
        
        grid on; box on; view(-155, 18);
    end
    
    fprintf('[%d/%d] Построены проекции для %s (точек <= %.0e: %.1f%%)\n', ...
        fIdx, numel(fileList), vnames{variable}, thresh, 100*mean(conv));
end

%% ===== Шаг КД =====
function vn = kd_step_5d(v, dt, p, s)
    h1 = dt*s; h2 = dt*(1-s);
    x = v(1); y = v(2); z = v(3); u = v(4); w = v(5);
    xs = x + h1*(p.a*(y-x) + p.b*u);
    ys = y + h1*(p.c*xs + p.d*y - xs*z + w);
    zs = z + h1*(xs*ys - p.e*z);
    us = u + h1*(-p.m*xs - p.m*ys^3);
    ws = w + h1*(-p.n*ys*zs);
    wn = ws + h2*(-p.n*ys*zs);
    un = us + h2*(-p.m*xs - p.m*ys^3);
    zn = (zs + h2*(xs*ys)) / (1 + h2*p.e);
    yn = (ys + h2*(p.c*xs - xs*zn + wn)) / (1 - h2*p.d);
    xn = (xs + h2*(p.a*yn + p.b*un)) / (1 + h2*p.a);
    vn = [xn; yn; zn; un; wn];
end
