function colored_attractor_sparse_fast()
clc; close all;

%% 1. Параметры
p = struct('a',1,'b',7,'c',9,'d',2,'e',6,'m',3,'n',7);
s  = 0.5;
X0 = [0.1; 0.1; 0.1; 0.1; 0.1];
dt = 0.0001;            % Шаг интегрирования
variable = 3;           % 1=x, 2=y, 3=z, 4=u, 5=v

t_trans = 1200;         % Переходный процесс
T_attr  = 10;           % Длина записи аттрактора
Kf = 2;  Kb = 36;  WT = 1;

q_sparse = 5;           % Разрежение (1 = все; 2,5,10 = каждый q-й отсчёт)

offset  = 1;
maxIter = 1000;
axesList = [2 3 5; 1 2 3; 3 2 4];   % Проекции
stride  = round(0.001/dt);

tol     = 1e-12;
vnames  = {'x','y','z','u','v'};
useParallel    = true;
useMasterCache = false;
sortByError    = false;

q_params = [p.a p.b p.c p.d p.e p.m p.n];

%% Настройка папок сохранения
cacheDir = fullfile(pwd, 'cache');
if ~exist(cacheDir, 'dir'), mkdir(cacheDir); end

runFolderName = sprintf('%s_q%d_Kf%g_Kb%g_WT%g_off%g', ...
    vnames{variable}, q_sparse, Kf, Kb, WT, offset);
outDir = fullfile(pwd, 'results', runFolderName);
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% 2. Ведущая система
masterFile = fullfile(cacheDir, sprintf('master_dt%g_tr%g_T%g.mat', dt, t_trans, T_attr + WT));

loaded = false;
if useMasterCache && exist(masterFile,'file')
    S = load(masterFile);
    if isequal(S.X0,X0) && isequal(S.p,p) && S.s==s
        M = S.M; loaded = true;
        fprintf('1/2. Ведущая траектория загружена из %s\n', masterFile);
    end
end
if ~loaded
    Ntr = round(t_trans/dt);  Na = round((T_attr + WT)/dt);  Ntot = Ntr + Na;
    fprintf('1/2. Генерация ведущей траектории (N = %d шагов, dt = %.5f)...\n', Ntot, dt);
    tGen = tic;  lastPrint = 0;
    z5 = zeros(5,1);
    v  = X0;
    M  = zeros(5, Na+1);
    for k = 0:Ntot
        if k >= Ntr, M(:, k-Ntr+1) = v; end
        if k == Ntot, break; end
        v = kd5(v, dt, z5, v, p, s);
        if mod(k, 50000) == 0
            nowT = toc(tGen);
            if nowT - lastPrint >= 3
                lastPrint = nowT;
                fprintf('     Генерация: %5.1f%% | Прошло: %.1f с | Осталось: ~%.0f с\n', ...
                    100*k/Ntot, nowT, nowT/max(k,1)*(Ntot-k));
            end
        end
    end
    assert(all(isfinite(M(:))), 'Ведущая система разошлась');
    if useMasterCache, save(masterFile, 'M','X0','p','s'); end
    fprintf('     Готово за %.1f с\n', toc(tGen));
end

sigma  = std(M, 0, 2);
W      = round(WT/dt);
nT     = size(M, 2);
starts = 1:stride:(nT - W - 1);
nP     = numel(starts);

obsMask = mod((0:W)', q_sparse) == 0;
obsPct  = 100 * nnz(obsMask) / numel(obsMask);

%% 3. Пул и разбиение на пачки
nW = 1; usePar = false;
if useParallel
    try
        pool = gcp;  nW = pool.NumWorkers;  usePar = true;
    catch
        warning('Parallel Computing Toolbox/пул недоступен — считаю последовательно.');
    end
end
chunk   = max(500, min(3000, ceil(nP/(3*nW))));
nChunks = ceil(nP/chunk);
cIdx    = arrayfun(@(cc) (cc-1)*chunk+1 : min(cc*chunk, nP), 1:nChunks, 'UniformOutput', false);

fprintf('     Разрежение: q = %d (доступно %.1f%% отсчётов: %d из %d)\n', ...
    q_sparse, obsPct, nnz(obsMask), W+1);
fprintf('     Точек аттрактора: %d | стартовых nP = %d | пачек: %d по ~%d | воркеров: %d\n\n', ...
    nT, nP, nChunks, chunk, nW);

%% 4. Возвратная синхронизация
fprintf('2/2. Синхронизация по %s (q=%d, Kf=%.3g, Kb=%.3g, WT=%.3g, offset=%.3g, maxIter=%d, tol=%.0e)...\n', ...
    vnames{variable}, q_sparse, Kf, Kb, WT, offset, maxIter, tol);
progress_report(struct('reset',true,'nChunks',nChunks,'nP',nP));

eFullC = cell(1,nChunks);  eSelC = cell(1,nChunks);
tAll = tic;

if usePar
    D = parallel.pool.DataQueue;
    afterEach(D, @progress_report);
    parfor ci = 1:nChunks
        ii = cIdx{ci};
        [ef, es, tc] = sync_chunk_sparse(M, starts(ii), W, dt, variable, Kf, Kb, offset, ...
            maxIter, tol, q_params, s, sigma, obsMask, false, ci);
        eFullC{ci} = ef;  eSelC{ci} = es;
        send(D, make_msg(ci, numel(ii), ef, es, tc, tol));
    end
else
    for ci = 1:nChunks
        ii = cIdx{ci};
        [ef, es, tc] = sync_chunk_sparse(M, starts(ii), W, dt, variable, Kf, Kb, offset, ...
            maxIter, tol, q_params, s, sigma, obsMask, true, ci);
        eFullC{ci} = ef;  eSelC{ci} = es;
        progress_report(make_msg(ci, numel(ii), ef, es, tc, tol));
    end
end
eFull = [eFullC{:}].';
eSel  = [eSelC{:}].';

%% 5. Итог и сохранение числовых данных
bad = ~isfinite(eFull);
fprintf('\nИТОГ (за %.1f с, точек: %d, q = %d):\n', toc(tAll), nP, q_sparse);
fprintf('  • Сошлось по всем переменным (< %.0e): %.1f%%\n', tol, 100*mean(eFull < tol));
fprintf('  • Сошлась только %s (< %.0e): %.1f%%\n', vnames{variable}, tol, 100*mean(eSel < tol));
fprintf('  • Разошлось: %.1f%% | Медиана log10(ошибки): %.2f\n', ...
    100*mean(bad), median(log10(eFull(~bad)), 'omitnan'));

resMatFile = fullfile(outDir, sprintf('sync_result_%s_q%d.mat', vnames{variable}, q_sparse));
save(resMatFile, 'eFull','eSel','starts','sigma', ...
     'variable','q_sparse','Kf','Kb','WT','offset','dt','tol','maxIter');

%% 6. Графики по всем проекциям
errLog = log10(min(max(eFull,1e-13),10^2));
if sortByError
    [~, ord] = sort(errLog, 'descend');
else
    ord = (1:nP).';
end
ok = ~bad(ord);

for pIdx = 1:size(axesList, 1)
    axesIdx = axesList(pIdx, :);
    coords  = M(axesIdx, starts).';
    projStr = sprintf('%s-%s-%s', vnames{axesIdx(1)}, vnames{axesIdx(2)}, vnames{axesIdx(3)});

    fig = figure('Color','w','Position',[100 100 1000 680]); hold on;
    scatter3(coords(ord(ok),1), coords(ord(ok),2), coords(ord(ok),3), 8, errLog(ord(ok)), 'filled');
    if any(bad)
        scatter3(coords(bad,1), coords(bad,2), coords(bad,3), 30, [0.6 0.6 0.6], 'filled');
    end
    colormap(turbo(256)); cb = colorbar; cb.Label.String = 'log_{10} (ошибка по всем переменным)';
    if exist('clim','file'), clim([-13 2]); else, caxis([-13 2]); end

    xlabel(vnames{axesIdx(1)}); ylabel(vnames{axesIdx(2)}); zlabel(vnames{axesIdx(3)});
    title(sprintf('Разрежение q=%d (%.0f%%) | Связь по %s (%s): Kf=%.3g, Kb=%.3g, WT=%.3g', ...
        q_sparse, obsPct, vnames{variable}, projStr, Kf, Kb, WT));
    grid on; box on; view(-155,18);

    base_name = fullfile(outDir, sprintf('colored_attractor_%s_q%d_%s', vnames{variable}, q_sparse, projStr));
    exportgraphics(fig, [base_name '.png'], 'Resolution', 300);
    set(fig, 'Visible', 'on');
    savefig(fig, [base_name '.fig']);
    fprintf('График сохранен: %s.png и .fig\n', base_name);
end
end

%% ===================== ЛОКАЛЬНЫЕ ФУНКЦИИ =====================

function [eFull, eSel, tc] = sync_chunk_sparse(M, idx, W, dt, iv, Kf, Kb, offset, ...
        maxIter, tol, q, s, sigma, obsMask, verbose, cid)
    tcs   = tic;
    nB    = numel(idx);
    Xtrue = M(:, idx);
    cur   = Xtrue + offset;
    Mi    = M(iv, :);

    eFull = inf(1, nB);
    act   = 1:nB;
    lastPrint = 0;

    for it = 1:maxIter
        if isempty(act), break; end

        cur_a = cur(:, act);
        idx_a = idx(act);

        x = cur_a(1,:); y = cur_a(2,:); z = cur_a(3,:); u = cur_a(4,:); w = cur_a(5,:);

        % 1. Прямой проход (+dt)
        for k = 1:W
            if obsMask(k)
                [x,y,z,u,w] = kd_nudge(x,y,z,u,w, dt, iv, Kf, Mi(idx_a + (k-1)), q, s);
            else
                [x,y,z,u,w] = kd_free_vec(x,y,z,u,w, dt, q, s);
            end
        end

        % 2. Обратный проход (-dt, -Kb)
        for k = W:-1:1
            if obsMask(k+1)
                [x,y,z,u,w] = kd_nudge(x,y,z,u,w, -dt, iv, -Kb, Mi(idx_a + k), q, s);
            else
                [x,y,z,u,w] = kd_free_vec(x,y,z,u,w, -dt, q, s);
            end
        end

        B = [x; y; z; u; w];
        bad_sub = any(~isfinite(B),1) | max(abs(B),[],1) > 1e8;
        B(:,bad_sub) = NaN;

        cur(:, act) = B;
        ef_sub = max(abs(B - Xtrue(:, act)) ./ sigma, [], 1);
        eFull(act) = ef_sub;

        act = act((ef_sub >= tol) & ~bad_sub);

        if verbose && toc(tcs) - lastPrint >= 5
            lastPrint = toc(tcs);
            fprintf('   [пачка %d] итер %3d/%d | активно %d/%d | сошлось %d/%d | %.0f с\n', ...
                cid, it, maxIter, numel(act), nB, sum(eFull < tol), nB, lastPrint);
        end
    end
    eSel = abs(cur(iv,:) - Xtrue(iv,:)) ./ sigma(iv);
    tc = toc(tcs);
end

function [xn,yn,zn,un,wn] = kd_nudge(x,y,z,u,w, dt, iv, g, obs, q, s)
    a=q(1); b=q(2); c=q(3); d=q(4); e=q(5); m=q(6); n=q(7);
    h1 = dt*s;  h2 = dt*(1-s);
    switch iv
        case 1, xo = x;  case 2, xo = y;  case 3, xo = z;  case 4, xo = u;  otherwise, xo = w;
    end
    nud = g*(obs - xo);

    xs = x + h1*(a*(y-x) + b*u);                      if iv==1, xs = xs + h1*nud; end
    ys = y + h1*(c*xs + d*y - xs.*z + w);             if iv==2, ys = ys + h1*nud; end
    zs = z + h1*(xs.*ys - e*z);                       if iv==3, zs = zs + h1*nud; end
    q3 = ys.*ys.*ys;
    us = u + h1*(-m*xs - m*q3);                       if iv==4, us = us + h1*nud; end
    pyz = n*ys.*zs;
    ws = w - h1*pyz;                                  if iv==5, ws = ws + h1*nud; end

    wn = ws - h2*pyz;                                 if iv==5, wn = wn + h2*nud; end
    un = us + h2*(-m*xs - m*q3);                      if iv==4, un = un + h2*nud; end
    zn = zs + h2*(xs.*ys);                            if iv==3, zn = zn + h2*nud; end
    zn = zn ./ (1 + h2*e);
    yn = ys + h2*(c*xs - xs.*zn + wn);                if iv==2, yn = yn + h2*nud; end
    yn = yn ./ (1 - h2*d);
    xn = xs + h2*(a*yn + b*un);                       if iv==1, xn = xn + h2*nud; end
    xn = xn ./ (1 + h2*a);
end

function [xn,yn,zn,un,wn] = kd_free_vec(x,y,z,u,w, dt, q, s)
    a=q(1); b=q(2); c=q(3); d=q(4); e=q(5); m=q(6); n=q(7);
    h1 = dt*s;  h2 = dt*(1-s);

    xs = x + h1*(a*(y-x) + b*u);
    ys = y + h1*(c*xs + d*y - xs.*z + w);
    zs = z + h1*(xs.*ys - e*z);
    q3 = ys.*ys.*ys;
    us = u + h1*(-m*xs - m*q3);
    pyz = n*ys.*zs;
    ws = w - h1*pyz;

    wn = ws - h2*pyz;
    un = us + h2*(-m*xs - m*q3);
    zn = (zs + h2*(xs.*ys)) ./ (1 + h2*e);
    yn = (ys + h2*(c*xs - xs.*zn + wn)) ./ (1 - h2*d);
    xn = (xs + h2*(a*yn + b*un)) ./ (1 + h2*a);
end

function vn = kd5(v, dt, K, M, p, s)
    err = M - v;
    h1 = dt*s;  h2 = dt*(1-s);
    x = v(1,:); y = v(2,:); z = v(3,:); u = v(4,:); w = v(5,:);

    xs = x + h1*(p.a*(y-x) + p.b*u + K(1)*err(1,:));
    ys = y + h1*(p.c*xs + p.d*y - xs.*z + w + K(2)*err(2,:));
    zs = z + h1*(xs.*ys - p.e*z + K(3)*err(3,:));
    us = u + h1*(-p.m*xs - p.m*ys.^3 + K(4)*err(4,:));
    ws = w + h1*(-p.n*ys.*zs + K(5)*err(5,:));

    wn = ws + h2*(-p.n*ys.*zs + K(5)*err(5,:));
    un = us + h2*(-p.m*xs - p.m*ys.^3 + K(4)*err(4,:));
    zn = (zs + h2*(xs.*ys + K(3)*err(3,:))) ./ (1 + h2*p.e);
    yn = (ys + h2*(p.c*xs - xs.*zn + wn + K(2)*err(2,:))) ./ (1 - h2*p.d);
    xn = (xs + h2*(p.a*yn + p.b*un + K(1)*err(1,:))) ./ (1 + h2*p.a);

    vn = [xn; yn; zn; un; wn];
end

function msg = make_msg(ci, nB, ef, es, tc, tol)
    msg = struct('id',ci,'nB',nB,'nOk',sum(ef < tol),'nOkSel',sum(es < tol), ...
        'nBad',sum(~isfinite(ef)),'tc',tc);
end

function progress_report(msg)
    persistent nCh nPt done okA okS nBad nDone t0
    if isfield(msg,'reset')
        nCh = msg.nChunks;  nPt = msg.nP;
        done = 0; okA = 0; okS = 0; nBad = 0; nDone = 0; t0 = tic;
        fprintf('----------------------------------------------------------------------------------------------\n');
        fprintf(' Готово | Пачка | Точки готово | Прошло | Осталось | Сошлось(все) | Только var | Срывы | Время пачки\n');
        fprintf('----------------------------------------------------------------------------------------------\n');
        return;
    end
    nDone = nDone + 1;  done = done + msg.nB;
    okA = okA + msg.nOk;  okS = okS + msg.nOkSel;  nBad = nBad + msg.nBad;
    el = toc(t0);  eta = el/done*(nPt - done);
    fprintf(' %2d/%-3d | #%-3d  | %5d/%-5d | %5.0f с | %6.0f с |   %6.1f%%    |  %6.1f%%   | %4.1f%% | %6.0f с\n', ...
        nDone, nCh, msg.id, done, nPt, el, eta, 100*okA/done, 100*okS/done, 100*nBad/done, msg.tc);
end