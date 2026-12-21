
function return_sync_fast_noise()

clc;
clear;
close all;

%% =========================================================
% 1. ПАРАМЕТРЫ СИСТЕМЫ
% ==========================================================

p = struct('a',1,'b',7,'c',9,'d',2,'e',6,'m',3,'n',7);

s  = 0.5;
X0 = [0.1; 0.1; 0.1; 0.1; 0.1];

dt = 0.0001;

% Координата синхронизации:
% 1=x, 2=y, 3=z, 4=u, 5=v

variable = 2;

vnames = {'x','y','z','u','v'};

%% =========================================================
% 2. ПАРАМЕТРЫ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ
% ==========================================================

t_trans = 1240;
T_attr  = 10;

% Ранее найденные параметры синхронизации
Kf = 0.3;
Kb = 12.5;
WT = 0.5;

offset = 1.0;

maxIter = 500;
tol = 1e-10;

%% =========================================================
% 3. ПАРАМЕТРЫ AWGN
% ==========================================================

% Уровень шума в дБ
SNR_dB = 100;

% Начальное состояние генератора шума
noise_seed = 12345;

% true = воспроизводимая реализация шума
rng(noise_seed,'twister');

%% =========================================================
% 4. ДОПОЛНИТЕЛЬНЫЕ НАСТРОЙКИ
% ==========================================================

axesList = [
    1 2 3
    1 2 4
    1 2 5
    3 2 4
    3 2 5
    2 4 5
    5 3 4
];

stride = round(0.001/dt);

useParallel = true;
useMasterCache = false;
sortByError = false;

q = [p.a p.b p.c p.d p.e p.m p.n];

if variable < 1 || variable > 5 || variable ~= round(variable)
    error('Номер переменной должен быть от 1 до 5.');
end

if WT <= 0 || Kf < 0 || Kb < 0
    error('Некорректные параметры синхронизации.');
end

%% =========================================================
% 5. ПАПКИ РЕЗУЛЬТАТОВ
% ==========================================================

cacheDir = fullfile(pwd,'cache');

if ~exist(cacheDir,'dir')
    mkdir(cacheDir);
end

runFolderName = sprintf( ...
    '%s_Kf%g_Kb%g_WT%g_off%g_SNR%gdB', ...
    vnames{variable},Kf,Kb,WT,offset,SNR_dB);

outDir = fullfile(pwd,'results_noise_fast',runFolderName);

if ~exist(outDir,'dir')
    mkdir(outDir);
end

fprintf('\n============================================\n');
fprintf('ВОЗВРАТНАЯ СИНХРОНИЗАЦИЯ С AWGN\n');
fprintf('============================================\n');

fprintf('Координата: %s\n',vnames{variable});
fprintf('Kf = %.6g\n',Kf);
fprintf('Kb = %.6g\n',Kb);
fprintf('WT = %.6g\n',WT);
fprintf('offset = %.6g\n',offset);
fprintf('SNR = %.6g дБ\n',SNR_dB);
fprintf('maxIter = %d\n',maxIter);

%% =========================================================
% 6. РАСЧЁТ ВЕДУЩЕЙ СИСТЕМЫ
% ==========================================================

masterFile = fullfile(cacheDir, ...
    sprintf('master_dt%g_tr%g_T%g.mat',dt,t_trans,T_attr));

loaded = false;

if useMasterCache && exist(masterFile,'file')

    S = load(masterFile);

    if isequal(S.X0,X0) && isequal(S.p,p) && S.s == s

        M = S.M;
        loaded = true;

        fprintf('\nВедущая траектория загружена из кэша.\n');

    end
end

if ~loaded

    Ntr = round(t_trans/dt);
    Na = round(T_attr/dt);

    Ntot = Ntr + Na;

    fprintf('\nГенерация ведущей траектории...\n');
    fprintf('Количество шагов: %d\n',Ntot);

    tGen = tic;

    z5 = zeros(5,1);
    v = X0;

    M = zeros(5,Na+1);

    for k = 0:Ntot

        if k >= Ntr
            M(:,k-Ntr+1) = v;
        end

        if k == Ntot
            break;
        end

        v = kd5(v,dt,z5,v,p,s);

        if mod(k,10000) == 0

            fprintf('\rГенерация ведущей системы: %.1f %%', ...
                100*k/Ntot);

        end

    end

    assert(all(isfinite(M(:))), ...
        'Ведущая система разошлась.');

    if useMasterCache
        save(masterFile,'M','X0','p','s');
    end

    fprintf('\nВедущая траектория рассчитана за %.1f с.\n',toc(tGen));

end

fprintf('\nM(:,1) = [%s]\n',sprintf('%.6f ',M(:,1)));
fprintf('M(:,end) = [%s]\n',sprintf('%.6f ',M(:,end)));

%% =========================================================
% 7. ФОРМИРОВАНИЕ ЗАШУМЛЁННОГО НАБЛЮДЕНИЯ
% ==========================================================

% Чистый сигнал выбранной координаты
yClean = M(variable,:).';

% Мощность сигнала
Psig = mean(yClean.^2);

% СКО сигнала
signal_std = std(yClean);

% Расчёт СКО AWGN
sigma_n = sqrt(Psig/10^(SNR_dB/10));

% Генерация независимого белого гауссовского шума
noise = sigma_n*randn(size(yClean));

% Зашумлённое наблюдение
yNoisy = yClean + noise;

fprintf('\n============================================\n');
fprintf('ПАРАМЕТРЫ ЗАШУМЛЕНИЯ\n');
fprintf('============================================\n');

fprintf('SNR = %.4f дБ\n',SNR_dB);
fprintf('Мощность сигнала = %.8e\n',Psig);
fprintf('СКО сигнала = %.8e\n',signal_std);
fprintf('Расчётное СКО шума = %.8e\n',sigma_n);
fprintf('Фактическое СКО шума = %.8e\n',std(noise));

fprintf('Фактический SNR = %.4f дБ\n', ...
    10*log10(mean(yClean.^2)/mean(noise.^2)));

%% График чистого и зашумлённого наблюдения

t_obs = (0:length(yClean)-1)*dt;

fig_noise = figure('Color','w','Position',[100 100 1200 650]);

plot(t_obs,yClean,'r-','LineWidth',1.1);
hold on;

plot(t_obs,yNoisy,'Color',[0.3 0.3 0.3], ...
    'LineWidth',0.7);

xlabel('Время, с');
ylabel(vnames{variable});

title(sprintf('Зашумление координаты %s, SNR = %g дБ', ...
    vnames{variable},SNR_dB));

legend('Чистый сигнал','AWGN','Location','best');

grid on;
box on;

saveas(fig_noise,fullfile(outDir,'NOISE_SIGNAL.png'));
savefig(fig_noise,fullfile(outDir,'NOISE_SIGNAL.fig'));

%% =========================================================
% 8. ПОДГОТОВКА ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ
% ==========================================================

% Нормировка ошибок выполняется по чистой ведущей системе
sigma = std(M,0,2);

W = round(WT/dt);

nT = size(M,2);

starts = 1:stride:(nT-W-1);

nP = numel(starts);

fprintf('\n============================================\n');
fprintf('ПАРАМЕТРЫ ВОЗВРАТНОЙ СИНХРОНИЗАЦИИ\n');
fprintf('============================================\n');

fprintf('Количество точек аттрактора: %d\n',nT);
fprintf('Длина окна W: %d шагов\n',W);
fprintf('Стартовых точек: %d\n',nP);

%% =========================================================
% 9. ПАРАЛЛЕЛЬНЫЙ ПУЛ
% ==========================================================

nW = 1;
usePar = false;

if useParallel

    try

        pool = gcp;

        nW = pool.NumWorkers;
        usePar = true;

    catch

        warning('Параллельный пул недоступен. Последовательный расчёт.');

    end

end

chunk = max(500,min(4000,ceil(nP/(3*nW))));

nChunks = ceil(nP/chunk);

cIdx = arrayfun( ...
    @(cc) (cc-1)*chunk+1:min(cc*chunk,nP), ...
    1:nChunks,'UniformOutput',false);

fprintf('Рабочих процессов: %d\n',nW);
fprintf('Количество пачек: %d\n',nChunks);

%% =========================================================
% 10. ВОЗВРАТНАЯ СИНХРОНИЗАЦИЯ
% ==========================================================

fprintf('\nЗапуск синхронизации...\n');

fprintf('Координата: %s\n',vnames{variable});

fprintf('Kf = %.4g | Kb = %.4g | WT = %.4g\n',Kf,Kb,WT);

fprintf('SNR = %.4g дБ\n',SNR_dB);

progress_report(struct( ...
    'reset',true, ...
    'nChunks',nChunks, ...
    'nP',nP));

eFullC = cell(1,nChunks);
eSelC = cell(1,nChunks);

tAll = tic;

if usePar

    D = parallel.pool.DataQueue;

    afterEach(D,@progress_report);

    parfor ci = 1:nChunks

        ii = cIdx{ci};

        [ef,es,tc] = sync_chunk( ...
            M,yNoisy,starts(ii),W,dt,variable, ...
            Kf,Kb,offset,maxIter,tol,q,s,sigma,false,ci);

        eFullC{ci} = ef;
        eSelC{ci} = es;

        send(D,make_msg(ci,numel(ii),ef,es,tc,tol));

    end

else

    for ci = 1:nChunks

        ii = cIdx{ci};

        [ef,es,tc] = sync_chunk( ...
            M,yNoisy,starts(ii),W,dt,variable, ...
            Kf,Kb,offset,maxIter,tol,q,s,sigma,true,ci);

        eFullC{ci} = ef;
        eSelC{ci} = es;

        progress_report(make_msg(ci,numel(ii),ef,es,tc,tol));

    end

end

eFull = [eFullC{:}].';
eSel = [eSelC{:}].';

%% =========================================================
% 11. ИТОГОВЫЕ РЕЗУЛЬТАТЫ
% ==========================================================

bad = ~isfinite(eFull);

fprintf('\n============================================\n');
fprintf('ИТОГОВЫЕ РЕЗУЛЬТАТЫ\n');
fprintf('============================================\n');

fprintf('Координата: %s\n',vnames{variable});
fprintf('SNR = %.4f дБ\n',SNR_dB);

fprintf('Время расчёта: %.2f с\n',toc(tAll));

fprintf('Всего стартовых точек: %d\n',nP);

fprintf('\nСходимость:\n');

fprintf('Все координаты (< %.0e): %.2f %%\n', ...
    tol,100*mean(eFull < tol));

fprintf('Только выбранная координата (< %.0e): %.2f %%\n', ...
    tol,100*mean(eSel < tol));

fprintf('Расходимость: %.2f %%\n',100*mean(bad));

if any(~bad)

    fprintf('Медиана log10(ошибки всех координат): %.4f\n', ...
        median(log10(eFull(~bad))));

end

fprintf('\nСКО шума: %.8e\n',sigma_n);

%% =========================================================
% 12. СОХРАНЕНИЕ РЕЗУЛЬТАТОВ
% ==========================================================

resMatFile = fullfile(outDir, ...
    sprintf('sync_result_%s.mat',vnames{variable}));

save(resMatFile, ...
    'eFull','eSel','starts','sigma', ...
    'variable','Kf','Kb','WT','offset', ...
    'dt','tol','maxIter','SNR_dB', ...
    'sigma_n','Psig','noise_seed', ...
    'M','yClean','yNoisy','noise');

fprintf('\nРезультаты сохранены:\n%s\n',resMatFile);

%% =========================================================
% 13. ПОСТРОЕНИЕ АТТРАКТОРОВ
% ==========================================================

errLog = log10(min(max(eFull,1e-12),1e2));

if sortByError

    [~,ord] = sort(errLog,'descend');

else

    ord = (1:nP).';

end

ok = ~bad(ord);

for pIdx = 1:size(axesList,1)

    axesIdx = axesList(pIdx,:);

    coords = M(axesIdx,starts).';

    projStr = sprintf('%s-%s-%s', ...
        vnames{axesIdx(1)}, ...
        vnames{axesIdx(2)}, ...
        vnames{axesIdx(3)});

    fig = figure( ...
        'Color','w', ...
        'Position',[100 100 1000 680], ...
        'Visible','off');

    hold on;

    scatter3( ...
        coords(ord(ok),1), ...
        coords(ord(ok),2), ...
        coords(ord(ok),3), ...
        5,errLog(ord(ok)),'filled');

    if any(bad)

        scatter3( ...
            coords(bad,1), ...
            coords(bad,2), ...
            coords(bad,3), ...
            5,[0.6 0.6 0.6],'filled');

    end

    colormap(turbo(256));

    cb = colorbar;

    cb.Label.String = ...
        'log_{10} (нормированная ошибка всех координат)';

    if exist('clim','file')

        clim([-12 2]);

    else

        caxis([-12 2]);

    end

    xlabel(vnames{axesIdx(1)});
    ylabel(vnames{axesIdx(2)});
    zlabel(vnames{axesIdx(3)});

    title(sprintf( ...
        'Возвратная синхронизация по %s (%s)\nKf=%.3g, Kb=%.3g, WT=%.3g, SNR=%g дБ', ...
        vnames{variable},projStr,Kf,Kb,WT,SNR_dB));

    grid on;
    box on;

    view(-155,18);

    base_name = fullfile(outDir, ...
        sprintf('colored_attractor_%s_%s', ...
        vnames{variable},projStr));

    exportgraphics(fig,[base_name '.png'],'Resolution',300);

    savefig(fig,[base_name '.fig']);

    close(fig);

    fprintf('Сохранён аттрактор: %s\n',projStr);

end

fprintf('\n============================================\n');
fprintf('РАСЧЁТ ЗАВЕРШЁН\n');
fprintf('Результаты находятся в:\n%s\n',outDir);
fprintf('============================================\n');

end


%% =========================================================
% 14. ФУНКЦИЯ ОБРАБОТКИ ПАЧКИ СТАРТОВЫХ ТОЧЕК
% ==========================================================

function [eFull,eSel,tc] = sync_chunk( ...
    M,yNoisy,idx,W,dt,iv,Kf,Kb,offset, ...
    maxIter,tol,q,s,sigma,verbose,cid)

tcs = tic;

nB = numel(idx);

% Чистые начальные состояния ведущей системы
Xtrue = M(:,idx);

% Начальное состояние ведомой системы
cur = Xtrue + offset;

% Нормированные ошибки
eFull = nan(1,nB);

lastPrint = 0;

for it = 1:maxIter

    x = cur(1,:);
    y = cur(2,:);
    z = cur(3,:);
    u = cur(4,:);
    w = cur(5,:);

    %% ПРЯМОЙ ПРОХОД

    for k = 1:W

        % Используется ЗАШУМЛЁННОЕ наблюдение
        obs = yNoisy(idx+(k-1)).';

        [x,y,z,u,w] = kd_nudge( ...
            x,y,z,u,w,dt,iv,Kf,obs,q,s);

    end

    %% ОБРАТНЫЙ ПРОХОД

    for k = W:-1:1

        % Используется то же зашумлённое наблюдение
        obs = yNoisy(idx+k).';

        [x,y,z,u,w] = kd_nudge( ...
            x,y,z,u,w,-dt,iv,-Kb,obs,q,s);

    end

    B = [x;y;z;u;w];

    bad = any(~isfinite(B),1) | ...
        max(abs(B),[],1)>1e8;

    B(:,bad) = NaN;

    cur = B;

    % Сравнение с ЧИСТОЙ ведущей системой
    eFull = max(abs(B-Xtrue)./sigma,[],1);

    if verbose && toc(tcs)-lastPrint >= 5

        lastPrint = toc(tcs);

        fprintf(['[пачка %d] итерация %d/%d | ' ...
            'сошлось %d/%d | срывов %d | %.0f с\n'], ...
            cid,it,maxIter,sum(eFull<tol), ...
            nB,sum(isnan(eFull)),lastPrint);

    end

end

% Ошибка выбранной координаты относительно чистого сигнала
eSel = abs(cur(iv,:)-Xtrue(iv,:))./sigma(iv);

tc = toc(tcs);

end


%% =========================================================
% 15. ЧИСЛЕННЫЙ ШАГ ВЕДОМОЙ СИСТЕМЫ
% ==========================================================

function [xn,yn,zn,un,wn] = kd_nudge( ...
    x,y,z,u,w,dt,iv,g,obs,q,s)

a=q(1);
b=q(2);
c=q(3);
d=q(4);
e=q(5);
m=q(6);
n=q(7);

h1 = dt*s;
h2 = dt*(1-s);

switch iv

    case 1
        xo=x;

    case 2
        xo=y;

    case 3
        xo=z;

    case 4
        xo=u;

    otherwise
        xo=w;

end

nud = g.*(obs-xo);

%% Первый подшаг

xs = x+h1*(a*(y-x)+b*u);

if iv==1
    xs=xs+h1*nud;
end

ys = y+h1*(c*xs+d*y-xs.*z+w);

if iv==2
    ys=ys+h1*nud;
end

zs = z+h1*(xs.*ys-e*z);

if iv==3
    zs=zs+h1*nud;
end

q3 = ys.*ys.*ys;

us = u+h1*(-m*xs-m*q3);

if iv==4
    us=us+h1*nud;
end

pyz = n*ys.*zs;

ws = w-h1*pyz;

if iv==5
    ws=ws+h1*nud;
end

%% Второй подшаг

wn = ws-h2*pyz;

if iv==5
    wn=wn+h2*nud;
end

un = us+h2*(-m*xs-m*q3);

if iv==4
    un=un+h2*nud;
end

zn = zs+h2*(xs.*ys);

if iv==3
    zn=zn+h2*nud;
end

zn = zn/(1+h2*e);

yn = ys+h2*(c*xs-xs.*zn+wn);

if iv==2
    yn=yn+h2*nud;
end

yn = yn/(1-h2*d);

xn = xs+h2*(a*yn+b*un);

if iv==1
    xn=xn+h2*nud;
end

xn = xn/(1+h2*a);

end


%% =========================================================
% 16. ШАГ ВЕДУЩЕЙ СИСТЕМЫ
% ==========================================================

function vn = kd5(v,dt,K,M,p,s)

err = M-v;

h1 = dt*s;
h2 = dt*(1-s);

x=v(1,:);
y=v(2,:);
z=v(3,:);
u=v(4,:);
w=v(5,:);

xs = x+h1*(p.a*(y-x)+p.b*u+K(1)*err(1,:));

ys = y+h1*(p.c*xs+p.d*y-xs.*z+w+K(2)*err(2,:));

zs = z+h1*(xs.*ys-p.e*z+K(3)*err(3,:));

us = u+h1*(-p.m*xs-p.m*ys.^3+K(4)*err(4,:));

ws = w+h1*(-p.n*ys.*zs+K(5)*err(5,:));

wn = ws+h2*(-p.n*ys.*zs+K(5)*err(5,:));

un = us+h2*(-p.m*xs-p.m*ys.^3+K(4)*err(4,:));

zn = (zs+h2*(xs.*ys+K(3)*err(3,:)))/(1+h2*p.e);

yn = (ys+h2*(p.c*xs-xs.*zn+wn+K(2)*err(2,:)))/(1-h2*p.d);

xn = (xs+h2*(p.a*yn+p.b*un+K(1)*err(1,:)))/(1+h2*p.a);

vn = [xn;yn;zn;un;wn];

end


%% =========================================================
% 17. СООБЩЕНИЯ О ПРОГРЕССЕ
% ==========================================================

function msg = make_msg(ci,nB,ef,es,tc,tol)

msg = struct( ...
    'id',ci, ...
    'nB',nB, ...
    'nOk',sum(ef<tol), ...
    'nOkSel',sum(es<tol), ...
    'nBad',sum(~isfinite(ef)), ...
    'tc',tc);

end


function progress_report(msg)

persistent nCh nPt done okA okS nBad nDone t0

if isfield(msg,'reset')

    nCh=msg.nChunks;
    nPt=msg.nP;

    done=0;
    okA=0;
    okS=0;
    nBad=0;
    nDone=0;

    t0=tic;

    fprintf('\n');
    fprintf('--------------------------------------------------------------\n');

    fprintf(['Готово | Пачка | Точки | Прошло | Осталось | ' ...
        'Сошлось | Выбранная | Срывы\n']);

    fprintf('--------------------------------------------------------------\n');

    return;

end

nDone=nDone+1;
done=done+msg.nB;

okA=okA+msg.nOk;
okS=okS+msg.nOkSel;
nBad=nBad+msg.nBad;

el=toc(t0);

eta=el/done*(nPt-done);

fprintf(['%2d/%-3d | #%-3d | %5d/%-5d | %5.0f с | ' ...
    '%6.0f с | %6.1f%% | %6.1f%% | %4.1f%%\n'], ...
    nDone,nCh,msg.id,done,nPt,el,eta, ...
    100*okA/done,100*okS/done,100*nBad/done);

end
