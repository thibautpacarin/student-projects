%%  Proyecto : Fusion de dos cuartos de disco de hielo bajo el sol en 2D

clear; clc; close all;

p = parametros();
G = malla(p);
[F, S] = inicializacion(p, G);

t = 0; n = 0;
hist = struct('t', [], 'Ahielo', [], 'Acond', []);

% instantes guardados para los graficos de temperatura y velocidad
nCapt = 6;
tCapt = linspace(0, p.tFin, nCapt);     % 6 instantes equidistantes
capt  = struct('t', {}, 'T', {}, 'u', {}, 'v', {}, 'C', {}, 'F', {});
capt(1) = captura(S, F, 0);  kc = 2;

% parametros para animacion de interfaces
figAnim = figure('Position', [80 80 650 650]);
dtAnim = p.tFin/p.nImagenes;            % tiempo simulado entre dos imagenes
tAnim  = 0;
vw = VideoWriter('fusion_hielo_interfaces.mp4', 'MPEG-4');
vw.FrameRate = p.fps;
open(vw);

% bucle principal
while t < p.tFin && any([F.activo])

    % 0) paso de tiempo
    dt = paso_de_tiempo(p, G, S, F);

    % 1) frente -> malla : fraccion de hielo y propiedades 
    S.s = fraccion_hielo(F, G, p);              
    S.C = max(S.C, S.s);                        % coherencia : C >= s
    S   = propiedades(S, p);

    % 2) termica 
    [S.T, S.Qf] = termica(S, G, p, dt);
    if any(~isfinite(S.T(:))), fprintf('T no finita : paso %d, t = %.4f s\n', n, t); break, end

    % 3) cambio de fase : desplazamiento del frente (Stefan) 
    F = avanzar_frente_hielo(F, S, G, p, dt);   % balance de energía en el frente
    F = reestructurar_frente(F, G);             % agregar/eliminar puntos, Legendre
    if any(~isfinite(vertcat(F.x))), fprintf('Frente no finito : paso %d, t = %.4f s\n', n, t); break, end

    % 4) flujo : predictor / presion / correccion
    [S.u, S.v, S.P] = navier_stokes(S, G, p, dt);
    if any(~isfinite([S.u(:); S.v(:)])), fprintf('Velocidad no finita : paso %d, t = %.4f s, dt = %.2e\n', n, t, dt); break, end

    % 5) transporte de la interfaz agua/aire 
    S.C = adveccion_vof(S, G, dt, n);
    if any(~isfinite(S.C(:))), fprintf('C no finito : paso %d, t = %.4f s\n', n, t); break, end

    % 6) diagnósticos / salidas
    t = t + dt;  n = n + 1;
    hist.t(end+1)      = t;
    hist.Ahielo(end+1) = sum(S.s(:))*G.h^2;     % area de hielo  [m^2 por m]
    hist.Acond(end+1)  = sum(S.C(:))*G.h^2;     % hielo + agua (debe ser constante)
    if kc <= nCapt && t >= tCapt(kc)
        capt(kc) = captura(S, F, t);  kc = kc + 1;
    end
    if t >= tAnim || ~any([F.activo])
        graficar_interfaces(S, F, G, p, t);
        writeVideo(vw, getframe(figAnim));      % agrega la imagen actual al video
        tAnim = tAnim + dtAnim;
    end
end
if kc <= nCapt, capt(kc) = captura(S, F, t); end   % ultimo instante 
graficar_interfaces(S, F, G, p, t);             % imagen final
writeVideo(vw, getframe(figAnim));
close(vw);
fprintf('Animacion guardada : fusion_hielo_interfaces.mp4 (%d imagenes)\n', vw.FrameCount);

% graficos finales
graficar_temperatura(capt, G);
graficar_velocidad(capt, G);

%% =====================================================================
%                            F U N C I O N E S
% ======================================================================

%% Parametros del problema
function p = parametros()
    % dominio
    p.Lx = 0.04;  p.Ly = 0.04;          % [m]
    p.Nx = 80;    p.Ny = 80;            % celdas (h = 1 mm)
    p.R  = 0.02;                        % radio de los cuartos de disco [m]
    % propiedades  [hielo  agua  aire]
    p.rho = [917    1000    1.2  ];
    p.mu  = [1.0e-3 1.0e-3  1.8e-5];    % mu del hielo no se usa
    p.k   = [2.2    0.6     0.026];
    p.cp  = [2100   4180    1005 ];
    p.Lf    = 334e3;                    % calor latente [J/kg]
    p.Tm    = 273.15;                   % temperatura de fusion [K]
    p.Taire = 293.15;                   % T°C del aire puesto en el borde superior [K]
    p.sigma = 0.072;                    % tension agua/aire [N/m]
    p.g     = 9.81;                     % constante de gravidad
    % sol
    p.qsol = 1000;                      % [W/m^2]
    p.aabs = 0.6;                         % coeficiente de absorcion
    p.acel = 200;                        % factor arbitrario para que sea mas rapido
    % numérico
    p.CFL   = 0.25;                     % max del numero de Courant para estabilidad
    p.tFin  = 10;                        % [s] tiempo de la simulacion
    p.ns    = 6;                        % submuestreo para la fraccion de hielo (vamos a tener 36 puntos en cada celda)
    p.nImagenes = 200;                  % numero de imagenes de la animacion
    p.fps       = 20;                   % imagenes por segundo del video
end

%% Malla 
function G = malla(p)
    G.Nx = p.Nx;  
    G.Ny = p.Ny;
    G.h  = p.Lx/p.Nx;                   % celdas cuadradas
    G.xc = ((1:G.Nx) - 0.5)*G.h;        % centros de las celdas
    G.yc = ((1:G.Ny) - 0.5)*G.h;
end

%% Inicializacion 
% el hielo queda a la derecha del recorrido => normal saliente
% (hielo -> líquido/aire) n = (-t_y, t_x).
function [F, S] = inicializacion(p, G)
    np = ceil((pi/2*p.R)/(G.h/3)) + 1;  % ~3 puntos por celda

    th = linspace(pi/2, 0, np)';        % cuarto izquierdo, centro (0,0)
    F(1).x = p.R*cos(th);   F(1).y = p.R*sin(th);
    F(1).esquina = [0 0];
    F(1).pared1  = [1 0];   % 1er punto sobre x = 0
    F(1).pared2  = [2 0];   % ultimo punto sobre y = 0

    th = linspace(pi, pi/2, np)';       % cuarto derecho, centro (Lx,0)
    F(2).x = p.Lx + p.R*cos(th);   F(2).y = p.R*sin(th);
    F(2).esquina = [p.Lx 0];
    F(2).pared1  = [2 0];   % 1er punto sobre y = 0
    F(2).pared2  = [1 p.Lx];% ultimo punto sobre x = Lx

    for f = 1:2, F(f).activo = true;  F(f).Vm = 0; end

    S.s = fraccion_hielo(F, G, p);
    S.C = S.s;                          % sin agua al inicio
    S.T = p.Taire - S.s*(p.Taire - p.Tm);
    S.u = zeros(G.Ny, G.Nx+1);
    S.v = zeros(G.Ny+1, G.Nx);
    S.P = zeros(G.Ny, G.Nx);
    S   = propiedades(S, p);
end

%% Paso de tiempo
function dt = paso_de_tiempo(p, G, S, F)
    h    = G.h;
    umax = max([abs(S.u(:)); abs(S.v(:)); 1e-6]);
    nu   = max(p.mu(2:3)./p.rho(2:3));
    alf  = max(p.k./(p.rho.*p.cp));
    Vm   = max([1e-12, F.Vm]);
    dt = min([ p.CFL*h/umax, ...                                   % adveccion
               0.2*h^2/nu, ...                                     % viscosidad
               0.2*h^2/alf, ...                                    % difusion térmica
               0.5*sqrt((p.rho(2)+p.rho(3))*h^3/(4*pi*p.sigma)), ...% capilar
               0.2*h/Vm ]);                                        % frente (< 1 celda)
end

%% Propiedades (promedios ponderados por las fracciones)
function S = propiedades(S, p)
    s = S.s;  w = max(S.C - s, 0);  a = max(1 - S.C, 0);
    S.rho   = s*p.rho(1) + w*p.rho(2) + a*p.rho(3);
    S.mu    = s*p.mu(1)  + w*p.mu(2)  + a*p.mu(3);    
    S.kc    = s*p.k(1)   + w*p.k(2)   + a*p.k(3);
    S.rhocp = s*p.rho(1)*p.cp(1) + w*p.rho(2)*p.cp(2) + a*p.rho(3)*p.cp(3);
end

%% Frente -> fraccion de hielo 
% Se hace con submuestreo de 36 puntos en cada celda 
% y funcion inpolygon de matlab
function s = fraccion_hielo(F, G, p)
    ns = p.ns;
    xs = ((1:G.Nx*ns) - 0.5)*G.h/ns;
    ys = ((1:G.Ny*ns) - 0.5)*G.h/ns;
    [XS, YS] = meshgrid(xs, ys);
    dentro = false(size(XS));
    for f = 1:numel(F)
        if ~F(f).activo, continue, end
        dentro = dentro | inpolygon(XS, YS, [F(f).x; F(f).esquina(1)], [F(f).y; F(f).esquina(2)]);
    end
    s = zeros(G.Ny, G.Nx);
    for j = 1:G.Ny
        for i = 1:G.Nx
            bloque = dentro((j-1)*ns+1 : j*ns, (i-1)*ns+1 : i*ns);   % los 36 puntos de la celda (j,i)
            s(j,i) = mean(bloque(:));                                % proporcion de "verdadero"
        end
    end
end

%% Térmica
% rho*cp*(dT/dt + div(uT)) = div(k grad T) + Q_sol
function [T, Qf] = termica(S, G, p, dt)
    h = G.h;  Nx = G.Nx;  Ny = G.Ny;  T = S.T;
    Tp = [T(:,1) T T(:,end)];                    % paredes laterales adiabaticas
    Tp = [Tp(1,:); Tp; 2*p.Taire - Tp(end,:)];   % suelo adiabatico, borde superior T = Taire

    k  = S.kc;  
    hm = @(a,b) 2*a.*b./(a+b);                   % promedio armonico en las caras
    kx = zeros(Ny, Nx+1);  kx(:,2:Nx) = hm(k(:,1:Nx-1), k(:,2:Nx));
    ky = zeros(Ny+1, Nx);  ky(2:Ny,:) = hm(k(1:Ny-1,:), k(2:Ny,:));  ky(Ny+1,:) = k(Ny,:);

    qx = -kx.*(Tp(2:Ny+1,2:Nx+2) - Tp(2:Ny+1,1:Nx+1))/h;   % flujo de calor en las caras
    qy = -ky.*(Tp(2:Ny+2,2:Nx+1) - Tp(1:Ny+1,2:Nx+1))/h;
    divq = (qx(:,2:end) - qx(:,1:end-1) + qy(2:end,:) - qy(1:end-1,:))/h;

    % adveccion conservativa, descentrada aguas arriba (upwind)
    Fx = max(S.u,0).*Tp(2:Ny+1,1:Nx+1) + min(S.u,0).*Tp(2:Ny+1,2:Nx+2);
    Fy = max(S.v,0).*Tp(1:Ny+1,2:Nx+1) + min(S.v,0).*Tp(2:Ny+2,2:Nx+1);
    adv = (Fx(:,2:end) - Fx(:,1:end-1) + Fy(2:end,:) - Fy(1:end-1,:))/h;
    adv(S.s > 0) = 0; % no adveccion en celdas con hielo

    % sol : absorbido en la primera celda condensada (C>0,5) de cada columna
    Q = zeros(Ny, Nx);
    for i = 1:Nx
        j = find(S.C(:,i) > 0.5, 1, 'last');
        if ~isempty(j)
            Q(j,i) = p.aabs*p.qsol*p.acel/h;
        end
    end

    T = T + dt*(-adv + (-divq + Q)./S.rhocp);
    hielo = S.s > 0;                                     % celdas que contienen hielo
    Qf = zeros(size(T));
    Qf(hielo) = max(T(hielo) - p.Tm, 0).*S.rhocp(hielo)/dt;   % calor recibido [W/m^3]
    T(hielo) = p.Tm;                                     % se mantiene a Tm
    T = max(T, p.Tm);                                    % para que no haya recongelacion
end

%% Condicion de Stefan y adveccion del frente
% Stefan : calor recibido por las celdas con hielo va al marcador mas cercano
function F = avanzar_frente_hielo(F, S, G, p, dt)
    act = find([F.activo]);
    X = []; Y = []; ID = []; DS = [];
    for f = act
        X  = [X; F(f).x];  Y = [Y; F(f).y];  ID = [ID; f*ones(numel(F(f).x),1)];
        L  = hypot(diff(F(f).x), diff(F(f).y));
        DS = [DS; ([L; 0] + [0; L])/2];                   % longitud asociada a cada marcador
    end
    Pk = zeros(size(X));                                  % potencia por marcador [W/m]
    [jj, ii] = find(S.Qf > 0);
    for c = 1:numel(jj)
        xc = G.xc(ii(c));  yc = G.yc(jj(c));
        % ponderacion de area (Clase 24, ec. 19) x longitud del marcador
        wk = max(0, 1 - abs(X - xc)/G.h) .* max(0, 1 - abs(Y - yc)/G.h) .* DS;
        if sum(wk) == 0                                   % ningun marcador cerca : el mas cercano
            [~, m] = min((X - xc).^2 + (Y - yc).^2);  wk(m) = 1;
        end
        Pk = Pk + S.Qf(jj(c), ii(c))*G.h^2 * wk/sum(wk);
    end
    for f = act
        P = Pk(ID == f);
        % suavizado conservativo [1/4 1/2 1/4] a lo largo del frente (evita un frente dentado)
        Ps = P/2 + [P(2:end); 0]/4 + [0; P(1:end-1)]/4;
        Ps(1) = Ps(1) + P(1)/4;   Ps(end) = Ps(end) + P(end)/4;
        x = F(f).x;  y = F(f).y;
        L  = hypot(diff(x), diff(y));
        ds = ([L; 0] + [0; L])/2;                         % longitud asociada a cada marcador
        Vm = Ps./(p.rho(1)*p.Lf*ds);
        nc = sum(Vm*dt > 0.2*G.h);
        if nc > 0, warning('%d marcadores limitados (Vm*dt > 0.2h)', nc); end
        Vm = min(Vm, 0.2*G.h/dt);      % valor max del avance se pone a 0.2h por paso
        [nx, ny] = normales(x, y);
        F(f).x = x - dt*Vm.*nx;   F(f).y = y - dt*Vm.*ny;
        F(f).Vm = max(Vm);
        F(f) = proyectar_paredes(F(f));
    end
end

function [nx, ny] = normales(x, y)
    tx = gradient(x);  ty = gradient(y);   % centrado en el interior, descentrado en los extremos
    nt = hypot(tx, ty);
    nx = -ty./nt;  ny = tx./nt;            % hielo a la derecha => normal saliente
end

function Fk = proyectar_paredes(Fk)
    % los extremos se quedan sobre su pared
    if Fk.pared1(1) == 1, Fk.x(1)   = Fk.pared1(2); else, Fk.y(1)   = Fk.pared1(2); end
    if Fk.pared2(1) == 1, Fk.x(end) = Fk.pared2(2); else, Fk.y(end) = Fk.pared2(2); end
end

%% Reestructuracion del frente
% 2 a 5 elementos por celda : se mantiene h/5 < ds < h/2
% Insercion en punto medio con Legendre cubico : x = (-x0 + 9x1 + 9x2 - x3)/16
function F = reestructurar_frente(F, G)
    dmax = G.h/2;  dmin = G.h/5;
    for f = 1:numel(F)
        if ~F(f).activo, continue, end
        x = F(f).x;  y = F(f).y;  k = 1;
        while k < numel(x)
            ds = hypot(x(k+1)-x(k), y(k+1)-y(k));
            if ds > dmax                                   % insercion
                [xm, ym] = punto_medio_legendre(x, y, k);
                x = [x(1:k); xm; x(k+1:end)];
                y = [y(1:k); ym; y(k+1:end)];
            elseif ds < dmin && numel(x) > 4               % fusion de dos puntos
                if k == 1                                  % conservar el punto de la pared
                    x(2) = []; y(2) = [];
                elseif k+1 == numel(x)
                    x(k) = []; y(k) = [];
                else
                    [xm, ym] = punto_medio_legendre(x, y, k);
                    x(k) = xm; y(k) = ym;  x(k+1) = []; y(k+1) = [];
                end
            else
                k = k + 1;
            end
        end
        F(f).x = x;  F(f).y = y;
    end
end

function [xm, ym] = punto_medio_legendre(x, y, k)
    n = numel(x);
    if k == 1 || k+1 == n                                  % extremos : lineal
        xm = (x(k)+x(k+1))/2;  ym = (y(k)+y(k+1))/2;
    else
        w  = [-1 9 9 -1]/16;  id = k-1:k+2;
        xm = w*x(id);  ym = w*y(id);
    end
end

%% Navier-Stokes con proyeccion de Chorin 
function [u, v, P] = navier_stokes(S, G, p, dt)
    h = G.h;  Nx = G.Nx;  Ny = G.Ny;  u = S.u;  v = S.v;
    [Ru, Rv] = caras(S.rho);  [Mu, Mv] = caras(S.mu);  [Su, Sv] = caras(S.s);
    [fx, fy] = tension_csf(S.C, G, p);
    fx(Su > 0) = 0;  fy(Sv > 0) = 0;   % sin tension superficial sobre el hielo

    % predictor u* (interior i = 2..Nx) 
    up = [-u(1,:); u; u(end,:)];                       % suelo : no deslizamiento ; arriba : libre
    uc = u(:,2:Nx);
    uE = u(:,3:Nx+1);  uW = u(:,1:Nx-1);
    uN = up(3:Ny+2,2:Nx);  uS = up(1:Ny,2:Nx);
    vu = 0.25*(v(1:Ny,1:Nx-1) + v(1:Ny,2:Nx) + v(2:Ny+1,1:Nx-1) + v(2:Ny+1,2:Nx));
    % adveccion descentrada aguas arriba (estable con interfaz nitida y rho_agua/rho_aire ~ 800)
    adv = max(uc,0).*(uc-uW)/h + min(uc,0).*(uE-uc)/h + max(vu,0).*(uc-uS)/h + min(vu,0).*(uN-uc)/h;
    lap = (uE + uW + uN + uS - 4*uc)/h^2;
    us = zeros(size(u));
    us(:,2:Nx) = uc + dt*(-adv + Mu(:,2:Nx)./Ru(:,2:Nx).*lap + fx(:,2:Nx)./Ru(:,2:Nx));

    % predictor v* (interior j = 2..Ny) 
    vp = [-v(:,1) v -v(:,Nx)];                         % paredes laterales : no deslizamiento
    vc = v(2:Ny,:);
    vE = vp(2:Ny,3:Nx+2);  vW = vp(2:Ny,1:Nx);
    vN = v(3:Ny+1,:);      vS = v(1:Ny-1,:);
    uv = 0.25*(u(1:Ny-1,1:Nx) + u(1:Ny-1,2:Nx+1) + u(2:Ny,1:Nx) + u(2:Ny,2:Nx+1));
    adv = max(uv,0).*(vc-vW)/h + min(uv,0).*(vE-vc)/h + max(vc,0).*(vc-vS)/h + min(vc,0).*(vN-vc)/h;
    lap = (vE + vW + vN + vS - 4*vc)/h^2;
    vs = zeros(size(v));
    vs(2:Ny,:) = vc + dt*(-adv + Mv(2:Ny,:)./Rv(2:Ny,:).*lap + fy(2:Ny,:)./Rv(2:Ny,:) - p.g);
    vs(Ny+1,:) = vs(Ny,:);                             % salida libre arriba

    us(Su > 0.5) = 0;  vs(Sv > 0.5) = 0;               % hielo inmóvil

    % presion : div((1/rho) grad P) = div(u*)/dt 
    P = presion(us, vs, Ru, Rv, G, dt, Su, Sv);

    % correccion
    u = us;  v = vs;
    u(:,2:Nx) = us(:,2:Nx) - dt./Ru(:,2:Nx).*(P(:,2:Nx) - P(:,1:Nx-1))/h;
    v(2:Ny,:) = vs(2:Ny,:) - dt./Rv(2:Ny,:).*(P(2:Ny,:) - P(1:Ny-1,:))/h;
    v(Ny+1,:) = vs(Ny+1,:) - dt./Rv(Ny+1,:).*(-2*P(Ny,:))/h;   % P = 0 en la cara superior
    u(:,[1 Nx+1]) = 0;  v(1,:) = 0;
    u(Su > 0.5) = 0;  v(Sv > 0.5) = 0;
end

function [Fu, Fv] = caras(A)
    Fu = [A(:,1), (A(:,1:end-1) + A(:,2:end))/2, A(:,end)];
    Fv = [A(1,:); (A(1:end-1,:) + A(2:end,:))/2; A(end,:)];
end

% Ecuación de Poisson para la presión: div((1/rho) grad P) = div(u*)/dt
% Se ensambla como matriz dispersa de 5 puntos y se resuelve directamente
% Las caras de hielo (s > 0.5) se tratan como paredes (coeficiente nulo)
function P = presion(us, vs, Ru, Rv, G, dt, Su, Sv)
    h = G.h;  Nx = G.Nx;  Ny = G.Ny;  N = Nx*Ny;
    b  = (us(:,2:end) - us(:,1:end-1) + vs(2:end,:) - vs(1:end-1,:))/h/dt;
    id = reshape(1:N, Ny, Nx);
    ou = double(Su <= 0.5);  ov = double(Sv <= 0.5);       % 0 = cara de hielo
    cE = zeros(Ny,Nx);  cE(:,1:Nx-1) = ou(:,2:Nx)./Ru(:,2:Nx);
    cW = zeros(Ny,Nx);  cW(:,2:Nx)   = ou(:,2:Nx)./Ru(:,2:Nx);
    cN = zeros(Ny,Nx);  cN(1:Ny-1,:) = ov(2:Ny,:)./Rv(2:Ny,:);
    cS = zeros(Ny,Nx);  cS(2:Ny,:)   = ov(2:Ny,:)./Rv(2:Ny,:);
    cT = zeros(Ny,Nx);  cT(Ny,:)     = 2*ov(Ny+1,:)./Rv(Ny+1,:);   % Dirichlet P = 0 arriba
    dA = -(cE + cW + cN + cS + cT);
    aisl = (dA == 0);  dA(aisl) = -1;  b(aisl) = 0;        % celdas rodeadas de hielo : P = 0
    iE = id(:,1:Nx-1); jE = id(:,2:Nx);   vE = cE(:,1:Nx-1);
    iW = id(:,2:Nx);   jW = id(:,1:Nx-1); vW = cW(:,2:Nx);
    iN = id(1:Ny-1,:); jN = id(2:Ny,:);   vN = cN(1:Ny-1,:);
    iS = id(2:Ny,:);   jS = id(1:Ny-1,:); vS = cS(2:Ny,:);
    A = sparse([id(:); iE(:); iW(:); iN(:); iS(:)], ...
               [id(:); jE(:); jW(:); jN(:); jS(:)], ...
               [dA(:); vE(:); vW(:); vN(:); vS(:)], N, N)/h^2;
    P = reshape(A\b(:), Ny, Nx);
end

%% Tension superficial CSF 
% f = sigma * kappa * grad C,   
% kappa = -div( grad C / |grad C| )
% normal y curvatura con C suavizado, gradiente con C sin suavizar
function [fx, fy] = tension_csf(C, G, p)
    h = G.h;
    Cp = [C(:,1) C C(:,end)];  Cp = [Cp(1,:); Cp; Cp(end,:)];
    Cs = 0.5*C + 0.125*(Cp(2:end-1,3:end) + Cp(2:end-1,1:end-2) + ...
                        Cp(3:end,2:end-1) + Cp(1:end-2,2:end-1));
    [gx, gy] = gradient(Cs, h);
    ng = sqrt(gx.^2 + gy.^2);
    nx = gx./(ng + 1e-8/h);   ny = gy./(ng + 1e-8/h);
    [dnx, ~] = gradient(nx, h);   [~, dny] = gradient(ny, h);
    kap = -(dnx + dny);
    kap(ng < 0.01/h) = 0;                       % lejos de la interfaz
    [Ku, Kv] = caras(kap);
    fx = zeros(G.Ny, G.Nx+1);  fy = zeros(G.Ny+1, G.Nx);
    fx(:,2:end-1) = p.sigma*Ku(:,2:end-1).*(C(:,2:end) - C(:,1:end-1))/h;
    fy(2:end-1,:) = p.sigma*Kv(2:end-1,:).*(C(2:end,:) - C(1:end-1,:))/h;
end

%% Adveccion VOF geometrica (PLIC) por pasos fraccionados
% Se alterna el orden x-y / y-x en cada paso. Correccion de divergencia
% Cc*dt*du/dx (Weymouth y Yue, 2010) : conserva C y lo mantiene entre 0 y 1.
function C = adveccion_vof(S, G, dt, n)
    C  = S.C;
    Cc = double(C > 0.5);                       % igual para los dos barridos
    if mod(n,2) == 0
        C = barrido_x(C, S.u, Cc, G, dt, S.s);
        C = barrido_y(C, S.v, Cc, G, dt, S.s);
    else
        C = barrido_y(C, S.v, Cc, G, dt, S.s);
        C = barrido_x(C, S.u, Cc, G, dt, S.s);
    end
    C(C < 1e-8) = 0;  C(C > 1 - 1e-8) = 1;      % limpieza de residuos numericos
    C = min(max(C, S.s), 1);                    % coherencia : C >= s
end

%% Reconstruccion PLIC (mismos pasos 1) a 3) que en la Tarea 3)
% Para cada celda mixta : normal de Youngs m = -grad C con |mx|+|my| = 1
% y recta mx*x + my*y = a en coordenadas globales.
% El fluido (C = 1) esta del lado mx*x + my*y < a.
function [MX, MY, A] = plic_rectas(C, G)
    h = G.h;  Ny = G.Ny;  Nx = G.Nx;
    % nodos fantasma : gradiente nulo en paredes y suelo, aire arriba
    Cn = zeros(Ny+2, Nx+2);
    Cn(2:Ny+1, 2:Nx+1) = C;
    Cn(2:Ny+1, 1) = C(:,1);   Cn(2:Ny+1, Nx+2) = C(:,Nx);
    Cn(1, :) = Cn(2, :);                        % suelo
    Cn(Ny+2, :) = 0;                            % aire arriba
    MX = zeros(Ny, Nx);  MY = zeros(Ny, Nx);  A = zeros(Ny, Nx);
    for j = 1:Ny
        for i = 1:Nx
            c = C(j,i);
            if c > 0 && c < 1
                % 1) normal m = -grad C con Youngs
                mx = -( [1 2 1]*Cn(j:j+2,i+2) - [1 2 1]*Cn(j:j+2,i) );
                my = -( Cn(j+2,i:i+2)*[1;2;1] - Cn(j,i:i+2)*[1;2;1] );
                s = abs(mx) + abs(my);
                if s < 1e-12, continue, end     % sin direccion : se trata como celda uniforme
                mx = mx/s;   my = my/s;         % |mx|+|my| = 1

                % 2) alpha (tomando celda de lado 1)
                Ar = min(c, 1-c);
                m1 = min(abs(mx),abs(my));   m2 = max(abs(mx),abs(my));
                if Ar < m1/(2*m2)
                    al = sqrt(2*m1*m2*Ar);
                else
                    al = m1/2 + Ar*m2;
                end
                if c > 0.5, al = 1 - al; end

                % 3) volver al origen del dominio
                al = al - abs(mx)*(mx<0) - abs(my)*(my<0);
                x0 = (i-1)*h;   y0 = (j-1)*h;
                MX(j,i) = mx;   MY(j,i) = my;
                A(j,i)  = al*h + mx*x0 + my*y0;  % mx*x + my*y = a
            end
        end
    end
end

%% Area de fluido (mx*x + my*y < a) dentro del rectangulo [x1,x1+dx] x [y1,y1+dy]
% Formula exacta de Scardovelli y Zaleski (2000)
function V = area_plic(mx, my, a, x1, y1, dx, dy)
    al = a - mx*x1 - my*y1;                     % recta en coordenadas locales del rectangulo
    if mx < 0, al = al - mx*dx;  mx = -mx; end  % simetria para tener normal positiva
    if my < 0, al = al - my*dy;  my = -my; end
    if mx < 1e-12                               % interfaz horizontal
        V = dx*min(max(al/my, 0), dy);
    elseif my < 1e-12                           % interfaz vertical
        V = dy*min(max(al/mx, 0), dx);
    else
        F = @(z) max(z,0).^2;
        V = (F(al) - F(al - mx*dx) - F(al - my*dy) + F(al - mx*dx - my*dy))/(2*mx*my);
    end
    V = min(max(V, 0), dx*dy);
end

%% Volumen de fluido de la celda donante (j,i) dentro de la banda barrida
function V = volumen_flujo(C, MX, MY, A, j, i, x1, y1, dx, dy, Vagua)
    if MX(j,i) == 0 && MY(j,i) == 0             % celda llena, vacia o sin normal
        V = C(j,i)*dx*dy;
    else
        V = area_plic(MX(j,i), MY(j,i), A(j,i), x1, y1, dx, dy);
    end
    V = min(V, Vagua(j,i));                     % solo sale agua : el hielo no se transporta
end

%% Barrido en x : flujos geometricos en las caras verticales
function C = barrido_x(C, u, Cc, G, dt, s)
    h = G.h;  Ny = G.Ny;  Nx = G.Nx;
    Vagua = max(C - s, 0)*h^2;                  % agua disponible en cada celda
    [MX, MY, A] = plic_rectas(C, G);
    Fx = zeros(Ny, Nx+1);                       % volumen que cruza cada cara (positivo hacia +x)
    for j = 1:Ny
        y0 = (j-1)*h;
        for i = 2:Nx                            % caras interiores (u = 0 en las paredes)
            uf = u(j,i);  xf = (i-1)*h;  d = abs(uf)*dt;
            if uf > 0                           % donante a la izquierda
                Fx(j,i) =  volumen_flujo(C, MX, MY, A, j, i-1, xf-d, y0, d, h, Vagua);
            elseif uf < 0                       % donante a la derecha
                Fx(j,i) = -volumen_flujo(C, MX, MY, A, j, i,   xf,   y0, d, h, Vagua);
            end
        end
    end
    C = C - (Fx(:,2:end) - Fx(:,1:end-1))/h^2 + Cc.*dt.*(u(:,2:end) - u(:,1:end-1))/h;
end

%% Barrido en y : flujos geometricos en las caras horizontales
function C = barrido_y(C, v, Cc, G, dt, s)
    h = G.h;  Ny = G.Ny;  Nx = G.Nx;
    Vagua = max(C - s, 0)*h^2;                  % agua disponible en cada celda
    [MX, MY, A] = plic_rectas(C, G);
    Fy = zeros(Ny+1, Nx);                       % volumen que cruza cada cara (positivo hacia +y)
    for i = 1:Nx
        x0 = (i-1)*h;
        for j = 2:Ny+1                          % caras interiores + cara superior (v = 0 en el suelo)
            vf = v(j,i);  yf = (j-1)*h;  d = abs(vf)*dt;
            if vf > 0                           % donante abajo (sale por arriba si j = Ny+1)
                Fy(j,i) =  volumen_flujo(C, MX, MY, A, j-1, i, x0, yf-d, h, d, Vagua);
            elseif vf < 0 && j <= Ny            % donante arriba (por el borde superior entra aire)
                Fy(j,i) = -volumen_flujo(C, MX, MY, A, j,   i, x0, yf,   h, d, Vagua);
            end
        end
    end
    C = C - (Fy(2:end,:) - Fy(1:end-1,:))/h^2 + Cc.*dt.*(v(2:end,:) - v(1:end-1,:))/h;
end

%% Herramientas de graficos

% Guarda el estado en un instante (para los graficos finales)
function c = captura(S, F, t)
    c = struct('t', t, 'T', S.T, 'u', S.u, 'v', S.v, 'C', S.C, 'F', {F});
end

% Dibuja los frentes de hielo activos
function dibujar_frentes(F, color)
    for f = 1:numel(F)
        if F(f).activo, plot(F(f).x, F(f).y, '-', 'Color', color, 'LineWidth', 1.2); end
    end
end

% Campo de temperatura en los instantes guardados
function graficar_temperatura(capt, G)
    figure('Position', [50 50 1200 720]);
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(capt)
        nexttile
        imagesc(G.xc, G.yc, capt(k).T - 273.15); axis xy equal tight; hold on
        clim([0 20]);                                           % escala fija para comparar
        contour(G.xc, G.yc, capt(k).C, [0.5 0.5], 'w', 'LineWidth', 1.2);   % superficie agua/aire
        dibujar_frentes(capt(k).F, 'c');                        % hielo
        title(sprintf('t = %.2f s', capt(k).t)); xlabel('x [m]'); ylabel('y [m]')
    end
    colormap(turbo);
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = 'T [°C]';
    title(tl, 'Campo de temperatura (blanco : superficie agua/aire, cian : hielo)')
end

% Campo de velocidad en los instantes guardados
% fondo = modulo |u|, flechas con la misma escala en todos los instantes
function graficar_velocidad(capt, G)
    Umax = eps;
    for k = 1:numel(capt)
        [uc, vc] = vel_centros(capt(k));
        Umax = max(Umax, max(hypot(uc(:), vc(:))));
    end
    sk  = 2;                                % una flecha de cada 2 celdas
    esc = 0.9*sk*G.h/Umax;                  % la flecha mas larga mide ~0.9*sk celdas
    [X, Y] = meshgrid(G.xc, G.yc);
    I = 1:sk:G.Ny;  J = 1:sk:G.Nx;

    figure('Position', [80 80 1200 720]);
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    for k = 1:numel(capt)
        [uc, vc] = vel_centros(capt(k));
        nexttile
        imagesc(G.xc, G.yc, hypot(uc, vc)*1e3); axis xy equal tight; hold on
        clim([0 Umax*1e3]);                                     % escala fija para comparar
        quiver(X(I,J), Y(I,J), esc*uc(I,J), esc*vc(I,J), 0, 'k');
        contour(G.xc, G.yc, capt(k).C, [0.5 0.5], 'w', 'LineWidth', 1.2);
        dibujar_frentes(capt(k).F, 'c');
        title(sprintf('t = %.2f s', capt(k).t)); xlabel('x [m]'); ylabel('y [m]')
    end
    colormap(parula);
    cb = colorbar;  cb.Layout.Tile = 'east';  cb.Label.String = '|u| [mm/s]';
    title(tl, 'Campo de velocidad (blanco : superficie agua/aire, cian : hielo)')
end

% Velocidades interpoladas en los centros de las celdas
function [uc, vc] = vel_centros(c)
    uc = (c.u(:,1:end-1) + c.u(:,2:end))/2;
    vc = (c.v(1:end-1,:) + c.v(2:end,:))/2;
end

% Imagen de la animacion : solo hielo, agua e interfaz agua/aire
function graficar_interfaces(S, F, G, p, t)
    clf
    w = max(S.C - S.s, 0);                                      % fraccion de agua
    imagesc(G.xc, G.yc, w); axis xy equal; hold on
    colormap([linspace(1, 0.15, 64)' linspace(1, 0.40, 64)' linspace(1, 0.85, 64)']);   % blanco -> azul
    clim([0 1]);
    [~, hc] = contour(G.xc, G.yc, S.C, [0.5 0.5], 'Color', [0 0.15 0.5], 'LineWidth', 2);
    hs = hc;  nombres = {'Superficie agua/aire'};
    for f = 1:numel(F)
        if ~F(f).activo, continue, end
        hp = patch([F(f).x; F(f).esquina(1)], [F(f).y; F(f).esquina(2)], [0.82 0.92 0.97], ...
                   'EdgeColor', [0 0.55 0.75], 'LineWidth', 1.5);
    end
    if any([F.activo]), hs = [hp hs];  nombres = [{'Hielo'} nombres]; end
    axis([0 p.Lx 0 p.Ly]); box on
    title(sprintf('t = %.2f s', t)); xlabel('x [m]'); ylabel('y [m]')
    legend(hs, nombres, 'Location', 'northoutside', 'Orientation', 'horizontal')
    drawnow
end
