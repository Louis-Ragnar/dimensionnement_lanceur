
clear;
close all;
clc;

%% CONSTANTES
mu = 3.986e14;       % Parametre gravitationnel terrestre (m3/s2)
g0 = 9.80665;        % Gravite standard (m/s2)
Rt = 6378e3;         % Rayon terrestre (m)

%% ATMOSPHERE
h = -2:2:86;         % Altitude (km)

P = [1.278E5 1.013E5 7.950E4 6.166E4 4.722E4 ...
     3.565E4 2.650E4 1.940E4 1.417E4 1.035E4 ...
     7.565E3 5.529E3 4.047E3 2.972E3 2.188E3 ...
     1.616E3 1.197E3 8.890E2 6.634E2 4.985E2 ...
     3.771E2 2.871E2 2.200E2 1.695E2 1.313E2 ...
     1.023E2 7.977E1 6.221E1 4.833E1 3.736E1 ...
     2.872E1 2.196E1 1.669E1 1.260E1 9.459E0 ...
     7.051E0 5.220E0 3.835E0 2.800E0 2.033E0 ...
     1.467E0 1.052E0 7.498E-1 5.308E-1 3.732E-1];

rho = [1.478E0 1.225E0 1.007E0 8.193E-1 6.601E-1 ...
       5.258E-1 4.135E-1 3.119E-1 2.279E-1 1.665E-1 ...
       1.216E-1 8.891E-2 6.451E-2 4.694E-2 3.426E-2 ...
       2.508E-2 1.841E-2 1.355E-2 9.887E-3 7.257E-3 ...
       5.366E-3 3.995E-3 2.995E-3 2.259E-3 1.714E-3 ...
       1.317E-3 1.027E-3 8.055E-4 6.389E-4 5.044E-4 ...
       3.962E-4 3.096E-4 2.407E-4 1.860E-4 1.429E-4 ...
       1.091E-4 8.281E-5 6.236E-5 4.637E-5 3.430E-5 ...
       2.523E-5 1.845E-5 1.341E-5 9.690E-6 6.955E-6];

%% PARAMETRES DES TROIS ETAGES

Isp = [300 400 400];             % Impulsion specifique (s)
k   = [0.1 0.15 0.2];
me  = [500e3 100e3 50e3];       % Masse ergols (kg)
a   = [15 10 10];                % Parametre du tableau
ms  = [50e3 15e3 10e3];         % Masse structure (kg)
mi  = [725e3 175e3 60e3];       % Masse initiale (kg)
mf  = [225e3 75e3 10e3];        % Masse finale (kg)
dv  = [3442 3324 7029];         % Delta-v (m/s)
T   = [10.875e6 1.750e6 600e3]; % Poussee (N)
q   = [3697 446 153];            % Debit massique (kg/s)
tc  = [135.3 224.2 326.9];     % Duree combustion (s)

Sn = [0 0 0];                    % Surface tuyere (m2)

% Parametres aerodynamiques provisoires
Sref = 50;                       % Surface de reference (m2)
Cx = 0.0;                        % Coefficient de trainee

% Angles de pilotage
theta = [0.1 50 50];             % Angles (degres)
theta_dot = [0 0.1 0.1];        % Vitesse angulaire (degres/s)

%% CONSTRUCTION DES STRUCTURES DE PARAMETRES

for i = 1:3
    p(i).mu = mu;
    p(i).g0 = g0;
    p(i).Rt = Rt;

    p(i).altitude = h;
    p(i).pression = P;
    p(i).densite = rho;

    p(i).Isv = Isp(i);
    p(i).k = k(i);
    p(i).me = me(i);
    p(i).a = a(i);
    p(i).ms = ms(i);
    p(i).mi = mi(i);
    p(i).mf = mf(i);
    p(i).dv = dv(i);
    p(i).T = T(i);
    p(i).q = q(i);
    p(i).tc = tc(i);

    p(i).SN = Sn(i);
    p(i).Sref = Sref;
    p(i).Cx = Cx;

    p(i).etage = i;
    p(i).theta = deg2rad(theta(i));
    p(i).theta_dot = deg2rad(theta_dot(i));
end

%% CONDITIONS INITIALES

t0 = 0;

v0 = 100;                       % Vitesse initiale (m/s)
theta0 = deg2rad(0.1);          % Angle initial (rad)

Y0 = [Rt;
      0;
      v0*cos(theta0);
      v0*sin(theta0);
      mi(1)];

%% INTEGRATION DES TROIS ETAGES

t = [];
Y = [];

for i = 1:3

    fprintf('Integration de l''etage %d...\n', i);

    p(i).t0 = t0;

    % Integration de l'etage
    [ti, Yi] = ode45(@(t,Y) dynamique(t,Y,p(i)), ...
                     [t0 t0+tc(i)], Y0);

    % Assemblage des resultats
    if i == 1
        t = ti;
        Y = Yi;
    else
        t = [t; ti(2:end)];
        Y = [Y; Yi(2:end,:)];
    end

    % Etat final de l'etage
    Y0 = Yi(end,:)';

    fprintf('  Masse en fin de combustion : %.0f kg\n', Y0(5));
    fprintf('  Vitesse en fin de combustion : %.0f m/s\n', sqrt(Y0(3)^2 + Y0(4)^2));
    fprintf('  Altitude en fin de combustion : %.0f km\n', (sqrt(Y0(1)^2 + Y0(2)^2) - Rt)/1000);

    % Separation de la structure et passage a l'etage suivant
    if i < 3
        Y0(5) = mi(i+1);
    end

    t0 = t0 + tc(i);
end

fprintf('\nSimulation terminee.\n');

%% CALCUL DES GRANDEURS PHYSIQUES

x = Y(:,1);
y = Y(:,2);
Vx = Y(:,3);
Vy = Y(:,4);
m = Y(:,5);

r = sqrt(x.^2 + y.^2);
altitude = (r-Rt)/1000;
vitesse = sqrt(Vx.^2 + Vy.^2);
angle_vitesse = atan2d(Vy,Vx);

%% AFFICHAGE DES RESULTATS

figure('Name','Simulation du lanceur','Color','w');

% Trajectoire
subplot(2,2,1);

ang = linspace(0,2*pi,500);

plot(Rt*cos(ang)/1000,Rt*sin(ang)/1000,'k--');
hold on;
plot(x/1000,y/1000,'b','LineWidth',1.5);
plot(x(1)/1000,y(1)/1000,'go','MarkerFaceColor','g');
plot(x(end)/1000,y(end)/1000,'ro','MarkerFaceColor','r');

axis equal;
grid on;
xlabel('x (km)');
ylabel('y (km)');
title('Trajectoire dans le plan');
legend('Terre','Trajectoire','Depart','Fin','Location','best');

% Altitude
subplot(2,2,2);
plot(t,altitude,'LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Altitude (km)');
title('Altitude');

% Vitesse
subplot(2,2,3);
plot(t,vitesse,'LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Vitesse (m/s)');
title('Vitesse');

% Masse
subplot(2,2,4);
plot(t,m/1000,'LineWidth',1.5);
grid on;
xlabel('Temps (s)');
ylabel('Masse (tonnes)');
title('Masse du lanceur');

sgtitle('Simulation de la trajectoire du lanceur');

%% AFFICHAGE DES VALEURS FINALES

fprintf('\n--- RESULTATS FINAUX ---\n');
fprintf('Temps final : %.2f s\n',t(end));
fprintf('Altitude finale : %.2f km\n',altitude(end));
fprintf('Vitesse finale : %.2f m/s\n',vitesse(end));
fprintf('Masse finale : %.2f kg\n',m(end));

