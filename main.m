
%% PROJET LANCEUR SPATIAL

%% Constantes

mu = 3.986e14;
g0 = 9.80665;
Rt = 6378e3;

%% Atmosphere US76

% Altitude (km)
h = -2:2:86;

% Pression (Pa)
P = [1.278E5 1.013E5 7.950E4 6.166E4 4.722E4 3.565E4 2.650E4 1.940E4 ...
     1.417E4 1.035E4 7.565E3 5.529E3 4.047E3 2.972E3 2.188E3 1.616E3 ...
     1.197E3 8.890E2 6.634E2 4.985E2 3.771E2 2.871E2 2.200E2 1.695E2 ...
     1.313E2 1.023E2 7.977E1 6.221E1 4.833E1 3.736E1 2.872E1 2.196E1 ...
     1.669E1 1.260E1 9.459E0 7.051E0 5.220E0 3.835E0 2.800E0 2.033E0 ...
     1.467E0 1.052E0 7.498E-1 5.308E-1 3.732E-1];

% Densite (kg/m3)
rho = [1.478E0 1.225E0 1.007E0 8.193E-1 6.601E-1 5.258E-1 4.135E-1 3.119E-1 ...
       2.279E-1 1.665E-1 1.216E-1 8.891E-2 6.451E-2 4.694E-2 3.426E-2 2.508E-2 ...
       1.841E-2 1.355E-2 9.887E-3 7.257E-3 5.366E-3 3.995E-3 2.995E-3 2.259E-3 ...
       1.714E-3 1.317E-3 1.027E-3 8.055E-4 6.389E-4 5.044E-4 3.962E-4 3.096E-4 ...
       2.407E-4 1.860E-4 1.429E-4 1.091E-4 8.281E-5 6.236E-5 4.637E-5 3.430E-5 ...
       2.523E-5 1.845E-5 1.341E-5 9.690E-6 6.955E-6];

assert(numel(h) == numel(P) && numel(h) == numel(rho));

%% Parametres physiques

M0 = 1000e3;     % Masse initiale (kg)
Sref = 50;       % Surface de reference (m2)
Cd = 0.5;        % Coefficient de trainee
q = 3697;        % Debit massique (kg/s)
Isv = 300;       % Impulsion specifique (s)
Sn = 0;          % Section de tuyere (m2)

%% Conditions initiales

t0 = 0;
v0 = 100;
theta0 = 6*pi/180;

Y0 = [Rt;
      0;
      v0*cos(theta0);
      v0*sin(theta0);
      M0];

%% Parametres de simulation

% Structure contenant les donnees atmospheriques
p.mu = mu;
p.g0 = g0;
p.Rt = Rt;

p.altitude = h;
p.pression = P;
p.densite = rho;

% Parametres aerodynamiques et propulsifs
p.Sref = Sref;
p.Cx = Cd;
p.Isv = Isv;
p.SN = Sn;
p.q = q;

% Parametres de commande
p.etage = 1;
p.t0 = t0;
p.theta = theta0;
p.theta_dot = 0;

%% Integration du premier etage

% Duree de combustion
me1 = 100000;
tc1 = me1/p.q; % me1 a definir

[t, Y] = ode45(@(t,Y) dynamique(t,Y,p), ...
               [t0 t0+tc1], Y0);


%% AFFICHAGE DES RESULTATS

% Récupération des variables d'état
x  = Y(:,1);
y  = Y(:,2);
Vx = Y(:,3);
Vy = Y(:,4);
m  = Y(:,5);

% Grandeurs physiques
altitude = (sqrt(x.^2 + y.^2) - Rt)/1000; % km
vitesse = sqrt(Vx.^2 + Vy.^2);            % m/s
theta = atan2d(Vy, Vx);                   % degrés

%% Figure
figure('Name', 'Simulation trajectoire lanceur');

% 1. Trajectoire dans le plan
subplot(2,2,1);
hold on;
angle = linspace(0, 2*pi, 500);
plot(Rt*cos(angle)/1000, Rt*sin(angle)/1000, 'k--');
plot(x/1000, y/1000, 'b', 'LineWidth', 1.5);
plot(x(1)/1000, y(1)/1000, 'go', 'MarkerFaceColor', 'g');
plot(x(end)/1000, y(end)/1000, 'ro', 'MarkerFaceColor', 'r');
axis equal;
grid on;
xlabel('x (km)');
ylabel('y (km)');
title('Trajectoire dans le plan');
legend('Terre', 'Trajectoire', 'Départ', 'Fin', 'Location', 'best');

% 2. Altitude en fonction du temps
subplot(2,2,2);
plot(t, altitude, 'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Altitude (km)');
title('Altitude');

% 3. Vitesse en fonction du temps
subplot(2,2,3);
plot(t, vitesse, 'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Vitesse (m/s)');
title('Norme de la vitesse');

% 4. Masse en fonction du temps
subplot(2,2,4);
plot(t, m/1000, 'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Masse (tonnes)');
title('Masse du lanceur');

sgtitle('Résultats de la simulation');