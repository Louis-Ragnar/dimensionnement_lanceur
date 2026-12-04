
function dY = dynamique(t, Y, p)

% Extraction de l'etat
x = Y(1);
y = Y(2);
Vx = Y(3);
Vy = Y(4);
m = Y(5);

r = [x; y];
V = [Vx; Vy];

rn = norm(r);
vn = norm(V);

% Atmosphere
h = rn - p.Rt;
[pa, rho] = atmosphere(h, p);

% Gravite
W = -p.mu*m*r/rn^3;

% Trainee
Q = 0.5*rho*vn^2;

if vn > 0
    D = -Q*p.Sref*p.Cx*V/vn;
else
    D = [0; 0];
end

% Direction de poussee
if p.etage == 1
    u = V/vn;
else
    theta = p.theta + p.theta_dot*(t-p.t0);
    u = [cos(theta); sin(theta)];
end

% Poussee
T = p.q*p.g0*p.Isv - p.SN*pa;
Thrust = T*u;

% Accelerations
a = (W + D + Thrust)/m;

% Derivee de l'etat
dY = [V;
      a;
      -p.q];

end
