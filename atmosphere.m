
function [pa, rho] = atmosphere(h, p)
% h : altitude en metres

% Conversion en kilometres
h = h/1000;

% Au-dessus de 86 km : atmosphere negligee
if h >= 86
    pa = 0.3732;
    rho = 6.955e-06;
    return
end

% Eviter de sortir de la table en basse altitude
h = max(h, -2);

% Interpolation logarithmique
pa = exp(interp1(p.altitude, log(p.pression), h));
rho = exp(interp1(p.altitude, log(p.densite), h));

end
