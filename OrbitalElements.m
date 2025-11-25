% Function to compute orbital elements based on equations presented in Orbital Mechanics for
% Engineering Students, Curtis

function [OE] = OrbitalElements(R,V,mu)
OE = struct;

r = norm(R);
v = norm(V);
vr = dot(R,V)/r;

% Specific angular momentum vector
H = cross(R,V);

% Specific angular momentum
OE.h = norm(h);

% Inclination
OE.i = acosd(H(3)/OE.h);

N = cross([0,0,1],H);

n = norm(N);

% Right acension of ascending node with quadrant placement
if(N(2) >= 0)
    OE.omega = acosd(N(1)/n);
else
    OE.omega = acosd(N(1)/n) + 180;
end

E = ((v^2 - mu/r).*R - r*vr.*V)./mu;

% Eccentricity
OE.e = norm(E);

% Argument of Perigee with quadrant placement
if(E(3) >= 0)
    OE.w = acosd(dot(N./n,E./OE.e));
else
    OE.w = 360 - acosd(dot(N./n,E./OE.e));
end

% True Anomaly with quadrand placement
if(vr >= 0)
    OE.theta = acosd(dot(E./OE.e,R./r));
else
    OE.theta = 360 - acosd(dot(E./OE.e,R./r));
end

end
