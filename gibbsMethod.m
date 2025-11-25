% Implementation of Gibbs' Method as outlined in Orbital Mechanics for
% Engineering Students, Curtis

function [v2] = gibbsMethod(R1, R2, R3, mu)
% Computes the magnitudes of position vectors
r1 = norm(R1);
r2 = norm(R2);
r3 = norm(R3);

c12 = cross(R1,R2);
c23 = cross(R2,R3);
c31 = cross(R3,R1);

D = c12+c23+c31;

N = r1.*c23 + r2.*c31 + r3.*c12;

S = R1.*(r2-r3) + R2.*(r3-r1) + R3.*(r1-r2);

v2 = (cross(D,R2)./r2 + S) * sqrt(mu / (norm(N) * norm(D)));

end