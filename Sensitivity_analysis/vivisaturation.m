function dY = vivisaturation(~, Y, P)
% Five-species food web with Holling type II saturation and rabbit control.
% State vector: [Quillay; Vulpia; Degu; Rabbit; Culpeo].
% P(1:22) follows vivi.m; P(23) = h, handling time (yr).

assert(numel(P) == 23, 'P must have 23 parameters, including h.');

r1=P(1); K1=P(2); a1=P(3); b1=P(4); alpha1=P(5);
r2=P(6); K2=P(7); a2=P(8); b2=P(9); alpha2=P(10);
p1=P(11); p2=P(12); c1=P(13); m1=P(14);
q1=P(15); q2=P(16); c2=P(17); m2=P(18);
s1=P(19); s2=P(20); m3=P(21);
gamma=P(22); h=P(23);

assert(h >= 0, 'h must be nonnegative.');

U=max(Y(1),0); V=max(Y(2),0); X=max(Y(3),0);
R=max(Y(4),0); Z=max(Y(5),0);

% Holling II fluxes: a * resource * consumer / (1 + a * h * resource).
% Each flux occurs as a loss for the resource and a converted gain
% for the consumer.
F_UX = a1*U*X/(1+a1*h*U);
F_VX = a2*V*X/(1+a2*h*V);
F_UR = b1*U*R/(1+b1*h*U);
F_VR = b2*V*R/(1+b2*h*V);
F_XZ = c1*X*Z/(1+c1*h*X);
F_RZ = c2*R*Z/(1+c2*h*R);

dY = zeros(5,1);
dY(1) = r1*U*(1-(U+alpha1*V)/K1) - F_UX - F_UR;
dY(2) = r2*V*(1-(V+alpha2*U)/K2) - F_VX - F_VR;
dY(3) = p1*F_UX + p2*F_VX - F_XZ - m1*X;
dY(4) = q1*F_UR + q2*F_VR - F_RZ - (m2+gamma)*R;
dY(5) = s1*F_XZ + s2*F_RZ - m3*Z;
end
