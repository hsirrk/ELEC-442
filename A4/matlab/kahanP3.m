function [th, ph, f] = kahanP3(s, t, u, v, tol)
% KAHANP3 Solve e^{th s x} u = e^{ph t x} v (Kahan problem 3).
%   [th, ph, f] = kahanP3(s, t, u, v) returns 2x1 th and ph (rad), one row
%   per solution. Needs norm(u) = norm(v); u, v need not be unit.
%   f = 0 valid, 1 no solution (NaN), 2 singular (s parallel to t, ph = 0
%   returned), 3 near-singular (the two solutions merge).
%   From Assgt 3. Assgt 4 change: both rows are returned also when f = 3
%   (they may be equal), so InvKinPuma560 can always loop over two rows and drop
%   repeated sets afterwards.
if nargin < 5, tol = 1e-9; end
s = s(:)/norm(s); t = t(:)/norm(t); u = u(:); v = v(:);
nu = norm(u);
if abs(nu - norm(v)) > tol*max(nu, 1)
    th = [NaN; NaN]; ph = [NaN; NaN]; f = 1;
    return
end
c = s'*t;
if 1 - c^2 < tol
    % parallel axes, only th - ph is fixed
    [th, f] = kahanP2(s, u, v, tol);
    ph = 0;
    if f ~= 1, f = 2; end
    return
end
al = (s'*u - c*(t'*v))/(1 - c^2);
be = (t'*v - c*(s'*u))/(1 - c^2);
g2 = (nu^2 - al^2 - be^2 - 2*al*be*c)/(1 - c^2);
f = 0;
if g2 < -tol*nu^2
    th = [NaN; NaN]; ph = [NaN; NaN]; f = 1;
    return
elseif g2 <= tol*nu^2
    f = 3;
end
g = sqrt(max(g2, 0));
n = cross(s, t);
th = zeros(2, 1); ph = zeros(2, 1);
sg = [1 -1];
for m = 1:2
    z = al*s + be*t + sg(m)*g*n; % both sides are rotated onto z
    % z meets the P2 conditions by construction, so a loose tol is enough
    th(m) = kahanP2(s, u, z, 1e-6);
    ph(m) = kahanP2(t, v, z, 1e-6);
end
end
