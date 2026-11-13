function [th, f] = kahanP2(s, u, v, tol)
% KAHANP2 Solve e^{th s x} u = v for th (Kahan problem 2).
%   [th, f] = kahanP2(s, u, v), th in (-pi, pi] (rad). u, v need not be unit.
%   f = 0 valid, 1 no solution (th = NaN), 2 singular (u along s, any th
%   works, th = 0 returned). tol is relative, default 1e-9.
%   From Assgt 3, used unchanged in Assgt 4.
if nargin < 4, tol = 1e-9; end
s = s(:)/norm(s); u = u(:); v = v(:);
sc = max([norm(u) norm(v) 1]);
up = u - s*(s'*u); % parts perpendicular to s
vp = v - s*(s'*v);
if abs(s'*u - s'*v) > tol*sc || abs(norm(up) - norm(vp)) > tol*sc
    th = NaN; f = 1;
    return
end
if norm(up) < tol*sc
    th = 0; f = 2;
    return
end
th = atan2(s'*cross(up, vp), up'*vp);
f = 0;
end
