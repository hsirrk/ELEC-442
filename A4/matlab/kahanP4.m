function [th, f] = kahanP4(a, b, c, tol)
% KAHANP4 Exterior angle between legs a and b of a triangle with third
%   side c (Kahan problem 4): c^2 = a^2 + b^2 + 2ab cos(th).
%   [th, f] = kahanP4(a, b, c), th in [0, pi] (rad).
%   f = 0 valid, 1 no triangle (th = NaN), 3 near-singular (flat triangle).
%   From Assgt 3. Assgt 4 change: th uses the half angle form of slide 4.10
%   (acos loses accuracy near 0 and pi), cos(th) is still used for the flag.
if nargin < 4, tol = 1e-9; end
ct = (c^2 - a^2 - b^2)/(2*a*b);
f = 0;
if abs(ct) > 1 + tol
    th = NaN; f = 1;
    return
elseif abs(ct) > 1 - tol
    f = 3;
end
th = 2*atan2(sqrt(max((a + b)^2 - c^2, 0)), sqrt(max(c^2 - (a - b)^2, 0)));
end
