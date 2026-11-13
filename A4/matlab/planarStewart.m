function [d, J] = planarStewart(x, y, th, a, b)
% PLANARSTEWART Leg lengths and Jacobian of the planar Stewart platform (Q3).
%   [d, J] = planarStewart(x, y, th, a, b), th in rad. d = [d1; d2; d3],
%   eq (11), and J is 3x3 with [d1dot; d2dot; d3dot] = J*[xdot; ydot; thdot],
%   eq (12).
c = cos(th);
s = sin(th);
% leg vectors (platform joint minus base joint) for legs 1, 2, 3
L = [x, x - a*c + b, x + a*c - b;
    y, y - a*s, y + a*s];
d = sqrt(sum(L.^2))';
J = [x/d(1), y/d(1), 0;
    L(1,2)/d(2), L(2,2)/d(2), a*((x + b)*s - y*c)/d(2);
    L(1,3)/d(3), L(2,3)/d(3), a*(y*c - (x - b)*s)/d(3)];
end
