function R = rotax(s, th)
% ROTAX Rotation matrix e^{th s x} about axis s (Rodrigues formula).
%   R = rotax(s, th), th in radians, s need not be unit.
%   From Assgt 3, used unchanged in Assgt 4.
s = s(:)/norm(s);
S = [0 -s(3) s(2); s(3) 0 -s(1); -s(2) s(1) 0];
R = eye(3) + sin(th)*S + (1 - cos(th))*S*S;
end
