function th = wrapAngle(th)
% WRAPANGLE Wrap angle(s) in radians into (-pi, pi].
%   From Assgt 3, used unchanged. In Assgt 4 it is only a first step: the
%   joint ranges are not all (-180, 180], see InvKinPuma560, eq (7).
th = th - 2*pi*ceil((th - pi)/(2*pi));
end
