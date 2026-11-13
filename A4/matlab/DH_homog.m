function A = DH_homog(theta, d, a, alpha)
% DH_HOMOG Homogeneous transform of one link from its DH parameters.
%   A = DH_homog(theta, d, a, alpha) returns A = Rz(theta)Tz(d)Tx(a)Rx(alpha),
%   theta and alpha in degrees, d and a in mm.
%   From Assgt 2, used unchanged in Assgt 4.
ct = cosd(theta);
st = sind(theta);
ca = cosd(alpha);
sa = sind(alpha);
A = [ct -st*ca st*sa a*ct;
    st ct*ca -ct*sa a*st;
    0 sa ca d;
    0 0 0 1];
end
