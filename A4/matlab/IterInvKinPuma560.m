function [q, n] = IterInvKinPuma560(od, kd, jd, q)
% ITERINVKINPUMA560 Puma 560 IK by Newton's method, slide 4.19 (Assgt 4 Q2).
%   [q, n] = IterInvKinPuma560(od, kd, jd, q0) starts from q0 (deg) and
%   returns one solution q (deg) after n updates. The default q0 is qc from
%   Assgt 2 Q3b. Joint limits are ignored and pinv(J) is used for J^-1.
if nargin < 4
    q = [45 -45 45 0 -30 90];
end
kd = kd(:)/norm(kd);
jd = jd(:) - (kd'*jd(:))*kd;
jd = jd/norm(jd);
Cd = [cross(jd, kd) jd kd];
q = q(:);
for n = 0:100
    [T, J] = ForKinPuma560(q);
    C = T(1:3,1:3);
    dp = od(:) - T(1:3,4); % position error, eq (8)
    % orientation error = rotation angle times axis of Cd*C', eq (9)
    v = (cross(C(:,1), Cd(:,1)) + cross(C(:,2), Cd(:,2)) ...
        + cross(C(:,3), Cd(:,3)))/2;
    phi = atan2(norm(v), (trace(Cd*C') - 1)/2);
    dw = phi*v/max(norm(v), 1e-12);
    if norm(dp) < 1e-6 && norm(dw) < 1e-9
        break
    end
    q = q + pinv(J)*[dp; dw]*180/pi; % Newton update, eq (10)
end
q = mod(q + 180, 360) - 180;
if norm(dp) > 1e-6 || norm(dw) > 1e-9
    warning('No convergence after 100 updates.')
end
end
