function [Theta, f] = sphWristIK(C, tol)
% SPHWRISTIK Orientation IK of an orthogonal spherical wrist (Z-Y-Z).
%   [Theta, f] = sphWristIK(C) solves C = e^{t1 k x} e^{t2 j x} e^{t3 k x}
%   for Theta = [t1; t2; t3] (rad), one column per solution: normally 3x2,
%   (t1, t2, t3) and (t1 +- pi, -t2, t3 +- pi). At the singularity (t2 = 0
%   or pi) only t1 + t3 (or t1 - t3) is fixed: one column with t1 = 0.
%   f = 0 valid, 1 no solution, 2 singular, 3 near-singular.
%   From Assgt 3. Assgt 4 change: the singular case is tested directly on
%   k x r3 before calling P3. For the Puma the middle angle is -th5,
%   which is handled in InvKinPuma560, eq (6).
if nargin < 2, tol = 1e-9; end
i0 = [1; 0; 0]; j0 = [0; 1; 0]; k0 = [0; 0; 1];
r3 = C*k0;
if norm(cross(k0, r3)) < tol
    t2 = atan2(0, r3(3)); % 0 or pi
    t3 = kahanP2(k0, i0, rotax(j0, t2)'*C*i0, 1e-6);
    Theta = [0; t2; t3];
    f = 2;
    return
end
% e^{t2 j x} k = e^{-t1 k x} r3
[t2, mt1, f] = kahanP3(j0, k0, k0, r3, tol);
if f == 1
    Theta = NaN(3, 1);
    return
end
Theta = zeros(3, 2);
for m = 1:2
    t1 = wrapAngle(-mt1(m));
    R12 = rotax(k0, t1)*rotax(j0, t2(m));
    t3 = kahanP2(k0, i0, R12'*C*i0, 1e-6); % e^{t3 k x} i = R12' C i
    Theta(:,m) = [t1; t2(m); t3];
end
end
