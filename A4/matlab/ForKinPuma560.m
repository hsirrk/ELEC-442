function [T, J] = ForKinPuma560(q)
% FORKINPUMA560 Forward kinematics and Jacobian of the Puma 560.
%   [T, J] = ForKinPuma560(q), q = 6 joint angles in degrees.
%   T - 0T6 (mm), gripper pose in the base frame
%   J - 6x6 geometric Jacobian in the base frame, [v; w] = J*qdot with
%   v in mm/s and w, qdot in rad/s
%   From Assgt 2, used unchanged in Assgt 4 (InvKinPuma560 also calls it
%   with th4 = th5 = th6 = 0 to get C3, eq (5)).
th = q(:)';
th(3) = th(3) + 90; % link 3 offset from the DH table
d = [0 0 -149.1 433.1 0 60];
a = [0 431.8 20.3 0 0 0];
al = [-90 180 90 90 -90 0];
T = eye(4);
o = zeros(3, 7); % o_0 ... o_6
k = zeros(3, 7); % k_0 ... k_6
k(:,1) = [0; 0; 1];
for n = 1:6
    T = T*DH_homog(th(n), d(n), a(n), al(n)); % DH chain
    o(:,n+1) = T(1:3,4);
    k(:,n+1) = T(1:3,3);
end
% all joints revolute: column n = [k_{n-1} x (o_6 - o_{n-1}); k_{n-1}]
J = zeros(6);
for n = 1:6
    J(:,n) = [cross(k(:,n), o(:,7) - o(:,n)); k(:,n)];
end
end
