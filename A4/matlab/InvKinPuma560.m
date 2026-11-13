function sols = InvKinPuma560(od, kd, jd)
% INVKINPUMA560 All inverse kinematics solutions of the Puma 560 (Assgt 4 Q1).
%   sols = InvKinPuma560(od, kd, jd) returns every valid joint set (deg),
%   one per row. od is the gripper origin (mm), kd the approach vector and
%   jd the sliding vector, all w.r.t. the base frame. With no inputs the
%   user is prompted. Equation numbers refer to the submitted notes.
if nargin == 0
    od = input('od [x; y; z] (mm): ');
    kd = input('kd [x; y; z]: ');
    jd = input('jd [x; y; z]: ');
end
a2 = 431.8; a3 = 20.3; d3 = -149.1; d4 = 433.1; d6 = 60;
lo = [-160 -225 -135 -110 -100 -266];
hi = [160 45 135 170 100 266];
sols = zeros(0, 6);

% make kd and jd unit and orthogonal, eq (1)
kd = kd(:)/norm(kd);
jd = jd(:) - (kd'*jd(:))*kd;
jd = jd/norm(jd);
Cd = [cross(jd, kd) jd kd];

p = od(:) - d6*kd; % wrist centre, eq (2)

% elbow from Kahan P4, eq (3)
l3 = sqrt(a3^2 + d4^2);
del = atan2(a3, d4);
psi = kahanP4(a2, l3, sqrt(max(p'*p - d3^2, 0)));
if isnan(psi)
    disp('Pose is out of reach, no solution.')
    return
end

for th3 = [psi, -psi] - del
    % shoulder and joint 1 from Kahan P3, eq (4)
    u = [a2 + l3*cos(th3 + del); -d3; l3*sin(th3 + del)];
    [th2, mth1] = kahanP3([0; 1; 0], [0; 0; 1], u, p);
    if any(isnan(th2))
        continue
    end
    for m = 1:2
        q = [-mth1(m), th2(m), th3]*180/pi;
        % C3 by forward kinematics, eq (5), then the wrist, eq (6)
        T3 = ForKinPuma560([q 0 0 0]);
        [W, f] = sphWristIK(T3(1:3,1:3)'*Cd);
        if f == 2
            disp('Wrist singular: only th4 + th6 is fixed, th4 = 0 used.')
        end
        for w = 1:size(W, 2)
            th = [q, [W(1,w), -W(2,w), W(3,w)]*180/pi]; % minus on th5, eq (6)
            % shift each angle into its range, eq (7)
            th = mod(th - lo + 1e-9, 360) + lo - 1e-9;
            if all(th <= hi + 1e-9)
                sols(end+1,:) = th;
                if th(6) + 360 <= hi(6) + 1e-9
                    sols(end+1,:) = [th(1:5), th(6) + 360];
                end
            end
        end
    end
end
% a flat elbow or the singular wrist can give the same set twice
[~, idx] = unique(round(sols*1e3), 'rows', 'stable');
sols = sols(idx,:);

if nargout == 0
    fprintf('%d solutions (deg):\n', size(sols, 1));
    fprintf('%9.3f %9.3f %9.3f %9.3f %9.3f %9.3f\n', sols');
    clear sols
end
end
