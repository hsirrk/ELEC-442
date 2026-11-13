% ASSGT4_DEMO Runs Q1 to Q3 of Assgt 4 and saves the session with diary.
diary('assgt4_session.txt')

disp('--- Q1: closed-form IK ---')
% pose 1 is the hint pose, poses 2-4 come from FK of the joint sets below
qgen = [30 -60 20 40 -50 120; 150 -200 120 160 -95 250; 10 -60 20 30 0 40];
for n = 1:4
    if n == 1
        od = [317; 506; 673];
        kd = [0.769; 0.401; 0.498];
        jd = [-0.389; -0.325; 0.862];
    else
        T = ForKinPuma560(qgen(n-1,:));
        od = T(1:3,4); kd = T(1:3,3); jd = T(1:3,2);
        fprintf('\nFK of q = [%g %g %g %g %g %g]', qgen(n-1,:));
    end
    sols = InvKinPuma560(od, kd, jd);
    fprintf('\nPose %d: %d solutions (deg), last column = FK error (mm)\n', ...
        n, size(sols, 1));
    for m = 1:size(sols, 1)
        T = ForKinPuma560(sols(m,:));
        fprintf('%9.3f %9.3f %9.3f %9.3f %9.3f %9.3f %9.1e\n', sols(m,:), ...
            norm(T(1:3,4) - od));
    end
end
disp(' ')
disp('Pose 5: od = [1200; 0; 0] (too far away)')
InvKinPuma560([1200; 0; 0], [1; 0; 0], [0; 0; 1]);

disp(' ')
disp('--- Q2: Newton IK from qc ---')
od = [317; 506; 673];
kd = [0.769; 0.401; 0.498];
jd = [-0.389; -0.325; 0.862];
[q, n] = IterInvKinPuma560(od, kd, jd);
T = ForKinPuma560(q);
fprintf('q = [%.3f %.3f %.3f %.3f %.3f %.3f] after %d updates\n', q, n);
fprintf('FK position error = %.1e mm\n', norm(T(1:3,4) - od));

disp(' ')
disp('--- Q3: planar Stewart platform ---')
a = 100; b = 200; x = 20; y = 400; th = 15*pi/180;
[d, J] = planarStewart(x, y, th, a, b)
% check J against central differences
h = 1e-6;
Jfd = zeros(3);
X = [x; y; th];
for k = 1:3
    dX = zeros(3, 1);
    dX(k) = h;
    Xp = X + dX; Xm = X - dX;
    Jfd(:,k) = (planarStewart(Xp(1), Xp(2), Xp(3), a, b) ...
        - planarStewart(Xm(1), Xm(2), Xm(3), a, b))/(2*h);
end
fprintf('max |J - Jfd| = %.1e\n', max(abs(J(:) - Jfd(:))));
diary off
