% Stage 1: body torque and momentum for a 60 deg / 45 s slew.
%
% Symmetric bang-bang about a fixed body axis. No wheels, no disturbance,
% no margins. Same maneuver as stage1_body_agility.m.
%
% Rest to rest through an angle theta in time T:
%   alpha = 4*theta/T^2      constant on each half
%   omega = 2*theta/T        rate at the switch
%
%   tau = alpha*(I*u) + omega^2*(u x I*u)
%   H   = omega*(I*u)
%
% On one half, alpha is fixed and omega^2 only increases. The torque
% magnitude is then largest at an end of that half, so it is enough to
% check rate = 0 and rate = omega, for both signs of alpha.

clear; clc;

%% Maneuver and inertia
I = [ 9.80   0.15  -0.10
      0.15  11.20   0.20
     -0.10   0.20   7.60 ];             % kg m^2, PS-1 body frame

assert(norm(I - I.', 'fro') < 1e-12, 'Inertia tensor must be symmetric.');

theta = deg2rad(60);
T = 45;                                 % s, slew only; settling is extra

alpha = 4*theta / T^2;                  % rad/s^2
omega = 2*theta / T;                    % rad/s

[V, D] = eig(I);
lambda = diag(D);
[lambda, order] = sort(lambda, 'descend');
V = V(:, order);                        % max, mid, min principal axis

fprintf('Bang-bang, 60 deg in 45 s\n');
fprintf('  peak acceleration     %8.4f deg/s^2\n', rad2deg(alpha));
fprintf('  peak rate             %8.4f deg/s\n', rad2deg(omega));
fprintf('  principal moments     %8.3f  %8.3f  %8.3f kg m^2\n', lambda);

%% Body axes and principal axes
% On a principal axis, u x (I*u) = 0, so tau = lambda*alpha and H = lambda*omega.
% Body X/Y/Z are the axes the requirement actually names.
names = {'body X', 'body Y', 'body Z', ...
         'max principal', 'mid principal', 'min principal'};
axesToReport = [eye(3), V];

fprintf('\n%-16s %12s %12s %12s\n', ...
    'Slew axis', 'Torque mNm', 'H Nms', 'Euler mNm');
for k = 1:size(axesToReport, 2)
    q = axisDemand(axesToReport(:, k), I, alpha, omega);
    fprintf('%-16s %12.5f %12.6f %12.5f\n', names{k}, ...
        1e3*q.torque, q.momentum, 1e3*q.euler);
end

%% Worst axis
% The requirement is any body axis, not just the six above.
% Azimuth and z = cos(polar angle) are spaced evenly. The repeated
% meridian at 0 and 2*pi does not change the maximum. Principal axes
% are evaluated exactly so the grid does not have to land on them.
azimuth = linspace(0, 2*pi, 721);
z = linspace(-1, 1, 361);

best.torque = -inf;
best.momentum = -inf;
best.euler = -inf;
best.torqueAxis = zeros(3, 1);
best.momentumAxis = zeros(3, 1);
best.eulerAxis = zeros(3, 1);

for iz = 1:numel(z)
    radius = sqrt(max(0, 1 - z(iz)^2));
    for ia = 1:numel(azimuth)
        u = [radius*cos(azimuth(ia)); radius*sin(azimuth(ia)); z(iz)];
        best = keepIfLarger(best, u, I, alpha, omega);
    end
end
for k = 1:3
    best = keepIfLarger(best, V(:, k), I, alpha, omega);
end

offMaxPrincipal = rad2deg(acos(min(1, abs(dot(V(:, 1), best.torqueAxis)))));

fprintf('\nWorst body torque:        %8.5f mNm\n', 1e3*best.torque);
fprintf('  u = [% .5f % .5f % .5f],  %.3f deg from the max principal axis\n', ...
    best.torqueAxis, offMaxPrincipal);
fprintf('Worst body momentum:      %8.6f Nms\n', best.momentum);
fprintf('  u = [% .5f % .5f % .5f]\n', best.momentumAxis);
fprintf('  lambda_max * omega =    %8.6f Nms\n', lambda(1)*omega);
fprintf('Worst Euler term alone:   %8.5f mNm\n', 1e3*best.euler);
fprintf('  u = [% .5f % .5f % .5f]\n', best.eulerAxis);
fprintf('The Euler term is already inside the body torque. It is not added on top.\n');

function q = axisDemand(u, I, alpha, omega)
% Peak |tau|, |H|, and Euler torque for one eigenaxis bang-bang slew.
    u = u / norm(u);
    Iu = I * u;
    g = cross(u, Iu);

    tauAtRest = alpha * Iu;
    tauAtPeakRate = omega^2 * g;
    torqueMags = [norm(tauAtRest), ...
                  norm(tauAtRest + tauAtPeakRate), ...
                  norm(-tauAtRest + tauAtPeakRate)];

    q.torque = max(torqueMags);
    q.momentum = omega * norm(Iu);
    q.euler = omega^2 * norm(g);
end

function best = keepIfLarger(best, u, I, alpha, omega)
    q = axisDemand(u, I, alpha, omega);
    u = u / norm(u);
    if q.torque > best.torque
        best.torque = q.torque;
        best.torqueAxis = u;
    end
    if q.momentum > best.momentum
        best.momentum = q.momentum;
        best.momentumAxis = u;
    end
    if q.euler > best.euler
        best.euler = q.euler;
        best.eulerAxis = u;
    end
end
