%% STAGE 3 - Compact disturbance and wheel-reserve check
% Scope: compare the given PS-1 disturbance with an illustrative physical
% torque envelope; map disturbance momentum to wheel axes for 30 minutes.
% No new torque/momentum margins and no change to Stage-2 wheel ratings.
% No toolboxes required (uses cumtrapz, pinv, eig).
clear; clc; close all;

%% 0. Inputs: keep assumptions separate from known data
I = [9.80 0.15 -0.10; 0.15 11.20 0.20; -0.10 0.20 7.60]; % kg*m^2
A = [1 -1 -1 1; 1 1 -1 -1; 1 1 1 1]/sqrt(3);
Torb = 5700;                 % s, period used in PS-1 torque model
TnoDump = 30*60;             % s, ASSUMED maximum interval without unloading
HdistAllowance = 0.050;     % N*m*s PER WHEEL, existing Stage-2 placeholder

% Illustrative physical parameters: NOT validated spacecraft properties.
alt = 550e3;                 % m
Re = 6378.137e3;             % m
mu = 3.986004418e14;        % m^3/s^2
rho = 1e-12;                % kg/m^3; scenario only, NOT solar-max bound
Cd = 2.2; A_drag = 1.0; l_drag = 0.10; % area m^2, lever arm m
Psolar = 1361/299792458;    % N/m^2 incident radiation pressure at 1 AU
Cr = 1.5; A_srp = 1.0; l_srp = 0.10;
mResidual = 0.10; Bfield = 30e-6;  % A*m^2, tesla

%% 1. PS-1 synthetic torque: exact prescribed time law
N = 57001;
t = linspace(0,Torb,N);
w0 = 2*pi/Torb;
Td = 1e-6*[5+8*sin(w0*t); -3+8*cos(w0*t); 4*sin(2*w0*t)];
TdNorm = sqrt(sum(Td.^2,1));
Hbody = cumtrapz(t,Td,2);     % integral in assumed FIXED frame (benchmark only)
P4 = pinv(A);                 % 4 wheel minimum-2-norm allocation

%% 2. Integrated momentum allocated to wheels (benchmark only)
% Taking absolute values; sign does not change capacity results.
Hwheel4 = P4*Hbody;
max4 = zeros(1,2); max3 = zeros(1,2);
intervals = [TnoDump Torb];
for k = 1:2
    idx = t <= intervals(k)+1e-9;
    local4 = Hwheel4(:,idx);
    max4(k) = max(abs(local4(:)));
    for fail = 1:4
        live = setdiff(1:4,fail);
        Hwheel3 = A(:,live)\Hbody(:,idx);
        max3(k) = max(max3(k),max(abs(Hwheel3(:))));
    end
end
fprintf('\n=== PS-1 SYNTHETIC BENCHMARK (fixed-frame integration) ===\n');
fprintf('Peak torque norm          = %.2f microN*m\n',max(TdNorm)*1e6);
fprintf('Mean torque vector        = [%.1f, %.1f, %.1f] microN*m\n',mean(Td,2)*1e6);
fprintf('End-of-orbit |int Td dt|  = %.4f N*m*s\n',norm(Hbody(:,end)));
fprintf('Peak |int Td dt|          = %.4f N*m*s\n',max(sqrt(sum(Hbody.^2,1))));
fprintf('Interval         4-wheel peak      worst wheel-out peak  (N*m*s per wheel)\n');
fprintf('%4.0f min         %.4f             %.4f\n',TnoDump/60,max4(1),max3(1));
fprintf('Full orbit       %.4f             %.4f\n',max4(2),max3(2));

%% 3. Physical TORQUE MAGNITUDES - conservative aligned sum only
r = Re+alt; v = sqrt(mu/r);
lambda = sort(eig(I));
Tgg = 3*mu/(2*r^3)*(lambda(end)-lambda(1));  % global gravity-gradient bound
Taero = 0.5*rho*v^2*Cd*A_drag*l_drag;
Tsrp = Psolar*Cr*A_srp*l_srp;
Tmag = mResidual*Bfield;
Tbound = Tgg+Taero+Tsrp+Tmag;
comp = 1e6*[Tgg Taero Tsrp Tmag Tbound];
fprintf('\n=== ILLUSTRATIVE PHYSICAL TORQUE ENVELOPE ===\n');
fprintf('GG %.2f, aero %.2f, SRP %.2f, magnetic %.2f microN*m\n',comp(1:4));
fprintf('Aligned-sum bound = %.2f microN*m (assumed conditions)\n',comp(5));

%% 4. Conservative PER-WHEEL upper bound for constant torque magnitude
% At any time, |wheel rate_i| <= norm(row_i(P))*norm(T_body).
% Therefore peak wheel momentum change <= rowGain*Tbound*interval.
gain4 = max(sqrt(sum(P4.^2,2)));
gain3 = 0;
for fail = 1:4
    live = setdiff(1:4,fail);
    P3 = A(:,live)\eye(3);
    gain3 = max(gain3,max(sqrt(sum(P3.^2,2))));
end
fprintf('\n=== CONSERVATIVE WHEEL-LEVEL SCREEN ===\n');
for k = 1:2
    dH4bound = gain4*Tbound*intervals(k);
    dH3bound = gain3*Tbound*intervals(k);
    fprintf('%5.0f min: nominal <= %.4f; wheel-out <= %.4f N*m*s/wheel\n', ...
        intervals(k)/60,dH4bound,dH3bound);
end
fprintf('Existing provisional disturbance allowance = %.3f N*m*s/wheel\n',HdistAllowance);
fprintf('30-min bound vs allowance: nominal %s; wheel-out %s\n', ...
    yesno(gain4*Tbound*TnoDump <= HdistAllowance), ...
    yesno(gain3*Tbound*TnoDump <= HdistAllowance));
fprintf('\nINTERPRETATION: This is NOT final orbital compliance.\n');
fprintf('PS-1 integration assumes torque components in a fixed frame.\n');
fprintf('Physical parameters are illustrative, not five-year worst case.\n');
fprintf('Next: establish unloading interval and check atmosphere / residual dipole sensitivity.\n');

%% 5. Two compact plots
figure('Name','Stage 3: Disturbance torque','Color','w');
plot(t/60,TdNorm*1e6,'LineWidth',1.5); grid on;
xlabel('Time (min)'); ylabel('|T_d| (microN*m)');
title('PS-1 synthetic disturbance torque magnitude');

figure('Name','Stage 3: Wheel disturbance momentum','Color','w');
plot(t/60,max(abs(Hwheel4),[],1),'LineWidth',1.5); hold on;
H3worst = zeros(size(t));
for fail = 1:4
    live = setdiff(1:4,fail);
    H3 = A(:,live)\Hbody;
    H3worst = max(H3worst,max(abs(H3),[],1));
end
plot(t/60,H3worst,'LineWidth',1.5);
plot([0 Torb/60],[HdistAllowance HdistAllowance],'k--');
plot([TnoDump TnoDump]/60,[0 max([H3worst HdistAllowance])*1.08],'k:');
hold off; grid on;
xlabel('Time without unloading (min)'); ylabel('Max |delta h| per wheel (N*m*s)');
legend('4 wheels','Worst of 4 failures','Existing 0.05 allowance','30 min assumption','Location','northwest');
title('PS-1 benchmark: integrated wheel momentum, fixed-frame approximation');

function s = yesno(condition)
if condition
    s = 'within';
else
    s = 'above';
end
end
