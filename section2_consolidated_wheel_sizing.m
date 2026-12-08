%% Section 2: RW sizing
% Outputs:
%  (1) Ideal exact worst-arbitrary-axis sizing for 4 wheels and failures 1-4
%  (2) bang-bang, Quintic verification ratios, histories of an actual governing slew
%  (3) Margins applied ONCE to EACH independently calculated ideal case
%  (4) CSV summary for the README; plots of nominal and failed-wheel histories
clear; clc; close all;

%% STEP 0 - inputs that are already agreed upon
I = [9.80 0.15 -0.10; 0.15 11.20 0.20; -0.10 0.20 7.60]; % kg m^2
angle = pi/3;                 % 60 degrees, rad
T_nom = 45;                   % seconds, nominal 4 wheels
T_fail_trade = [45 60 75 90]; % seconds, exploratory one-wheel-failed cases
beta = acos(1/sqrt(3));       % PS-1 pyramid tilt (ideal 54.7356 deg)
phi = ([45 135 225 315])*pi/180;
A = [sin(beta)*cos(phi); sin(beta)*sin(phi); cos(beta)*ones(1,4)];
P4 = A'/(A*A');               % minimum-Euclidean-norm 4-wheel allocation

% Assumptions
kInertia = 1.15;             % +15% inertia uncertainty; applied ONCE
kTorque = 1.20;              % +20% actuator/control torque allowance; ONCE
biasNms = 0.08;              % each wheel initial bias magnitude, provisional
h0 = biasNms*[1;-1;1;-1];    % wheel bias in exact null(A), zero net body H0
hDistReserve = 0.05;         % disturbance Nms per wheel
unusedFrac = 0.10;           % 10% rated momentum held unused
assert(norm(A*h0)<1e-10,'The balanced wheel bias must have zero net H.');
assert(unusedFrac>=0 && unusedFrac<1);

fprintf('\nSECTION 2: TRACEABLE WHEEL SIZING\n');
fprintf('Profile choice: quintic is provisional; bang-bang remains benchmark.\n');
fprintf('Ideal demands: NO inertia margins, NO torque margins, NO disturbance.\n');
fprintf('Motor torque = -h_dot; spacecraft reaction torque = -A*h_dot.\n\n');

%% STEP 1 - EXACT ARBITRARY-AXIS BANG-BANG (acceleration-only)
% With body initially at rest, A*h0=0, and no external torque:
%   I*omega(t) + A*h(t) = 0   (body components of zero total angular momentum)
%   h(t) = h0 - P*I*u*w(t),   h_dot(t) = -P*I*u*alpha(t)
% Hence every wheel's peak torque/momentum over ANY unit u is found by
% the Euclidean row norm of P*I (no axis-grid resolution dependence).
Tbb = zeros(5,1); Hbb = zeros(5,1);
Pset = cell(5,1); liveSet = cell(5,1);
for f=0:4
    live = setdiff(1:4,f);  % f=0 -> all wheels, f=1..4 -> remove failed wheel
    if f==0, P=P4; else, P=A(:,live)\eye(3); end
    Pset{f+1} = P; liveSet{f+1} = live;
    rowLengths = sqrt(sum((P*I).^2,2));
    q = max(rowLengths);
    Tbb(f+1) = q*(4*angle/T_nom^2)*1e3; % mN m
    Hbb(f+1) = q*(2*angle/T_nom);       % N m s
end
fprintf('STEP 1 | Ideal bang-bang: 60 deg, 45 s, worst arbitrary axis\n');
printCases(Tbb,Hbb);

%% STEP 2 - QUINTIC: DERIVE RATIOS FROM THE TRAJECTORY
% s=t/T, angle(s)=angle*(10*s^3 -15*s^4 +6*s^5)
% w_max,Q   = (15/8)*angle/T; w_max,BB   = 2*angle/T
% alpha_max,Q = (10*sqrt(3)/3)*angle/T^2;
% alpha_max,BB = 4*angle/T^2
rTorque = 5*sqrt(3)/6;       % 1.44337567...
rMomentum = 15/16;           % 0.9375
Tq45 = rTorque*Tbb; Hq45 = rMomentum*Hbb;
fprintf('\nSTEP 2 | Quintic, same 60 deg / 45 s: BEFORE margins\n');
fprintf('Acceleration ratio Q/BB = %.6f; peak-rate ratio Q/BB = %.6f\n',rTorque,rMomentum);
printCases(Tq45,Hq45);

%% STEP 3 - SINGLE-WHEEL FAILURE: DELIBERATE DEGRADATION OF SLEW TIME
% Worst over all four possible failures; preserve each failure independently.
% Torque scales 1/T^2 and momentum change scales 1/T for the same profile.
nT = numel(T_fail_trade);
failIdealTorque = zeros(nT,1); failIdealMomentum = zeros(nT,1);
for j=1:nT
    s = T_nom/T_fail_trade(j);
    failIdealTorque(j) = max(Tq45(2:5))*s^2;
    failIdealMomentum(j) = max(Hq45(2:5))*s;
end
fprintf('\nSTEP 3 | Quintic failure trade, IDEAL (no margins)\n');
fprintf('Time(s)  Peak torque(mNm)  Peak delta-h(Nms)\n');
for j=1:nT
    fprintf('%7.0f  %16.3f  %17.4f\n',T_fail_trade(j),failIdealTorque(j),failIdealMomentum(j));
end

%% STEP 4 - MARGINS: APPLY TO IDEAL RESULTS ONCE, NEVER TO MARGINED VALUES
% The initial bias and 0.05 Nms are explicit additive operating allowances;
% they are NOT multiplied by inertia uncertainty.  The 10% unused capacity
% acts only once, as rated momentum = operating bound/(1-unusedFrac).
% This simple scalar sum is conservative, NOT a history-based failure proof.
nomIdealT = Tq45(1); nomIdealH = Hq45(1);
nomRatedT = nomIdealT*kInertia*kTorque;
nomRatedH = (nomIdealH*kInertia + biasNms + hDistReserve)/(1-unusedFrac);
failRatedT = failIdealTorque*kInertia*kTorque;
failRatedH = (failIdealMomentum*kInertia + biasNms + hDistReserve)/(1-unusedFrac);

fprintf('\nSTEP 4 | Applied margin philosophy (ONE TIME PER IDEAL CASE)\n');
fprintf('inertia x %.2f; torque-control x %.2f; bias %.3f Nms; ',kInertia,kTorque,biasNms);
fprintf('disturbance placeholder %.3f Nms; usable fraction %.2f\n',hDistReserve,1-unusedFrac);
fprintf('Nominal 45 s quintic: torque %.3f mNm, rated momentum %.4f Nms\n',nomRatedT,nomRatedH);
fprintf('Failed wheel: time(s)  rated torque(mNm)  rated momentum(Nms)\n');
for j=1:nT
    fprintf('             %7.0f  %17.3f  %19.4f\n',T_fail_trade(j),failRatedT(j),failRatedH(j));
end

% 60 s wheel-out is the DESIGN TRADE chosen in prior notes, not a mission spec.
j60 = find(T_fail_trade==60,1);
assert(~isempty(j60),'Include 60 s in T_fail_trade for the adopted trade.');
tScreen = max(nomRatedT,failRatedT(j60));
hScreen = max(nomRatedH,failRatedH(j60));
fprintf('\nSCREENING envelope (nominal 45 s and failed 60 s):\n');
fprintf(' torque >= %.3f mNm; rated momentum >= %.4f Nms\n',tScreen,hScreen);
fprintf('NO extra factors are applied after this max() operation.\n');
fprintf('Do NOT call these final procurement values: torque-speed, environment,\n');
fprintf('failed-wheel detailed dynamics and control are not yet verified.\n');

%% STEP 5 - TIME HISTORIES FOR TRACEABLE EXAMPLE SLEW AXES
% The global worst-axis numbers above are exact for each separate metric.
% Histories below show physical individual-wheel values for one worst-T axis
% (each scenario has its OWN axis). They need not share a common slew axis.
% Include the actual initial bias; no environmental disturbance included.
N = 901;
[tNom,wNom,aNom,thetaNom] = makeProfile(T_nom,angle,'quintic',N);
[uNom, idxNom] = worstAxis(P4*I);
[hNom,tauNom] = histories(P4,liveSet{1},I,A,h0,uNom,wNom,aNom,thetaNom);
checkHistory(hNom,tauNom,A,I,h0,uNom,wNom,aNom);
[tBB,wBB,aBB,thetaBB] = makeProfile(T_nom,angle,'bangbang',N);
[hBB,tauBB] = histories(P4,liveSet{1},I,A,h0,uNom,wBB,aBB,thetaBB);
checkHistory(hBB,tauBB,A,I,h0,uNom,wBB,aBB);

% Choose most demanding FAILED case by exact 45 s torque axis. For the
% symmetric pyramid and fixed profile this also governs at 60 s.
[~,kFailMax] = max(Tq45(2:5)); f = kFailMax; % wheel number 1..4
Pf = Pset{f+1}; livef = liveSet{f+1};
[uFail,idxFailLocal] = worstAxis(Pf*I);
[tFail,wFail,aFail,thetaFail] = makeProfile(60,angle,'quintic',N);
[hFail,tauFail] = histories(Pf,livef,I,A,h0,uFail,wFail,aFail,thetaFail);
checkHistory(hFail,tauFail,A,I,h0,uFail,wFail,aFail);

% Print numerical verification against the exact worst-axis envelope
fprintf('\nSTEP 5 | Selected worst-torque-axis QUINTIC histories (before margins)\n');
fprintf('Nominal axis = [%+.5f %+.5f %+.5f], worst wheel W%d\n',uNom,idxNom);
fprintf(' Nominal history: peak |tau| %.3f mNm, peak |delta-h| %.4f Nms, peak |h| %.4f Nms\n',...
    max(abs(tauNom(:)))*1e3,max(abs(reshape(hNom-h0*ones(1,N),[],1))),max(abs(hNom(:))));
fprintf('W%d failed, axis = [%+.5f %+.5f %+.5f], slew 60 s\n',f,uFail);
fprintf(' Failure history: peak |tau| %.3f mNm, peak |delta-h| %.4f Nms, peak |h| %.4f Nms\n',...
    max(abs(tauFail(:)))*1e3,max(abs(reshape(hFail-h0*ones(1,N),[],1))),max(abs(hFail(:))));
fprintf('History peak |h| INCLUDES bias; scalar margin equation adds bias separately\n');
fprintf('only because it uses the IDEAL delta-h, not the history peak |h|.\n');

figure('Name','Stage 2: bang-bang vs quintic on SAME slew axis');
subplot(2,1,1);
plot(tBB,1e3*tauBB','LineWidth',1.0); grid on;
ylabel('Motor torque (mN m)');
title('Bang-bang: 45 s (same nominal worst-torque axis)');
subplot(2,1,2);
plot(tNom,1e3*tauNom','LineWidth',1.0); grid on;
ylabel('Motor torque (mN m)');xlabel('Time (s)');
title('Quintic: 45 s (same axis, smooth acceleration)');

figure('Name','Stage 2: nominal quintic 45 s wheel histories');
subplot(2,1,1); plot(tNom,1e3*tauNom','LineWidth',1.15); grid on;
ylabel('Motor torque (mN m)');title('Nominal 4 wheels - quintic 45 s, unmargined');
legend('W1','W2','W3','W4','Location','best');
subplot(2,1,2); plot(tNom,hNom','LineWidth',1.15); grid on;
ylabel('Stored momentum (N m s)'); xlabel('Time (s)');
legend('W1','W2','W3','W4','Location','best');

figure('Name','Stage 2: degraded wheel-out quintic 60 s histories');
subplot(2,1,1); plot(tFail,1e3*tauFail','LineWidth',1.15); grid on;
ylabel('Motor torque (mN m)'); title(sprintf('W%d coasting - quintic 60 s, unmargined',f));
legend('W1','W2','W3','W4','Location','best');
subplot(2,1,2); plot(tFail,hFail','LineWidth',1.15); grid on;
ylabel('Stored momentum (N m s)');xlabel('Time (s)');
legend('W1','W2','W3','W4','Location','best');

% STEP 6 - a compact, auditable CSV for the README
scenario = {'Nominal 45 s';'Fail 45 s';'Fail 60 s';'Fail 75 s';'Fail 90 s'};
ideal_T = [nomIdealT;failIdealTorque];
ideal_dH = [nomIdealH;failIdealMomentum];
rated_T = [nomRatedT;failRatedT];
rated_H = [nomRatedH;failRatedH];
resultTable = table(scenario,ideal_T,ideal_dH,rated_T,rated_H,...
    'VariableNames',{'Scenario','IdealTorque_mNm','IdealDeltaH_Nms',...
                     'ScreenTorque_mNm','ScreenMomentum_Nms'});
writetable(resultTable,'stage2_traceable_results.csv');
fprintf('\nSaved stage2_traceable_results.csv (each margin appears exactly once).\n');

%% Local functions
function printCases(torque,momentum)
for f=0:4
    if f==0, name='4 wheels';else, name=sprintf('Fail W%d',f);end
    fprintf(' %-8s : wheel torque %7.3f mNm; delta-h %7.4f Nms\n',...
        name,torque(f+1),momentum(f+1));
end
end

function [t,w,alpha,theta] = makeProfile(T,angle,kind,N)
t=linspace(0,T,N); s=t/T;
switch lower(kind)
case 'quintic'
    theta=angle*(10*s.^3-15*s.^4+6*s.^5);
    w=angle/T*(30*s.^2-60*s.^3+30*s.^4);
    alpha=angle/T^2*(60*s-180*s.^2+120*s.^3);
case 'bangbang'
    a=4*angle/T^2; w=zeros(size(t));theta=w;alpha=w;
    left=t<=T/2;
    w(left)=a*t(left);theta(left)=0.5*a*t(left).^2;alpha(left)=a;
    q=t(~left)-T/2;
    w(~left)=a*(T/2-q);
    theta(~left)=angle/2+a*(T/2)*q-0.5*a*q.^2;
    alpha(~left)=-a;
otherwise
    error('Unknown profile.');
end
end

function [u,wheelIdx]=worstAxis(M)
rowlength=sqrt(sum(M.^2,2));
[~,wheelIdx]=max(rowlength);
u=M(wheelIdx,:)'/norm(M(wheelIdx,:));
end

function [h,tau] = histories(P,live,I,A,h0,u,w,alpha,theta)
% General angular momentum conservation with inertial H initially equal to
% body H0=A*h0; holds even if a wheel is failed, fixed at initial speed.
% Formula in the rotating body frame: H_total(t) = Rot(-theta*u)*H0.
N=numel(w);h=repmat(h0,1,N);tau=zeros(4,N);H0=A*h0;
for k=1:N
   Ht=rotateAxis(u,-theta(k))*H0;
   deltaH=Ht-H0-I*u*w(k);
   h(live,k)=h0(live)+P*deltaH;
   Hdot=-cross(u*w(k),Ht)-I*u*alpha(k);
   tau(live,k)=P*Hdot;
end
end

function checkHistory(h,tau,A,I,h0,u,w,alpha)
H0=A*h0;N=numel(w);res=0;
for k=1:N
    residual=I*u*alpha(k)+cross(u*w(k),I*u*w(k)+A*h(:,k))+A*tau(:,k);
    res=max(res,norm(residual));
end
assert(res<1e-9,'Euler residual too large.');
if norm(H0)<1e-10
    verify = I*u*w + A*h;
    assert(max(abs(verify(:)))<1e-8,'Momentum balance failed.');
end
end

function R=rotateAxis(u,x)
K=[0 -u(3) u(2);u(3) 0 -u(1);-u(2) u(1) 0];
R=eye(3)+sin(x)*K+(1-cos(x))*K^2;
end
