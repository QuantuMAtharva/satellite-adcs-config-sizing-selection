%% STAGE 3B - Preliminary Magnetorquer Sizing

I = [9.80  0.15 -0.10;
    0.15 11.20  0.20;
    -0.10 0.20  7.60];

B = 30e-6;              % Representative magnetic field [T]
eta = 0.5;              % Assumed effective torque fraction
Hdump = 0.05;           % Illustrative momentum to unload [Nms]
tdump = 30*60;          % Unloading duration [s]

% Momentum unloading
Tdump = Hdump/tdump;
mRequired = Tdump/(eta*B);

fprintf('Unloading dipole = %.2f A.m^2\n',mRequired);

% Separation tip-off (3 deg/s per body axis)
w0 = deg2rad([3;3;3]);
Htip = norm(I*w0);

% Candidate magnetic dipoles
mCandidates = [2 3 5];  % A.m^2

fprintf('Initial tip-off H = %.3f Nms\n',Htip);

for m = mCandidates
    Tmag = eta*m*B;
    tDetumble = Htip/Tmag;

    fprintf('m = %.1f Am^2: t = %.2f hours\n', ...
        m,tDetumble/3600);
end
