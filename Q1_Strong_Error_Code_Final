% Q1A  Strong convergence of EM and Milstein on geometric Brownian motion
%
% Solves dX = lambda*X dt + mu*X dW, X(0) = Xzero, where lambda = 2, mu = 1
% and Xzero = 1.  The exact solution is known, so we can measure
% E|X(T) - X_L| directly.
%
% Discretized Brownian paths over [0,1] have dt = 2^(-12).
% EM and Milstein use steps R*dt for R = 2, 4, ..., 256 (same Brownian path).
% Code is vectorized over the M sample paths.
rng(1)                                     % fix the random number generator
lambda = 2; mu = 1; Xzero = 1;             % problem parameters
T = 1; N = 2^12; dt = T/N;
M = 200;                                   % number of paths sampled
R = 2.^(1:8); P = numel(R);                % stepsizes are R*dt
Dtvals = R*dt;
dW = sqrt(dt)*randn(M,N);                  % Brownian increments
W = sum(dW,2);                             % W(T) on each path

Xtrue = Xzero*exp((lambda-0.5*mu^2)*T + mu*W);   % exact solution at t = T

X_err = zeros(M,P,2);                       % errors: path, stepsize, method (1=EM, 2=Milstein)
for p = 1:P
    Dt = R(p)*dt; L = N/R(p);              % L steps of size Dt
    X_em = Xzero*ones(M,1); X_mil = X_em;
    for j = 1:L
        Winc = sum(dW(:,R(p)*(j-1)+1:R(p)*j),2);          % coarse Brownian increment
        X_em  = X_em  + Dt*lambda*X_em  + mu*X_em.*Winc;      % Euler-Maruyama
        X_mil = X_mil + Dt*lambda*X_mil + mu*X_mil.*Winc ...
            + 0.5*mu^2*X_mil.*(Winc.^2 - Dt);      % Milstein (g*g' = mu^2*X)
    end
    X_err(:,p,1) = abs(X_em  - Xtrue);
    X_err(:,p,2) = abs(X_mil - Xtrue);
end
em_err  = mean(X_err(:,:,1)); 
mi_err = mean(X_err(:,:,2));     % sample averages
em_ci   = 1.96*std(X_err(:,:,1))/sqrt(M);                    % 95% confidence half-widths
mi_ci   = 1.96*std(X_err(:,:,2))/sqrt(M);
% Least squares fit of error = C*Dt^q:
A = [ones(P,1), log(Dtvals)'];
sol = A\log(em_err)';  q_EM  = sol(2)        % should be close to 1/2
sol = A\log(mi_err)';  q_Mil = sol(2)        % should be close to 1
set(groot,'DefaultAxesFontSize',21,'DefaultTextFontSize',21,'DefaultLegendFontSize',21)
errorbar(Dtvals,em_err,em_ci,'bo-'); hold on
errorbar(Dtvals,mi_err,mi_ci,'rs-')
loglog(Dtvals,em_err,'b*-',Dtvals,mi_err,'rs-',Dtvals,Dtvals.^0.5,'b--',Dtvals,Dtvals,'r--')
set(gca,'XScale','log','YScale','log'), hold off
xlabel('\Delta t'), ylabel('Sample avg. of | X(T) - X_L |')
legend('EM', 'Milstein', 'Reference: slope = 1/2', 'Reference: slope = 1', 'Location', 'southeast')
title('Strong error, GBM, $M = 200$ paths', 'Interpreter', 'latex')
save('q1a.mat','Dtvals','em_err','mi_err','em_ci','mi_ci','q_EM','q_Mil')
print('-dpng', '-r300', sprintf('Q1_A.png'))
