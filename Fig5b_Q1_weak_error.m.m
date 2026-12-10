% Q1B  Weak convergence of EM on geometric Brownian motion: few versus many paths
%
% Solves dX = lambda*X dt + mu*X dW, X(0) = Xzero, lambda = 2, mu = 1, Xzero = 1.
% Weak error: | E(X(T)) - sample average of X_L |, with E(X(T)) = exp(lambda*T).
% EM uses steps 2^(-2),...,2^(-8).  Different paths are used for each stepsize
% (allowed, since only averages matter).  Two sample sizes: M = 100 and M = 10^6.
% For EM applied to this SDE, E(X_L) = Xzero*(1+lambda*Dt)^L is known exactly,
% so we can also plot the true bias o
rng(2)
lambda = 2; mu = 1; Xzero = 1; T = 1;
M_s = [100, 1e6];                           % sample sizes
Dt_vals = 2.^(-(2:8)); P = numel(Dt_vals);
X_em = zeros(2,P); half = zeros(2,P);
for m = 1:2
    M = M_s(m);
    for p = 1:P
        Dt = Dt_vals(p); L = round(T/Dt);   % L Euler steps of size Dt
        Xtemp = Xzero*ones(M,1);
        for j = 1:L
            Winc = sqrt(Dt)*randn(M,1);
            Xtemp = Xtemp + Dt*lambda*Xtemp + mu*Xtemp.*Winc;
        end
        X_em(m,p)  = mean(Xtemp);
        half(m,p) = 1.96*std(Xtemp)/sqrt(M);   % 95% sampling error of the average
    end
end
Xerr = abs(X_em - exp(lambda*T));           % observed weak errors
bias = abs(Xzero*(1+lambda*Dt_vals).^(T./Dt_vals) - exp(lambda*T));   % exact EM bias
% Least squares fit of the exact bias: error = C*Dt^q:
A = [ones(P,1), log(Dt_vals)'];
set(groot,'DefaultAxesFontSize',21,'DefaultTextFontSize',21,'DefaultLegendFontSize',21)
sol = A\log(bias)';  qbias = sol(2)
half(:,end)
figure
loglog(Dt_vals,bias,'k-'), hold on
loglog(Dt_vals,Xerr(1,:),'rs')
loglog(Dt_vals,Xerr(2,:),'b*')
loglog(Dt_vals,Dt_vals,'k--')
x1 = xlim;
loglog(x1,half(2,end)*[1 1],'b--')
loglog(x1,half(1,end)*[1 1],'r--'), xlim(x1); hold off
xlabel('\Delta t'), ylabel('| E(X(T)) - Smpl. avg. of X_L |')
legend('exact EM bias','M = 100','M = 10^6','Reference: slope = 1','95% noise, M = 10^6','95% noise, M = 100','Location','southeast')
title('EM weak error, GBM')
save('q1b.mat','Dt_vals','Xerr','half','bias','qbias')
print('-dpng', '-r300', sprintf('Q1_B.png'))
