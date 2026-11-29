%Q6  Multiplicative noise  dX = (X - X^3) dt + c*X dW,  same set-up as the Q5 experiments
%
% Same initial conditions as q5: X(0) = -2,-1,-1/2,0,1/2,1,2 and same constant seed
% EM with Dt = 0.004.  c = 0.2, 0.3, 0.4, 0.5 (as in Q5) plus c = 1.0 and 1.8 (larger noise).
% (a) one realisation of the noise: the 7 solutions on [0,20], for multiplicative noise and,
%     with the SAME random numbers, for additive noise g = c (the Q5 model);
% (b) mean of M = 5000 simulations for each initial condition, on [0,20].
rng(1)
Dt = 0.004; X0 = [-2 -1 -0.5 0 0.5 1 2]'; cvals = [0.2 0.3 0.4 0.5 1.0 1.8]; nc = numel(cvals);
%(a) solutions for one realisation
T = 20; N = T/Dt; t = 0:Dt:T; dW = sqrt(Dt)*randn(1,N);
Xmul = zeros(7,N+1,nc); Xadd = Xmul;
for k = 1:nc
    c = cvals(k); Xm = X0; Xa = X0; Xmul(:,1,k) = Xm; Xadd(:,1,k) = Xa;
    for j = 1:N
        Xm = Xm + Dt*(Xm - Xm.^3) + c*Xm*dW(j);          % multiplicative noise
        Xa = Xa + Dt*(Xa - Xa.^3) + c*dW(j);             % additive noise (Q5)
        Xmul(:,j+1,k) = Xm; Xadd(:,j+1,k) = Xa;
    end
end
% how many of the 6 solutions with X(0) ~= 0 ever change sign?  (and does X(0) = 0 stay at 0?)
for k = 1:nc
    for i = [1 2 3 5 6 7]
        chM(i,k) = any(sign(Xmul(i,:,k)) ~= sign(X0(i)));
        chA(i,k) = any(sign(Xadd(i,:,k)) ~= sign(X0(i)));
    end
    zeroStays(k) = all(Xmul(4,:,k) == 0);
end
signchanges_multiplicative = sum(chM);          % per value of c
signchanges_additive       = sum(chA);
zeroStays;
%(b) mean of M simulations
M = 5000; Tm = 20; Nm = Tm/Dt; rec = 125; tm = 0:rec*Dt:Tm;   % record every 0.5 time units
Mean = zeros(7,numel(tm),nc); wrongsign = zeros(7,nc);
for k = 1:nc
    c = cvals(k); X = kron(X0,ones(M,1)); Mean(:,1,k) = X0; wrong = false(size(X));
    for j = 1:Nm
        X = X + Dt*(X - X.^3) + c*X.*(sqrt(Dt)*randn(7*M,1));
        wrong = wrong | (sign(X) ~= kron(sign(X0),ones(M,1)));      % ever changed sign?
        if mod(j,rec) == 0, Mean(:,j/rec+1,k) = mean(reshape(X,M,7),1)'; end
    end
    wrongsign(:,k) = mean(reshape(wrong,M,7),1)';
end
Mfinal = squeeze(Mean(:,end,:));                         % mean at T = 20: rows X(0), columns c
Eabs = zeros(1,nc); EX2 = zeros(1,nc);                   % theory for X(0) > 0 and c^2 < 2
for k = 1:nc
    c = cvals(k);
    if c^2 < 2, Eabs(k) = c*exp(gammaln(1/c^2) - gammaln(1/c^2 - 0.5)); EX2(k) = 1 - c^2/2; end
end
Eabs; EX2;
fractionsignchange = max(wrongsign);                    % largest fraction over the 7 initial conditions
figure
for k = 1:nc
    subplot(2,3,k), plot(t,squeeze(Xmul(:,:,k))')
    title(sprintf('Solution for c = %.1f',cvals(k))), xlabel('t'), ylabel('X(t)'), axis([0 T -2 2])
end
print('-dpng', '-r300', sprintf('Q6_A.png'))
figure
for k = 1:nc
    subplot(2,3,k), plot(tm,squeeze(Mean(:,:,k))'), hold on
    plot([0 Tm],Eabs(k)*[1 1],'k--',[0 Tm],-Eabs(k)*[1 1],'k--'), hold off
    title(sprintf('Mean for c = %.1f',cvals(k))), xlabel('t'), ylabel('Mean of X(t)'), axis([0 Tm -2 2])
end
save('q6b.mat','t','tm','cvals','X0','Xmul','Xadd','Mean','Eabs','EX2','wrongsign')
print('-dpng', '-r300', sprintf('Q6_B.png'))
