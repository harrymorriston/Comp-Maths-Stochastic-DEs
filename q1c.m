%Q1C  Strong convergence when there is NO exact solution (reference solution)
%
% Solves dX = (X - X^3) dt + g(X) dW, X(0) = Xzero, T = 1, with
%   case 1: g = c*X  (multiplicative noise), c = 1, Xzero = 1
%   case 2: g = c    (additive noise),       c = 1, Xzero = 0.5
% Discretized Brownian path has dt = 2^(-14).  The reference solution is
% Milstein with Dt = dt.  EM and Milstein use steps R*dt, R = 2^5,...,2^10,
% on the SAME Brownian path.  Code is vectorized over M = 500 paths.
rng(3)
T = 1; N = 2^14; dt = T/N; M = 500; cc = 1;
Xzero = [1, 0.5];
R = 2.^(5:10); P = numel(R); Dt_vals = R*dt;
dW = sqrt(dt)*randn(M,N);
err = zeros(2,2,P); ci = zeros(2,2,P);     % (case, method, stepsize)
for icase = 1:2
    if icase == 1, 
        g = @(x) cc*x;               gd = cc;   % g and g'
    else           
        g = @(x) cc*ones(size(x));   gd = 0;  end
    
    Xref = Xzero(icase)*ones(M,1);                          % reference: Milstein, Dt = dt
    
    for j = 1:N
        Xref = Xref + dt*(Xref-Xref.^3) + g(Xref).*dW(:,j) + 0.5*g(Xref)*gd.*(dW(:,j).^2 - dt);
    end

    for p = 1:P
        Dt = R(p)*dt; L = N/R(p);
        Xem = Xzero(icase)*ones(M,1); Xmil = Xem;
        for j = 1:L
            Winc = sum(dW(:,R(p)*(j-1)+1:R(p)*j),2);
            Xem  = Xem  + Dt*(Xem-Xem.^3)   + g(Xem).*Winc;
            Xmil = Xmil + Dt*(Xmil-Xmil.^3) + g(Xmil).*Winc + 0.5*g(Xmil)*gd.*(Winc.^2 - Dt);
        end
        e1 = abs(Xem-Xref); e2 = abs(Xmil-Xref);
        err(icase,1,p) = mean(e1); ci(icase,1,p) = 1.96*std(e1)/sqrt(M);
        err(icase,2,p) = mean(e2); ci(icase,2,p) = 1.96*std(e2)/sqrt(M);
    end
end
% Least squares fits of error = C*Dt^q:
A = [ones(P,1), log(Dt_vals)'];
q = zeros(2,2);
for icase = 1:2
    for m = 1:2
        sol = A\log(squeeze(err(icase,m,:))); q(icase,m) = sol(2);
    end
end
% rows: multiplicative, additive;  columns: EM, Milstein
maxdiff_additive = max(abs(err(2,1,:)-err(2,2,:)));   % EM = Milstein when g' = 0
errorbar(Dt_vals,squeeze(err(1,1,:))',squeeze(ci(1,1,:))','bo-'), hold on    % multiplicative, EM
errorbar(Dt_vals,squeeze(err(1,2,:))',squeeze(ci(1,2,:))','rs-')             % multiplicative, Milstein
errorbar(Dt_vals,squeeze(err(2,1,:))',squeeze(ci(2,1,:))','k^-')             % additive, EM = Milstein
set(gca,'XScale','log','YScale','log'), hold off
xlabel('\Delta t'), ylabel('Sample average of | X_{ref}(T) - X_L |')
legend('mult. EM','mult. Milstein','additive EM = Milstein','Location','southeast')
title('Strong error, $f = X - X^3$, $M = 500$', 'Interpreter', 'latex')
save('q1c.mat','Dt_vals','err','ci','q')
print('-dpng', '-r300', sprintf('Q1_C.png'))
