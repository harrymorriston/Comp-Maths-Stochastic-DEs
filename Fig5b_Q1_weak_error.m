rng(1)

c = 1;
Xzero = 1;
T = 1;
M = 10000;

dts = [0.0005, 0.001, 0.002, 0.004, 0.008, ...
    0.01, 0.02, 0.04, 0.05, 0.1];
P = length(dts);

X_err = zeros(P,2);

% Brownian path used for ALL simulations
Dt_fine = 1e-5;
L_fine = round(T/Dt_fine);
Dt_fine = T/L_fine;

Winc_fine = sqrt(Dt_fine)*randn(M,L_fine);

% Approximate true solution using fine-grid Milstein
X_true = Xzero*ones(M,1);

for j = 1:L_fine
    dW = Winc_fine(:,j);

    X_true = X_true ...
        + (X_true-X_true.^3)*Dt_fine ...
        + c*X_true.*dW ...
        + 0.5*c^2*X_true.*(dW.^2-Dt_fine);
end

% Reference expectation
E_true = mean(X_true);

% EM and Milstein simulations
for p = 1:P

    Dt = dts(p);
    L = round(T/Dt);
    R = round(Dt/Dt_fine);

    X_em  = Xzero*ones(M,1);
    X_mil = Xzero*ones(M,1);

    for j = 1:L

        dW = sum(Winc_fine(:,R*(j-1)+1:R*j),2);

        % Euler-Maruyama
        X_em = X_em ...
            + (X_em-X_em.^3)*Dt ...
            + c*X_em.*dW;

        % Milstein
        X_mil = X_mil ...
            + (X_mil-X_mil.^3)*Dt ...
            + c*X_mil.*dW ...
            + 0.5*c^2*X_mil.*(dW.^2-Dt);

    end

    % Weak errors: difference between expectations
    X_err(p,1) = abs(mean(X_em)-E_true);
    X_err(p,2) = abs(mean(X_mil)-E_true);

end

% Mean weak errors
em_err = X_err(:,1);
mi_err = X_err(:,2);

% Least squares fit: error = C*Dt^q
Dtvals = dts(:);

A = [ones(P,1), log(Dtvals)];

sol = A\log(em_err);
q_EM = sol(2)

sol = A\log(mi_err);
q_Mil = sol(2)

% Plot

figure
loglog(Dtvals,em_err,'b.-',...
        Dtvals,mi_err,'r.-',...
        Dtvals,Dtvals,'b--',...
        Dtvals,Dtvals*0.15,'r--',...
        'MarkerSize',20, "LineWidth",2)

xlabel('$\Delta t$', "Interpreter","latex")
ylabel('$|E[X(T)]-E[X_N]|$', "Interpreter","latex")

legend('Euler-Maruyama','Milstein',...
    '',...
    '',...
    'Location','southeast', "Interpreter","latex")

ylim([10^-4, 0.2])

em_grad = polyfit(log(Dtvals(1:end-1)),log(em_err(1:end-1)),1);
mi_grad = polyfit(log(Dtvals(1:end-1)),log(mi_err(1:end-1)),1);

em_grad(1)
mi_grad(1)

set(gca, "fontsize", 28)
xticks([10^-3 10^-2 10^-1])
yticks([10^-4 10^-3 10^-2, 10^-1])

em_fit = polyval(em_grad, log(Dtvals(1:end-1)));
mi_fit = polyval(mi_grad, log(Dtvals(1:end-1)));

em_deviation = mean(abs(log(em_err(1:end-1)) - em_fit))
mi_deviation = mean(abs(log(mi_err(1:end-1)) - mi_fit))
