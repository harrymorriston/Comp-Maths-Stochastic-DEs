figure
cs = [0.2, 0.6, 1];

cols = [
    0.00 0.00 0.80  % Dark Blue
    0.00 0.70 0.70  % Cyan
    0.80 0.00 0.00  % Red
    ];

x_max = 10
T = linspace(0, x_max, 200);
dT = max(T)/max(size(T));
s = 2
rng(s);

init = 2

e = exp(1)
s_plus = @(t, X0)(1./(sqrt(1+((1/X0^2)-1).*(e.^(-2*t)))));
plot(T, s_plus(T, 2), "Color","black", "LineWidth",2)

hold on 

plot(T, ones(size(T)), "--", "Color","black")
plot(T, zeros(size(T)), "--", "Color","black")
plot(T, -ones(size(T)), "--", "Color","black")

for c_index = 1:3
    rng(s)
    c = cs(c_index)
    f = @(x)(x-x.^3);
    g = @(x)(c);
    X_plus = zeros(size(T));
    X_plus(1) = init;

    X_t_plus = X_plus(1);
    for t = 2:max(size(T))
        X_t_plus = X_t_plus + f(X_t_plus)*dT + g(X_t_plus)*sqrt(dT)*randn(1);
        X_plus(t) = X_t_plus;
    end
    X1 = X_plus;
    T1 = T;
    plot(T1, X1, "LineWidth",2,"Color",cols(c_index, :))
    ax = gca;
    ax.YAxisLocation = 'origin';
    ylim([-2.2, 2.2])
    xlim([0, x_max])
    set(gca,'fontsize', 24);
    ax = gca;
    ax.TightInset;
    xlabel("t", "Interpreter","latex")
    ylabel("X(t)", "Interpreter","latex")
end

%f= gcf;
%f.Position = [0, 0, 800, 200];
legend("$c=0","", "", "","$c=$" + cs(1), "$c=$" + cs(2), "$c=$" + cs(3), "Interpreter","Latex", "Numcolumns", 4)

$
