figure
cs = [0.2, 0.4, 0.6];

cols = [
    0.00 0.00 0.80  % Dark Blue
    0.00 0.45 1.00  % Blue
    0.00 0.70 0.70  % Cyan
    0.00 0.60 0.00  % Green
    0.90 0.50 0.00  % Orange
    0.80 0.00 0.00  % Red
    0.50 0.00 0.50  % Purple
    ];

x_max = 10
T = linspace(0, x_max, 500);
dT = max(T)/max(size(T));
s = 7
rng(s);

init = [2, 1, 0.5, 0, -0.5, -1, -2]

tiledlayout(1,3,'TileSpacing','compact','Padding','compact')
for c_index = 1:3
    rng(s)
    c = cs(c_index)
    f = @(x)(x-x.^3);
    g = @(x)(c);
    nexttile
    hold on
    for i = 1:length(init)
        X_plus = zeros(size(T));
        X_plus(1) = init(i);

        X_t_plus = X_plus(1);
        for t = 2:max(size(T))
            X_t_plus = X_t_plus + f(X_t_plus)*dT + g(X_t_plus)*sqrt(dT)*randn(1);
            X_plus(t) = X_t_plus;
        end
        X1 = X_plus;
        T1 = T;
        plot(T1, X1, "LineWidth",0.8,"Color",cols(i, :))
    end
    ax = gca;
    ax.YAxisLocation = 'origin';
    ylim([-2.2, 2.2])
    xlim([0, x_max])
    title("Solution for c = " + c)
    set(gca,'fontsize', 12);
    ax = gca;
    ax.TightInset;
    xlabel("t", "Interpreter","latex")
    ylabel("X(t)", "Interpreter","latex")
end
f= gcf;
f.Position = [0, 0, 800, 200];

