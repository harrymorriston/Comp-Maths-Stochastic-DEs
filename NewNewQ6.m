figure
cs = [1.2, 1.6];

cols = [
    %0.00 0.00 0.80  % Dark Blue
    0.00 0.70 0.70  % Cyan
    1 0.50 0.00  % Red
    ];

op_cols = [
    0.00 0.70 0.70 0.1  % Dark Blue
    1 0.50 0.00 0.5  % Red
    ];

x_max = 1000
T = linspace(0, x_max, 25000);
dT = max(T)/max(size(T));
s = 7
rng(s);

init = 2

e = exp(1)
s_plus = @(t, X0)(1./(sqrt(1+((1/X0^2)-1).*(e.^(-2*t)))));
%plot(T, s_plus(T, 2), "Color","black", "LineWidth",2)

hold on 



% plot(T, ones(size(T)), "--", "Color","black")
% plot(T, zeros(size(T)), "--", "Color","black")
% plot(T, -ones(size(T)), "--", "Color","black")

num_seed = 1;

path_blue = zeros(num_seed, max(size(T)));
path_red = zeros(num_seed, max(size(T)));

plotted = 0
for seed = 1:num_seed
    rng(seed);
    for c_index = 1:2
        c = cs(c_index);
        f = @(x)(x-x.^3);
        g = @(x)(c*x);
        X_plus = zeros(size(T));
        X_plus(1) = init;
    
        X_t_plus = X_plus(1);
        for t = 2:max(size(T))
            X_t_plus = X_t_plus + f(X_t_plus)*dT + g(X_t_plus)*sqrt(dT)*randn(1);
            X_plus(t) = X_t_plus;
        end
        X1 = X_plus;
        T1 = T;
        if plotted == 0 && min(X1) < -0.5 && min(X1) > -1
            plotted = 1
            plot(T1, X1, "LineWidth",0.5,"Color",op_cols(c_index, :))
        end
        if c_index == 1
            path_blue(seed, :) = X1;
        else
            path_red(seed, :) = X1;
        end
    end
end

average_blue = sum(path_blue)./num_seed
average_red = sum(path_red)./num_seed

% a = []
% for c_index = 1:2
%     rng(s)
%     c = cs(c_index);
%     f = @(x)(x-x.^3);
%     g = @(x)(c*x);
%     X_plus = zeros(size(T));
%     X_plus(1) = init;
% 
%     X_t_plus = X_plus(1);
%     for t = 2:max(size(T))
%         X_t_plus = X_t_plus + f(X_t_plus)*dT + g(X_t_plus)*sqrt(dT)*randn(1);
%         X_plus(t) = X_t_plus;
%     end
%     X1 = X_plus;
%     T1 = T;
%     a(c_index) = plot(T1, X1, "LineWidth",1.3,"Color",cols(c_index, :), "displayname", "c = " + cs(c_index));
% end

m1 = plot(T, average_blue, "--", "LineWidth",1.5, "Color", "black")
m2 = plot(T, average_red, "--", "LineWidth",1.5, "Color", "black")

%f= gcf;
%f.Position = [0, 0, 800, 200];
ax = gca;
ax.YAxisLocation = 'origin';
ylim([-1, 3])
xlim([0, x_max])
set(gca,'fontsize', 24);
ax = gca;
ax.TightInset;
xlabel("t", "Interpreter","latex")
ylabel("X(t)", "Interpreter","latex")
legend(a, "Numcolumns", 2, "Interpreter","latex")

