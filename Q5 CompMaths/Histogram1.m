cs = [0.5, 1];
x_inits = [0.5, 2];

sims = 5000;
bins = 51;

t_max = 2500;
Num_times = 12*t_max;

T = linspace(0, t_max, Num_times);
dT = T(2)-T(1);

rng("default")


n = 1;
tiledlayout(2,2,'TileSpacing','compact','Padding','compact')
for q = 1:2
    x_init = x_inits(q)
    for c = cs
        f = @(x)(x-x.^3);
        g = @(x)(c);
        nexttile
        n = n + 1;
        end_points = zeros(Num_times, sims);
        for i = 1:sims
            X_plus = zeros(size(T));
            X_plus(1) = x_init;
        
            X_t_plus = X_plus(1);
            for t = 2:max(size(T))
                X_t_plus = X_t_plus + f(X_t_plus)*dT + g(X_t_plus)*sqrt(dT)*randn(1);
                X_plus(t) = X_t_plus;
            end
            X1 = X_plus;
            end_points(:, i) = X1;
        end   
        
        end_points = end_points(2:end, :);
        xmax = max(abs(end_points(:)));
        edges = linspace(-xmax,xmax,bins+1);
        bin_centres = (edges(1:end-1)+edges(2:end))/2;
        
        
        histogram(end_points(end,:),edges)
        hold on
        
        p = @(x)(exp((x.^2-0.5*x.^4)/c^2))
        k = integral(p, -Inf, Inf)
        
        N = length(end_points(end,:));
        bin_width = edges(2)-edges(1);
        plot_x = linspace(-xmax, xmax, 1000);
        plot(plot_x, N*bin_width*p(plot_x)/k, 'LineWidth',2)
        
        xlabel('$X$', "Interpreter","latex")
        ylabel('Observations')
        set(gca,'fontsize', 14);
        title("Observations for c = " + c + " when {\it X(t)} = " + x_init, "FontSize",13)
        
        ylim([0, 300])
        
    end
end
f= gcf;
f.Position = [0, 0, 800, 400];