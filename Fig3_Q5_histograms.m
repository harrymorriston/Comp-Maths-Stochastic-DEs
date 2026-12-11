cs = [0.5, 1];
x_inits = [2, -2];
sims = 5000;
bins = 41;
t_max = 1000;
Num_times = 10*t_max;
T = linspace(0, t_max, Num_times);
dT = T(2)-T(1);
rng("default")



hists = zeros(4, bins);
n = 1;
index = 1;

tiledlayout(1,2,'TileSpacing','compact','Padding','compact')

for q = 1:2
    x_init = x_inits(q);

    for c = cs

        f = @(x)(x-x.^3);
        g = @(x)(c);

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

        max(abs(end_points(:)))

        if c == cs(1)
            xmax = 2.1;
        else
            xmax = 3.1;
        end

        edges = linspace(-xmax,xmax,bins+1);
        bin_centres = (edges(1:end-1)+edges(2:end))/2;

        p = @(x)(exp((x.^2-0.5*x.^4)/c^2));
        k = integral(p, -Inf, Inf);

        N = length(end_points(end,:));
        bin_width = edges(2)-edges(1);

        [counts, edges] = histcounts(end_points(end,:),edges);

        hists(index, :) = counts;
        index = index + 1;

        if x_init == 2
            nexttile
            histogram(end_points(end,:),edges)
            hold on

            plot_x = linspace(-xmax, xmax, 1000);
            plot(plot_x, N*bin_width*p(plot_x)/k, 'LineWidth',2)

            xlim([-xmax, xmax])
        end

        xlabel('$X$',"Interpreter","latex")
        ylabel('Observations')

        set(gca,'fontsize',14)

        %title("Observations for c = " + c + " when {\it X(t)} = " + x_init, "FontSize",13)

        ylim([0,375])

    end
end

f = gcf;
f.Position = [0,0,500,200];



edge_ignore = 10;
E1 = (hists(1,:) + hists(3,:))/2;
O1 = hists(1,:);
O2 = hists(3,:);

E_test  = E1(edge_ignore+1:end-edge_ignore);
O1_test = O1(edge_ignore+1:end-edge_ignore);
O2_test = O2(edge_ignore+1:end-edge_ignore);

chi = sum((O1_test-E_test).^2 ./ E_test) + ...
    sum((O2_test-E_test).^2 ./ E_test)

degreesoffreedom = (bins)-1


E1 = (hists(2,:) + hists(4,:))/2;
O1 = hists(2,:);
O2 = hists(4,:);

E_test  = E1(edge_ignore+1:end-edge_ignore);
O1_test = O1(edge_ignore+1:end-edge_ignore);
O2_test = O2(edge_ignore+1:end-edge_ignore);

chi = sum((O1_test-E_test).^2 ./ E_test) + ...
    sum((O2_test-E_test).^2 ./ E_test)

degreesoffreedom = (bins)-1
