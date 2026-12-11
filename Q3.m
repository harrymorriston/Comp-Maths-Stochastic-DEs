%Graph 1
figure
hold on

textheight = [0.8, 1.35, 1.9, 3.6]
colour = [
    0.000 0.000 1.000 
    0.000 0.900 0.000  
    1.000 0.000 0.000  
    ];

thetas = [4, 2, 4, 2];
cs = [1, 1, 3, 3];

T = 40;
init = 2;

xmin = 0.001;      
xmax = 1.5;

num_t = 100;
sims = 10000;

colindex = 1
for j = [1.8, 2, 2.2]
    theta = 1
    c = 0.5
    f = @(x)(-theta*x)
    g = @(x)(c)

    dt = j;

    N = round(T/dt);
    time = 0:dt:T;

    solution = zeros(sims, length(time));
    solution(:, 1) = 2*ones(sims, 1);
    for timestep = 2:length(time)
        Xold = solution(:,timestep-1);

        solution(:,timestep) = Xold + f(Xold)*dt + g(Xold)*sqrt(dt).*randn(sims,1);
    end
    solution = solution.^2;
    expected_sqare_solution = sum(solution)./sims;
    plot(time, expected_sqare_solution, "LineWidth",2, "Color",colour(colindex, :))
    colindex = colindex + 1;
end
xlim([0, T])
ylim([0, 45])
set(gca, "fontsize", 28)

xlabel('$t$', "Interpreter","latex")
ylabel('$E[X^2]$', "Interpreter","latex")
legend("$\Delta t = 1.8$", "$\Delta t = 2.0$", "$\Delta t = 2.2$", "Interpreter", "latex")



