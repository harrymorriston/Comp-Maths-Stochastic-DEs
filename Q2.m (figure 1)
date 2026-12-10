theta = 1;
c = 0.5;
dt = 0.01;
T = 8;
N = round(T/dt);

X = zeros(1, N+1);
X(1) = 2;


Y = zeros(1, N+1);
Y(1) = 2;

t = 0:dt:T

sims = 5000;
end_sol = zeros(sims, 1);


hold on
for i = 1:sims
    rng(i);
    for n = 1:N
        dW = sqrt(dt)*randn;
        X(n+1) = X(n) - theta*X(n)*dt + c*dW; 
    end
    end_sol(i) = X(end);
    if mod(i, 50) == 0
    plot(t, X, 'Color', [0 0.5 0.8 0.1], "LineWidth",0.1)
    end
end
plot(t, X, 'Color', [0 0 1], "LineWidth",1)

rng(5)

for n = 1:N
    dW = sqrt(dt)*randn;
    Y(n+1) = Y(n) + c*dW;                  
end



plot(t, Y, 'r', "LineWidth",1)
%legend('f = -\theta X (bowl)', 'f = 0 (flat table)')

plot(t, 2*ones(size(t)), "--", "Color","Black", "Linewidth",1.5)
e = exp(1)
f = @(x)(2.*e.^(-theta.*x))
plot(t, f(t), "--", "Color","Black", "Linewidth",1.5)


[counts,edges] = histcounts(end_sol,20);
centres = (edges(1:end-1)+edges(2:end))/2;

width = 1.5;   
counts = counts/(max(counts))*width + T;      
                 

b = barh(centres,counts,'BaseValue',T,'FaceColor',[0 0.5 0.8],'EdgeColor','black');

xlim([0 T+width*1.2])
b.BarWidth = 1;

mean = e^(-T*theta)
var = c^2/(2*theta)

function y = normalpdf(x, mu, var)
y = exp(-(x - mu).^2 ./ (2*var)) ./ sqrt(2*pi*var);
end

vert = -2:0.01:4
plot(T+normalpdf(vert, mean, var)*width, vert, "Linewidth",1.5, "Color","Blue")

xticks([0, 2, 4, 6, 8])
ylabel("X(t)", "Interpreter","Latex")
xlabel("t", "Interpreter","Latex")
set(gca, "Fontsize", 24)
