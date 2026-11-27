%-------------------functions and initial conditions
theta = 1;
f = @(x)-theta*x;
c = 0.5;
g = @(x)c;

%no. walkers
M = 500;
%end time
t1 = 500;

%preallocate
maxerrX = zeros(1, 5);
dts = zeros(1, 5);

%-------------------find "true" solution - low delta t
%no. timesteps
N1 = 5000;
%timestep
dt1 = t1/N1;
%timeline
T1 = 0:dt1:t1;

X1 = zeros(M, N1+1);
%X0 initial condition
X1(:,1) = 0; 
%generate normal random numbers
eps1 = randn(M, N1);

for i = 1:1:M 
    for j = 2:1:N1+1  
        X1(i,j) = X1(i,j-1) + f(X1(i, j-1))*dt1 + g(X1(i,j-1))*sqrt(dt1)*eps1(i, j-1); 
    end 
end

muX1 = sum(X1, 1)./M;

for h = 1:1:15
    %--------------------discretisation
    dttemp = 2+(h-8)/100;
    N = round(t1/dttemp);
    dt = t1/N;
    T = 0:dt:t1;

    dts(h) = dt;
        
    %initialise solution X
    X = zeros(M, N+1);
    %X0 initial condition
    X(:,1) = 0; 
    %generate normal random numbers
    eps = randn(M, N);
    
    %--------------------find solution X
    for i = 1:1:M %for each walker
        for j = 2:1:N+1 %then go through its walk 
            %update x
            X(i,j) = X(i,j-1) + f(X(i, j-1))*dt + g(X(i,j-1))*sqrt(dt)*eps(i, j-1); 
        end 
    end
    
    % -------------------stats calculations
    % means
    muX = sum(X, 1)./M;
    errX = zeros(1, N+1);
    for i = 1:N+1
        j = min(N1 + 1, max(1, round((i - 1) * N1 / N) + 1));
        errX(i) = abs(muX1(j) - muX(i));
    end

    maxerrX(h) = max(errX);
end
figure;
semilogy(dts, maxerrX, 'LineWidth',1.5); hold on;
title("Error Convergence");
xlabel('\Delta t');
ylabel('Maximum Global Error');
grid on;
hold off;