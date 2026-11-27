%-------------------discretisation
%no. walkers
M = 5000;
%no. timesteps
N1 = 45;
Ncrit = 50;
N2 = 55;
%end time
t1 = 100;
%timestep
dt1 = t1/N1; 
dtcrit = t1/Ncrit;
dt2 = t1/N2;
%timeline
T1 = 0:dt1:t1;
Tcrit = 0:dtcrit:t1;
T2 = 0:dt2:t1;

%-------------------functions and initial conditions
theta = 1;
f = @(x)-theta*x;
c = 0.5;
g = @(x)c;
%initialise solution X
X1 = zeros(M, N1+1);
X12 = zeros(M, N1+1);
X1abs = zeros(M, N1+1);
Xcrit = zeros(M, Ncrit+1);
Xcrit2 = zeros(M, Ncrit+1);
Xcritabs = zeros(M, Ncrit+1);
X2 = zeros(M, N2+1);
X22 = zeros(M, N2+1);
X2abs = zeros(M, N2+1);
%X0 initial condition
X1(:,1) = 0;
Xcrit(:,1) = 0;
X2(:,1) = 0;
X12(:,1) = 0;
Xcrit2(:,1) = 0;
X22(:,1) = 0;
X1abs(:,1) = 0;
Xcritabs(:,1) = 0;
X2abs(:,1) = 0;
%generate normal random numbers
eps1 = randn(M, N1);
epscrit = randn(M, Ncrit);
eps2 = randn(M, N2);

%--------------------find solution X
for i = 1:1:M %for each walker
    for j = 2:1:N1+1 %then go through its walk 
        %update x
        X1(i,j) = X1(i,j-1) + f(X1(i, j-1))*dt1 + g(X1(i,j-1))*sqrt(dt1)*eps1(i, j-1); 
        X12(i,j) = X1(i,j)^2;
        X1abs(i,j) = abs(X1(i,j));
    end 
    for j = 2:1:Ncrit+1 %then go through its walk 
        %update x
        Xcrit(i,j) = Xcrit(i,j-1) + f(Xcrit(i, j-1))*dtcrit + g(Xcrit(i,j-1))*sqrt(dtcrit)*epscrit(i, j-1); 
        Xcrit2(i,j) = Xcrit(i,j)^2;
        Xcritabs(i,j) = abs(Xcrit(i,j));
    end
    for j = 2:1:N2+1 %then go through its walk 
        %update x
        X2(i,j) = X2(i,j-1) + f(X2(i, j-1))*dt2 + g(X2(i,j-1))*sqrt(dt2)*eps2(i, j-1); 
        X22(i,j) = X2(i,j)^2;
        X2abs(i,j) = abs(X2(i,j));
    end
end

%-------------------stats calculations
%means
muX1 = sum(X1, 1)./M;
muX12 = sum(X12, 1)./M;
muXcrit = sum(Xcrit, 1)./M;
muXcrit2 = sum(Xcrit2, 1)./M;
muX2 = sum(X2, 1)./M;
muX22 = sum(X22, 1)./M;

%-------------------plotting 
figure; 
subplot(211);
plot(T1, muX12, 'r', 'LineWidth', 1.5); hold on;
plot(Tcrit, muXcrit2, 'b', 'LineWidth', 1.5);
plot(T2, muX22, 'k', 'LineWidth', 1.5);
set(gca, 'YScale','log');
legend('\Delta t = 2.22', '\Delta t = 2', '\Delta t = 1.82', 'Location','northwest','FontSize', 14);
xlabel('t','FontSize', 16);
ylabel('E[X^2]','FontSize', 16);
%grid on;
hold off;
subplot(212);
plot(T1, X1abs(1,:), 'r', 'LineWidth', 1.5'); hold on;
plot(Tcrit, Xcritabs(1,:), 'b', 'LineWidth', 1.5');
plot(T2, X2abs(1,:), 'k', 'LineWidth', 1.5');
set(gca, 'YScale','log');
legend('\Delta t = 2.22', '\Delta t = 2', '\Delta t = 1.82', 'Location','northwest','FontSize', 14);
xlabel('t','FontSize', 16);
ylabel('|X|','FontSize', 16);
%grid on;
hold off;