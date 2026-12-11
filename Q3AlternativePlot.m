theta = 1;
c = 0.5;

t1 = 100;
N1 = 45;
Ncrit = 50;
N2 = 55;

colour = [
    0.000 0.000 1.000 
    0.000 0.900 0.000  
    1.000 0.000 0.000  
    ];

colnum = [
    1 1 2 3 3;
    1 1 2 3 3;
    1 1 2 3 3
    ];

dt1 = t1/N1; 
dtcrit = t1/Ncrit;
dt2 = t1/N2;

% px = [-theta*dt1, theta*dt1, theta*dtcrit, theta*dt2, 10*theta*dt2];
% py = [-c*dt1, c*dt1, c*dtcrit, c*dt2, 10*c*dt2];
grad = c/theta
px = [-1, 1.8, 2.0, 2.2, 6];
py = px.*grad;

theta1 = 5;
c1 = 1;
dt = 1;
grad = c1/theta1
px1 = [-1, 1.8, 2.0, 2.2, 6];
py1 = px1.*grad;

theta2 = 1;
c2 = 2;
dt = 1;
grad = c2/theta2
px2 = [-1, 1.8, 2.0, 2.2, 6];
py2 = px2.*grad;



% Define x and y coordinates for the shaded rectangle
x = [0, 2, 2, 0];
y = [0, 0, 5, 5]; % Large range to cover the full vertical view

labels  = {'\Delta t = 2.22', '\Delta t = 2', '\Delta t = 1.82'};

% Draw shaded region with no border edge
patch(x, y, [0.53, 0.81, 0.92], 'EdgeColor', 'none', 'FaceAlpha', 0.5); 
hold on;
plot([0 0],[0 5],'k-')
plot([2 2],[0 5],'k-')

plot(px2, py2, 'k:', 'LineWidth', 2);
plot(px, py, 'k--', 'LineWidth', 2);
plot(px1, py1, 'k-', 'LineWidth', 2);



for i = 1:length(px)
    plot(px(i),py(i),'.','Color',colour(colnum(1,i),:),'MarkerSize',40);
    plot(px1(i),py1(i),'.','Color',colour(colnum(2,i),:),'MarkerSize',40);
    plot(px2(i),py2(i),'.','Color',colour(colnum(3,i),:),'MarkerSize',40);
end

% text(px(2) + 0.18, py(2)- 0.02, labels{1} ,'FontSize', 12, 'Interpreter', 'tex', "Fontsize", 24);
% text(px(3) + 0.08, py(3) - 0.12, labels{2} ,'FontSize', 12, 'Interpreter', 'tex', "Fontsize", 24);
% text(px(4) - 0.14, py(4) - 0.24, labels{3} ,'FontSize', 12, 'Interpreter', 'tex', "Fontsize", 24);

xlabel('$\theta \Delta t$', "Interpreter","latex");
ylabel('$c \Delta t$', "Interpreter","latex");
legend('', '','', '$\theta = 1, c = 0.5$', '$\theta = 5, c = 1$', '$\theta = 1, c = 2$', "Interpreter","latex");

% Set axis limits so the shaded region is clearly visible
xlim([0 3]);
ylim([0 5]);
hold off;

set(gca, "fontsize", 28)
