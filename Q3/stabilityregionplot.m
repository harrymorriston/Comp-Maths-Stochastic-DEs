theta = 1;
c = 0.5;

t1 = 100;
N1 = 45;
Ncrit = 50;
N2 = 55;

dt1 = t1/N1; 
dtcrit = t1/Ncrit;
dt2 = t1/N2;

px = [0, theta*dt1, theta*dtcrit, theta*dt2, 10*theta*dt2];
py = [0, c*dt1, c*dtcrit, c*dt2, 10*c*dt2];

theta1 = 5;
c1 = 1;
dt = 1;
px1 = [0, theta1*dt, 10*theta1*dt];
py1 = [0, c*dt, 10*c*dt];

theta2 = 1;
c2 = 2.25;
dt = 1;
px2 = [0, theta2*dt, 10*theta2*dt];
py2 = [0, c2*dt, 10*c2*dt];


% Define x and y coordinates for the shaded rectangle
x = [0, 2, 2, 0];
y = [0, 0, 5, 5]; % Large range to cover the full vertical view

labels  = {'\Delta t = 2.22', '\Delta t = 2', '\Delta t = 1.82'};

% Draw shaded region with no border edge
patch(x, y, [0.53, 0.81, 0.92], 'EdgeColor', 'none', 'FaceAlpha', 0.5); hold on;
xline(0);
xline(2);
plot(px, py, 'r--x', 'LineWidth', 2, 'MarkerSize', 13);
plot(px1, py1, 'b--', 'LineWidth', 2);
plot(px2, py2, 'g--', 'LineWidth', 2);

text(px(2) + 0.18, py(2)- 0.02, labels{1} ,'FontSize', 12, 'Interpreter', 'tex');
text(px(3) + 0.08, py(3) - 0.12, labels{2} ,'FontSize', 12, 'Interpreter', 'tex');
text(px(4) - 0.14, py(4) - 0.24, labels{3} ,'FontSize', 12, 'Interpreter', 'tex');

title('Mean-Square Stability Region', 'FontSize', 16);
xlabel('\theta \Delta t', 'FontSize', 16);
ylabel('c \Delta t', 'FontSize', 16);
legend('Stability region', '','', 'Tested parameter line', '\theta = 5, c = 1', '\theta = 1, c = 2.25', 'FontSize', 14);

% Set axis limits so the shaded region is clearly visible
xlim([-1 5]);
ylim([0 5]);
hold off;

