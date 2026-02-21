%% Drones3 - Hybrid Airfoil and Pressure Visualization with Streamlines
clc; clear; close all;

rho = 1.225;           % Air density (kg/m^3)
V_inf = 50;            % Freestream velocity (m/s)
alpha_deg = 10;        % Angle of attack (deg)
alpha = deg2rad(alpha_deg);

%% ========= Define Airfoils Manually =========
% --- NACA 5-H-20 ---
data1 = [ ...
0.0000 0.0000; 0.0125 0.0310; 0.0250 0.0430; 0.0500 0.0610; 0.0750 0.0760; 0.1000 0.0870; 0.1500 0.1070;
0.2000 0.1210; 0.2500 0.1310; 0.3000 0.1370; 0.4000 0.1440; 0.5000 0.1350; 0.6000 0.1110; 0.7000 0.0790;
0.8000 0.0410; 0.9000 0.0130; 0.9500 0.0053; 1.0000 0.0000;
0.0000 0.0000; 0.0125 -0.0190; 0.0250 -0.0240; 0.0500 -0.0290; 0.0750 -0.0325; 0.1000 -0.0360; 0.1500 -0.0410;
0.2000 -0.0450; 0.2500 -0.0480; 0.3000 -0.0507; 0.4000 -0.0550; 0.5000 -0.0570; 0.6000 -0.0590; 0.7000 -0.0590;
0.8000 -0.0480; 0.9000 -0.0210; 0.9500 -0.0093; 1.0000 0.0000];

% --- NACA 63-210 ---
data2 = [ ...
0.0000 0.0000; 0.0043 0.00876; 0.00669 0.01107; 0.01162 0.01379; 0.02398 0.01939; 0.04886 0.02753;
0.07382 0.03372; 0.09882 0.03877; 0.14890 0.04665; 0.19902 0.05240; 0.24917 0.05647; 0.29933 0.05910;
0.34951 0.06030; 0.39968 0.06009; 0.44985 0.05861; 0.50000 0.05599; 0.55013 0.05235; 0.60024 0.04786;
0.65032 0.04264; 0.70036 0.03684; 0.75038 0.03061; 0.80036 0.02414; 0.85030 0.01761; 0.90021 0.01212;
0.95010 0.00530; 1.0000 0.0000;
0.0000 0.0000; 0.00570 -0.00776; 0.00831 -0.00967; 0.01338 -0.01165; 0.02602 -0.01567; 0.05114 -0.02121;
0.07618 -0.02524; 0.10118 -0.02843; 0.15110 -0.03319; 0.20098 -0.03648; 0.25083 -0.03857; 0.30067 -0.03966;
0.35049 -0.03970; 0.40032 -0.03867; 0.45015 -0.03671; 0.50000 -0.03393; 0.54987 -0.03045; 0.58976 -0.02644;
0.64968 -0.02204; 0.69964 -0.01740; 0.74962 -0.01271; 0.79964 -0.00822; 0.84970 -0.00415; 0.89979 -0.00087;
0.94990 0.00120; 1.00000 0.0000];

% --- NACA 6-H-15 ---
data3 = [ ...
0.0000 0.0000; 0.0125 0.0258; 0.0250 0.0367; 0.0500 0.0506; 0.0750 0.0620; 0.1000 0.0725;
0.1500 0.0892; 0.2000 0.1019; 0.2500 0.1126; 0.3000 0.1184; 0.4000 0.1230; 0.5000 0.1118;
0.6000 0.0881; 0.7000 0.0589; 0.8000 0.0317; 0.9000 0.0109; 0.9500 0.0033; 1.0000 0.0000;
0.0000 0.0000; 0.0125 -0.0101; 0.0250 -0.0132; 0.0500 -0.0166; 0.0750 -0.0187; 0.1000 -0.0198;
0.1500 -0.0218; 0.2000 -0.0241; 0.2500 -0.0269; 0.3000 -0.0295; 0.4000 -0.0328; 0.5000 -0.0362;
0.6000 -0.0396; 0.7000 -0.0406; 0.8000 -0.0356; 0.9000 -0.0182; 0.9500 -0.0090; 1.0000 0.0000];

airfoils = {data1, data2, data3};
names = {'NACA 5-H-20','NACA 63-210','NACA 6-H-15'};
thrustVals = zeros(3,1);

%% ========= Function to Compute Thrust =========
for k = 1:3
    data = airfoils{k};
    x = data(:,1); y = data(:,2);
    [x, ia, ~] = unique(x, 'stable');  % ensure unique x
    y = y(ia);
    N = length(x)-1;
    theta = zeros(1,N); S = zeros(1,N);
    for i = 1:N
        dx = x(i+1)-x(i);
        dy = y(i+1)-y(i);
        theta(i) = atan2(dy,dx);
        S(i) = sqrt(dx^2 + dy^2);
    end
    RHS = 2*pi*V_inf*sin(theta - alpha);
    A = zeros(N);
    for i = 1:N
        for j = 1:N
            if i == j
                A(i,j) = pi;
            else
                dx = (0.5*(x(i)+x(i+1))) - x(j);
                dy = (0.5*(y(i)+y(i+1))) - y(j);
                A(i,j) = atan2(dy*cos(theta(j))-dx*sin(theta(j)), dx*cos(theta(j))+dy*sin(theta(j)));
            end
        end
    end
    gamma = A\RHS';
    Vt = V_inf*sin(theta - alpha) + gamma'./(2*pi);
    Cp = 1 - (Vt./V_inf).^2;
    dD = -Cp .* S .* cos(theta - alpha);
    thrustVals(k) = 0.5*rho*V_inf^2*trapz(dD);
    fprintf('%s  -->  Thrust = %.2f N/m\n', names{k}, thrustVals(k));
end

%% ========= Select Best Performer =========
[~, bestIdx] = max(thrustVals);
fprintf('\nBest performer based on Thrust: %s\n', names{bestIdx});
best = airfoils{bestIdx};

%% ========= Hybrid Airfoil Creation =========
[~, sortedIdx] = sort(thrustVals, 'descend');
blend1 = airfoils{sortedIdx(1)};
blend2 = airfoils{sortedIdx(2)};
blend3 = airfoils{sortedIdx(3)};

% --- Clean duplicates before interpolation ---
cleanAirfoil = @(d) arrayfun(@(xv) mean(d(d(:,1)==xv,2)), unique(d(:,1)));
x1 = unique(blend1(:,1)); y1c = cleanAirfoil(blend1);
x2 = unique(blend2(:,1)); y2c = cleanAirfoil(blend2);
x3 = unique(blend3(:,1)); y3c = cleanAirfoil(blend3);

x_common = linspace(0,1,200);
y1 = interp1(x1, y1c, x_common, 'linear', 'extrap');
y2 = interp1(x2, y2c, x_common, 'linear', 'extrap');
y3 = interp1(x3, y3c, x_common, 'linear', 'extrap');
y_new = 0.4*y1 + 0.3*y2 + 0.3*y3;

fprintf('\nNew hybrid airfoil created based on thrust-weighted blending.\n');

figure;
hold on; grid on; axis equal;
plot(data1(:,1), data1(:,2), 'r-', 'LineWidth', 1.2);
plot(data2(:,1), data2(:,2), 'g-', 'LineWidth', 1.2);
plot(data3(:,1), data3(:,2), 'b-', 'LineWidth', 1.2);
plot(x_common, y_new, 'k-', 'LineWidth', 2);
xlabel('x'); ylabel('y');
title('Comparison of Airfoils and New Hybrid (Thrust-based)');
legend(names{:}, 'New Hybrid Airfoil', 'Location','best');

%% ========= Cp Distribution + 2D Flow Field =========
x = best(:,1); y = best(:,2);
[x, ia, ~] = unique(x, 'stable'); y = y(ia);
N = length(x)-1;
theta = zeros(1,N); S = zeros(1,N);
for i = 1:N
    dx = x(i+1)-x(i);
    dy = y(i+1)-y(i);
    theta(i) = atan2(dy,dx);
    S(i) = sqrt(dx^2 + dy^2);
end
RHS = 2*pi*V_inf*sin(theta - alpha);
A = zeros(N);
for i = 1:N
    for j = 1:N
        if i == j
            A(i,j) = pi;
        else
            dx = (0.5*(x(i)+x(i+1))) - x(j);
            dy = (0.5*(y(i)+y(i+1))) - y(j);
            A(i,j) = atan2(dy*cos(theta(j))-dx*sin(theta(j)), dx*cos(theta(j))+dy*sin(theta(j)));
        end
    end
end
gamma = A\RHS';
Vt = V_inf*sin(theta - alpha) + gamma'./(2*pi);
Cp = 1 - (Vt./V_inf).^2;

figure;
plot(linspace(0,1,N), Cp, 'b-', 'LineWidth', 1.5);
set(gca,'YDir','reverse');
xlabel('x/c'); ylabel('C_p'); title(['Pressure Coefficient - ', names{bestIdx}]);
grid on;

%% ========= 2D Pressure Contour Field + Streamlines =========
[xg, yg] = meshgrid(linspace(-0.5, 1.5, 300), linspace(-0.5, 0.5, 200));

sigma = 0.05;
Ux = V_inf*cos(alpha) * ones(size(xg));
Uy = V_inf*sin(alpha) * ones(size(xg));

for i = 1:N
    r2 = (xg - x(i)).^2 + (yg - y(i)).^2 + 1e-6;
    influence = exp(-r2/(2*sigma^2));
    Ux = Ux + (-gamma(i)/(2*pi)) * (yg - y(i))./r2 .* influence;
    Uy = Uy + (gamma(i)/(2*pi)) * (xg - x(i))./r2 .* influence;
end

Vmag = sqrt(Ux.^2 + Uy.^2);
Cp_field = 1 - (Vmag./V_inf).^2;

figure;
contourf(xg, yg, Cp_field, 50, 'LineColor', 'none');
colormap('turbo');
colorbar; caxis([-1 1]);
hold on;
fill(best(:,1), best(:,2), 'k', 'FaceAlpha', 0.3, 'EdgeColor', 'none');

[startx, starty] = meshgrid(linspace(-0.5, 1.2, 25), linspace(-0.3, 0.3, 15));
streamline(xg, yg, Ux, Uy, startx, starty);
set(findobj(gca,'Type','Line'),'Color','w','LineWidth',0.5);

axis equal;
xlabel('x'); ylabel('y');
title(['2D Pressure Contour and Streamlines - ', names{bestIdx}]);
