%% Hybrid Airfoil from Best Thrust Performer
clc; clear; close all;

rho = 1.225;           % Air density (kg/m^3)
V_inf = 50;            % Freestream velocity (m/s)
alpha_deg = 10;        % Angle of attack (deg)
alpha = deg2rad(alpha_deg);

%% ========= Load 3 Airfoils (Manual Coordinates) =========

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
    N = length(x)-1;
    theta = zeros(N,1); S = zeros(N,1);
    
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
                A(i,j) = atan2(dy*cos(theta(j))-dx*sin(theta(j)), ...
                               dx*cos(theta(j))+dy*sin(theta(j)));
            end
        end
    end

    gamma = A\RHS(:);
    gamma = gamma(:);
    Vt = V_inf*sin(theta - alpha) + gamma./(2*pi);
    Cp = 1 - (Vt./V_inf).^2;
    dD = -Cp .* S .* cos(theta - alpha);
    dD = dD(:);
    thrustVals(k) = 0.5*rho*V_inf^2*sum(dD);

    fprintf('%s  -->  Thrust = %.2f N/m\n', names{k}, thrustVals(k));
end

%% ========= Select Best Performer =========
[~, bestIdx] = max(thrustVals);
fprintf('\nBest performer based on Thrust: %s\n', names{bestIdx});

%% ========= Create Hybrid Airfoil =========
[~, sortedIdx] = sort(thrustVals, 'descend');
blend1 = airfoils{sortedIdx(1)};
blend2 = airfoils{sortedIdx(2)};
blend3 = airfoils{sortedIdx(3)};

% Create a common x-grid
x_common = linspace(0,1,200)';

% Ensure x-values are unique and increasing before interpolation
[~, ia1] = unique(blend1(:,1), 'stable');
[~, ia2] = unique(blend2(:,1), 'stable');
[~, ia3] = unique(blend3(:,1), 'stable');

y1_interp = interp1(blend1(ia1,1), blend1(ia1,2), x_common, 'linear', 'extrap');
y2_interp = interp1(blend2(ia2,1), blend2(ia2,2), x_common, 'linear', 'extrap');
y3_interp = interp1(blend3(ia3,1), blend3(ia3,2), x_common, 'linear', 'extrap');

% Blend ratios: 40% best + 30% + 30%
y_new = 0.4*y1_interp + 0.3*y2_interp + 0.3*y3_interp;

fprintf('\nNew hybrid airfoil created based on thrust-weighted blending.\n');

%% ========= Plot Comparison =========
figure;
hold on; grid on; axis equal;
plot(data1(:,1), data1(:,2), 'r-', 'LineWidth', 1.2);
plot(data2(:,1), data2(:,2), 'g-', 'LineWidth', 1.2);
plot(data3(:,1), data3(:,2), 'b-', 'LineWidth', 1.2);
plot(x_common, y_new, 'k-', 'LineWidth', 2);
xlabel('x'); ylabel('y');
title('Comparison of Airfoils and New Hybrid (Thrust-based)');
legend(names{:}, 'New Hybrid Airfoil', 'Location','best');
