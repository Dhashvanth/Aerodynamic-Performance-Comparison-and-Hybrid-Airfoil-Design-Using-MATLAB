%% Airfoil Pressure Distribution and Thrust Estimation
clc; clear; close all;

% ====== USER INPUTS ======
alpha_deg = input('Enter angle of attack in degrees: ');
alpha = deg2rad(alpha_deg);        % Convert to radians
V_inf = 50;                        % Freestream velocity (m/s)
rho = 1.225;                       % Air density (kg/m^3)

% ====== AIRFOIL COORDINATES ======
data = [...
1.0000  0.0013
0.9500  0.0114
0.9000  0.0208
0.8000  0.0375
0.7000  0.0518
0.6000  0.0636
0.5000  0.0724
0.4000  0.0780
0.3000  0.0788
0.2500  0.0767
0.2000  0.0726
0.1500  0.0661
0.1000  0.0563
0.0750  0.0496
0.0500  0.0413
0.0250  0.0299
0.0125  0.0215
0.0000  0.0000
0.0125 -0.0165
0.0250 -0.0227
0.0500 -0.0301
0.0750 -0.0346
0.1000 -0.0375
0.1500 -0.0410
0.2000 -0.0423
0.2500 -0.0422
0.3000 -0.0412
0.4000 -0.0380
0.5000 -0.0334
0.6000 -0.0276
0.7000 -0.0214
0.8000 -0.0150
0.9000 -0.0082
0.9500 -0.0048
1.0000 -0.0013];

x = data(:,1);
y = data(:,2);
N = length(x)-1;

% ====== PANEL METHOD SETUP ======
for i = 1:N
    x_mid(i) = 0.5*(x(i)+x(i+1));
    y_mid(i) = 0.5*(y(i)+y(i+1));
    dx = x(i+1)-x(i);
    dy = y(i+1)-y(i);
    theta(i) = atan2(dy, dx);
    S(i) = sqrt(dx^2 + dy^2);
end

% Influence coefficients
A = zeros(N);
for i = 1:N
    for j = 1:N
        if i == j
            A(i,j) = pi;
        else
            dx = x_mid(i)-x(j);
            dy = y_mid(i)-y(j);
            A(i,j) = atan2(dy*cos(theta(j))-dx*sin(theta(j)), ...
                           dx*cos(theta(j))+dy*sin(theta(j)));
        end
    end
end

% RHS and solve for vortex strengths (γ)
RHS = 2*pi*V_inf*sin(theta - alpha);
gamma = A\RHS';

% Tangential velocity and pressure coefficient
Vt = V_inf*sin(theta - alpha) + gamma'./(2*pi);
Cp = 1 - (Vt./V_inf).^2;

% ====== PLOTS ======
figure;
plot(x, y, 'k-', 'LineWidth', 1.5);
axis equal; grid on;
xlabel('x'); ylabel('y');
title(['NACA 2412 Airfoil at ', num2str(alpha_deg), '° AoA']);

figure;
plot(x_mid, Cp, '-o', 'LineWidth', 1.2);
set(gca, 'YDir','reverse'); % pressure convention
xlabel('x'); ylabel('C_p');
title('Pressure Coefficient Distribution');

% ====== THRUST (Force in freestream direction) ======
dL = -Cp .* S .* sin(theta - alpha); % Normal pressure forces
dD = -Cp .* S .* cos(theta - alpha); % Axial pressure forces
Lift = 0.5*rho*V_inf^2*sum(dL);
Thrust = 0.5*rho*V_inf^2*sum(dD);

fprintf('\nEstimated Lift = %.2f N/m (per unit span)', Lift);
fprintf('\nEstimated Thrust (Axial Force) = %.2f N/m\n', Thrust);

% ====== PRESSURE CONTOUR PLOT ======
[X, Y] = meshgrid(linspace(-0.5,1.5,200), linspace(-0.5,0.5,200));
Phi = V_inf*(cos(alpha)*X + sin(alpha)*Y);
contourf(X, Y, Phi, 40, 'LineColor', 'none');
hold on;
fill(x, y, 'k', 'FaceAlpha', 0.2);
title('Pressure Contour (Potential Field)');
xlabel('x'); ylabel('y'); axis equal tight;
colorbar;