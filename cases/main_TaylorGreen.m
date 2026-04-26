% main_TaylorGreen.m
% -------------------------------------------------------------------------
% Benchmark: Decaying Taylor-Green Vortex (STAGGERED GRID MAC METHOD)
% Output: Portfolio-quality MP4 Animation, Final PNG, and Validation Graph
% -------------------------------------------------------------------------
clc; clear; close all;
addpath('../src');

% Ensure the results directory exists
if ~exist('../results', 'dir')
    mkdir('../results');
end

% 1. Setup Parameters
imAll = 60; jmAll = 60; ng = 2; 
delta = 1.0; rho = 1.0; 
CFL = 0.2; 
D = 0.05; % Viscosity (nu)
L = imAll * delta; % Total length of the domain
k = 2 * pi / L;    % Wave number for the vortex

disp('Setting up Taylor-Green Vortex...');

% 2. Initialize Grid and Fields 
[grid] = setupGrid(imAll, jmAll, ng, delta);
[U, V, phiU, phiV] = initializeFields(rho, grid);

% -------------------------------------------------------------------------
% STAGGERED INITIALIZATION
X_U = grid.X + grid.dx / 2;  Y_U = grid.Y;                 
X_V = grid.X;                Y_V = grid.Y + grid.dy / 2;   

% Apply exact analytical solution
U =  sin(k .* X_U) .* cos(k .* Y_U);
V = -cos(k .* X_V) .* sin(k .* Y_V);

phiU = rho .* U;
phiV = rho .* V;
% -------------------------------------------------------------------------

[phiU, phiV] = applyBoundaryConditions(phiU, phiV, 'periodic', grid);
P = zeros(grid.imTotal, grid.jmTotal); 

% --- VISUALIZATION SETUP ---
x_plot = linspace(0, imAll*delta, imAll);
y_plot = linspace(0, jmAll*delta, jmAll);
[X_plot, Y_plot] = meshgrid(x_plot, y_plot);
X_plot = X_plot'; Y_plot = Y_plot';

fig = figure('Name', 'Taylor-Green Vortex', 'Position', [100, 100, 700, 600], 'Color', 'w');

video_filename = '../results/TaylorGreen_Animation.mp4';
v = VideoWriter(video_filename, 'MPEG-4');
v.FrameRate = 30; v.Quality = 100;
open(v);

% Tracking arrays for the validation graph
time_array = [];
ke_num_array = [];
ke_ana_array = [];
t_current = 0.0;

disp('Starting Simulation and Recording Video...');

% 3. Time Stepping Loop
for n = 1:2000
    % Dynamic time step
    VelMag = sqrt(U.^2 + V.^2);
    dt_conv = CFL * delta / (max(VelMag(:)) + 1e-6);
    dt_diff = 0.2 * (delta^2) / D; 
    dt = min(dt_conv, dt_diff); 
    
    % Step A: Predictor Step
    [fluxConNetU, fluxConNetV] = calculateConvection(U, V, phiU, phiV, grid);
    [fluxDifNetU, fluxDifNetV] = calculateDiffusion(phiU, phiV, D, grid);
    
    % Step B: Intermediate Velocity 
    phiU_star = phiU; phiV_star = phiV;
    phiU_star(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiU(grid.ifi:grid.ila, grid.jfi:grid.jla) + dt * (fluxDifNetU - fluxConNetU);
    phiV_star(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiV(grid.ifi:grid.ila, grid.jfi:grid.jla) + dt * (fluxDifNetV - fluxConNetV);
    
    [phiU_star, phiV_star] = applyBoundaryConditions(phiU_star, phiV_star, 'periodic', grid);
    
    % Step C: Pressure Poisson Equation
    [P] = solvePressurePoisson(phiU_star, phiV_star, dt, grid, 'periodic', P);
    
    % Step D: Corrector Step 
    phiU_new = phiU_star; phiV_new = phiV_star;
    phiU_new(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiU_star(grid.ifi:grid.ila, grid.jfi:grid.jla) ...
        - dt * (P(grid.ifip:grid.ilap, grid.jfi:grid.jla) - P(grid.ifi:grid.ila, grid.jfi:grid.jla)) / grid.dx;
    phiV_new(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiV_star(grid.ifi:grid.ila, grid.jfi:grid.jla) ...
        - dt * (P(grid.ifi:grid.ila, grid.jfip:grid.jlap) - P(grid.ifi:grid.ila, grid.jfi:grid.jla)) / grid.dy;
    
    % Step E: Boundary Conditions & Update
    [phiU, phiV] = applyBoundaryConditions(phiU_new, phiV_new, 'periodic', grid);
    U = phiU / rho;
    V = phiV / rho;
    
    % Calculate Kinetic Energy for Validation
    uCenter = 0.5 * (U(grid.ifi:grid.ila, grid.jfi:grid.jla) + U(grid.ifim:grid.ilam, grid.jfi:grid.jla));
    vCenter = 0.5 * (V(grid.ifi:grid.ila, grid.jfi:grid.jla) + V(grid.ifi:grid.ila, grid.jfim:grid.jlam));
    
    KE_numerical = 0.5 * sum(sum(uCenter.^2 + vCenter.^2)) / (imAll * jmAll);
    KE_analytical = 0.25 * exp(-4 * D * k^2 * t_current); 
    
    time_array = [time_array, t_current];
    ke_num_array = [ke_num_array, KE_numerical];
    ke_ana_array = [ke_ana_array, KE_analytical];
    
    t_current = t_current + dt;
    
    % --- BEAUTIFIED VISUALIZATION & RECORDING ---
    if mod(n, 20) == 0
        speed = sqrt(uCenter.^2 + vCenter.^2);
        
        clf; hold on;
        
        contourf(X_plot, Y_plot, speed, 30, 'LineStyle', 'none');
        colormap(jet); 
        c = colorbar; c.Label.String = 'Velocity Magnitude (m/s)'; c.Label.FontSize = 12;
        
        skip = 3;
        quiver(X_plot(1:skip:end, 1:skip:end), Y_plot(1:skip:end, 1:skip:end), ...
               uCenter(1:skip:end, 1:skip:end), vCenter(1:skip:end, 1:skip:end), ...
               1.5, 'Color', 'w', 'LineWidth', 1.0); 
        
        axis xy equal tight; box on;
        set(gca, 'FontSize', 12, 'LineWidth', 1.2, 'Layer', 'top');
        xlabel('X Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Y Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
        title(sprintf('Taylor-Green Vortex | Time: %4.2f s', t_current), 'FontSize', 14, 'FontWeight', 'bold');
        
        hold off; drawnow;
        
        frame = getframe(fig); writeVideo(v, frame);
        
        fprintf('Step %4d | Time: %4.2f | Num KE: %7.5f | Ana KE: %7.5f | Error: %5.2e\n', ...
                 n, t_current, KE_numerical, KE_analytical, abs(KE_numerical - KE_analytical));
    end
end
close(v);
disp(['Video saved to: ', video_filename]);

% --- SAVE FINAL FLOW FIELD IMAGE ---
image_filename = '../results/TaylorGreen_FinalField.png';
exportgraphics(fig, image_filename, 'Resolution', 300);
disp(['Final Flow Field Image saved to: ', image_filename]);


% -------------------------------------------------------------------------
% --- GENERATE AND SAVE VALIDATION GRAPH (KINETIC ENERGY DECAY) ---
% -------------------------------------------------------------------------
disp('Generating Validation Graph...');

fig2 = figure('Name', 'Kinetic Energy Decay', 'Position', [850, 100, 600, 500], 'Color', 'w');
hold on;

% Thick black line for the analytical solution
plot(time_array, ke_ana_array, 'k-', 'LineWidth', 3.0); 

% Open red circles for numerical so the black line is visible through them
plot(time_array(1:20:end), ke_num_array(1:20:end), 'ro', 'LineWidth', 1.5, 'MarkerSize', 7); 

grid on; box on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
xlabel('Simulation Time (s)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Mean Kinetic Energy', 'FontSize', 12, 'FontWeight', 'bold');
title('Taylor-Green Validation: Kinetic Energy Decay', 'FontSize', 14, 'FontWeight', 'bold');
legend('Analytical Solution', 'Numerical Solution', 'FontSize', 12);
hold off;

% Save the high-res graph
graph_filename = '../results/TaylorGreen_KE_Decay.png';
exportgraphics(fig2, graph_filename, 'Resolution', 300);
disp(['Validation Graph saved to: ', graph_filename]);

disp('Taylor-Green Simulation Complete!');