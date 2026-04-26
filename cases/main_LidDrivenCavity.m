% main_LidDrivenCavity.m
% -------------------------------------------------------------------------
% Benchmark: Lid-Driven Cavity (STAGGERED GRID MAC METHOD)
% Output: Portfolio-quality MP4 Animation and High-Res PNG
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
D = 0.1; 
U_lid_velocity = 1.0;
phi_lid = rho * U_lid_velocity;

disp('Setting up Lid-Driven Cavity...');

% 2. Initialize Grid and Fields 
[grid] = setupGrid(imAll, jmAll, ng, delta);
[U, V, phiU, phiV] = initializeFields(rho, grid);
[phiU, phiV] = applyBoundaryConditions(phiU, phiV, 'lid-driven', grid, phi_lid);

P = zeros(grid.imTotal, grid.jmTotal); 

% --- VISUALIZATION SETUP ---
% Create physical grid coordinates for plotting interior cells
x_plot = linspace(0, imAll*delta, imAll);
y_plot = linspace(0, jmAll*delta, jmAll);
[X_plot, Y_plot] = meshgrid(x_plot, y_plot);
X_plot = X_plot'; Y_plot = Y_plot';

% Setup Figure (White background looks best for portfolios)
fig = figure('Name', 'Lid-Driven Cavity', 'Position', [100, 100, 700, 600], 'Color', 'w');

% Setup Video Writer (MP4 format is perfect for LinkedIn)
video_filename = '../results/LidDrivenCavity_Animation.mp4';
v = VideoWriter(video_filename, 'MPEG-4');
v.FrameRate = 30; % Smooth 30 FPS
v.Quality = 100;
open(v);

disp('Starting Simulation and Recording Video...');

% 3. Time Stepping Loop
for n = 1:5000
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
    
    [phiU_star, phiV_star] = applyBoundaryConditions(phiU_star, phiV_star, 'lid-driven', grid, phi_lid);
    
    % Step C: Pressure Poisson Equation
    [P] = solvePressurePoisson(phiU_star, phiV_star, dt, grid, 'lid-driven', P);
    
    % Step D: Corrector Step 
    phiU_new = phiU_star; phiV_new = phiV_star;
    phiU_new(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiU_star(grid.ifi:grid.ila, grid.jfi:grid.jla) ...
        - dt * (P(grid.ifip:grid.ilap, grid.jfi:grid.jla) - P(grid.ifi:grid.ila, grid.jfi:grid.jla)) / grid.dx;
    phiV_new(grid.ifi:grid.ila, grid.jfi:grid.jla) = phiV_star(grid.ifi:grid.ila, grid.jfi:grid.jla) ...
        - dt * (P(grid.ifi:grid.ila, grid.jfip:grid.jlap) - P(grid.ifi:grid.ila, grid.jfi:grid.jla)) / grid.dy;
    
    % Step E: Boundary Conditions & Update
    [phiU, phiV] = applyBoundaryConditions(phiU_new, phiV_new, 'lid-driven', grid, phi_lid);
    U = phiU / rho;
    V = phiV / rho;
    
    % --- BEAUTIFIED VISUALIZATION & RECORDING ---
    if mod(n, 40) == 0
        % Interpolate to cell centers
        uCenter = 0.5 * (U(grid.ifi:grid.ila, grid.jfi:grid.jla) + U(grid.ifim:grid.ilam, grid.jfi:grid.jla));
        vCenter = 0.5 * (V(grid.ifi:grid.ila, grid.jfi:grid.jla) + V(grid.ifi:grid.ila, grid.jfim:grid.jlam));
        speed = sqrt(uCenter.^2 + vCenter.^2);
        
        clf; % Clear frame to prevent overlaid arrows from lagging the computer
        hold on;
        
        % 1. Smooth Color Contours
        contourf(X_plot, Y_plot, speed, 30, 'LineStyle', 'none');
        colormap(jet); % Switch to 'turbo' if your MATLAB is newer than R2020a
        c = colorbar;
        c.Label.String = 'Velocity Magnitude (m/s)';
        c.Label.FontSize = 12;
        
        % 2. Vector Streamlines (Quiver) - Skip every 3rd node so it isn't cluttered
        skip = 3;
        quiver(X_plot(1:skip:end, 1:skip:end), Y_plot(1:skip:end, 1:skip:end), ...
               uCenter(1:skip:end, 1:skip:end), vCenter(1:skip:end, 1:skip:end), ...
               1.5, 'Color', 'w', 'LineWidth', 1.0); % White arrows
        
        % 3. Professional Formatting
        axis xy equal tight;
        box on;
        set(gca, 'FontSize', 12, 'LineWidth', 1.2, 'Layer', 'top');
        xlabel('X Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
        ylabel('Y Position (m)', 'FontSize', 12, 'FontWeight', 'bold');
        title(sprintf('Lid-Driven Cavity | Iteration: %04d', n), 'FontSize', 14, 'FontWeight', 'bold');
        
        hold off;
        drawnow;
        
        % Capture frame and write to video
        frame = getframe(fig);
        writeVideo(v, frame);
        
        % Numerical probe (optional, to keep an eye on stability)
        i_mid = grid.ifi + floor(imAll / 2); j_mid = grid.jfi + floor(jmAll / 2);
        div_mid = (U(i_mid, j_mid) - U(i_mid-1, j_mid))/grid.dx + (V(i_mid, j_mid) - V(i_mid, j_mid-1))/grid.dy;
        fprintf('Step %4d | Center Speed: %7.4f | Div: %5.2e\n', n, speed(floor(imAll/2), floor(jmAll/2)), div_mid);
    end
end

% --- SAVE FINAL ASSETS ---
% 1. Close the video file
close(v);
disp(['Video saved to: ', video_filename]);

% 2. Export high-res PNG of the steady state
image_filename = '../results/LidDrivenCavity_SteadyState.png';
exportgraphics(fig, image_filename, 'Resolution', 300);
disp(['High-Res Image saved to: ', image_filename]);
% -------------------------------------------------------------------------
% --- GENERATE AND SAVE VALIDATION GRAPH (CENTERLINE U-VELOCITY) ---
% -------------------------------------------------------------------------
disp('Generating Validation Graph...');

% Create a new figure
fig2 = figure('Name', 'Centerline U-Velocity', 'Position', [850, 100, 500, 600], 'Color', 'w');

% Extract the U-velocity along the exact vertical centerline
i_mid = grid.ifi + floor(imAll / 2);
u_centerline = 0.5 * (U(i_mid, grid.jfi:grid.jla) + U(i_mid-1, grid.jfi:grid.jla));

% Normalize Y coordinates from 0 to 1 for standard benchmarking
y_normalized = y_plot / (jmAll * delta);

% Plot the profile
plot(u_centerline, y_normalized, '-o', 'LineWidth', 2, 'MarkerSize', 5, ...
    'Color', [0 0.4470 0.7410], 'MarkerFaceColor', [0 0.4470 0.7410]);

% Professional formatting
grid on; 
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1.2);
xlabel('Horizontal Velocity, U (m/s)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Normalized Vertical Position (Y/L)', 'FontSize', 12, 'FontWeight', 'bold');
title('Steady-State Centerline Velocity Profile', 'FontSize', 14, 'FontWeight', 'bold');

% Add a reference line for zero velocity
xline(0, 'k--', 'LineWidth', 1.5, 'Alpha', 0.5);

% Save the high-res graph
graph_filename = '../results/LidDrivenCavity_U_Profile.png';
exportgraphics(fig2, graph_filename, 'Resolution', 300);
disp(['Validation Graph saved to: ', graph_filename]);
disp('Post-Processing Complete');