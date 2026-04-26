function [P] = solvePressurePoisson(phiU_star, phiV_star, dt, grid, type, P_guess)
    % SOLVEPRESSUREPOISSON (STAGGERED GRID)
    % Eliminates checkerboard instability by using face-adjacent gradients.

    ifi = grid.ifi; ila = grid.ila; jfi = grid.jfi; jla = grid.jla;
    ifim = grid.ifim; ilam = grid.ilam; jfim = grid.jfim; jlam = grid.jlam;

    divPredU = (phiU_star(ifi:ila, jfi:jla) - phiU_star(ifim:ilam, jfi:jla)) / grid.dx;
    divPredV = (phiV_star(ifi:ila, jfi:jla) - phiV_star(ifi:ila, jfim:jlam)) / grid.dy;
    divPredMom = divPredU + divPredV;

    divPredMom = divPredMom - mean(divPredMom(:));

    if nargin < 6
        P = zeros(grid.imTotal, grid.jmTotal);
    else
        P = P_guess;
    end

    residual = inf;
    tolerance = 1e-5;
    max_iterations = 4000;
    iteration = 0;

    RHS = divPredMom .* (grid.dx^2) ./ dt;

    while residual > tolerance && iteration < max_iterations
        iteration = iteration + 1;
        P_old = P;

        P(ifi:ila, jfi:jla) = 0.25 * (P_old(ifim:ilam, jfi:jla) + P_old(ifi+1:ila+1, jfi:jla) + ...
                                      P_old(ifi:ila, jfim:jlam) + P_old(ifi:ila, jfi+1:jla+1) - RHS);

        if strcmpi(type, 'periodic')
            P(ifim,:) = P(ila,:); P(grid.ilap,:) = P(ifi,:);
            P(:,jfim) = P(:,jla); P(:,grid.jlap) = P(:,jfi);
        else
            P(ifim,:) = P(ifi,:); P(grid.ilap,:) = P(ila,:);
            P(:,jfim) = P(:,jfi); P(:,grid.jlap) = P(:,jla);
            P(ifi, jfi) = 0.0;
        end

        residual = norm(P - P_old, 'fro');
    end
end
