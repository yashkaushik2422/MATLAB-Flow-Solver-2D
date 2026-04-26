function [U, V, phiU, phiV] = initializeFields(rho, grid)
    % INITIALIZEFIELDS Allocates memory and starts the fluid at rest.

    U = zeros(grid.imTotal, grid.jmTotal);
    V = zeros(grid.imTotal, grid.jmTotal);
    phiU = zeros(grid.imTotal, grid.jmTotal);
    phiV = zeros(grid.imTotal, grid.jmTotal);
end
