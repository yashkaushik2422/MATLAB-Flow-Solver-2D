function [fluxDifNetU, fluxDifNetV] = calculateDiffusion(phiU, phiV, D, grid)
    % CALCULATEDIFFUSION (STAGGERED GRID)
    % Calculates viscous diffusion forces across the staggered control volumes.

    ifi = grid.ifi; ila = grid.ila; jfi = grid.jfi; jla = grid.jla;
    ifip = grid.ifip; ilap = grid.ilap; jfip = grid.jfip; jlap = grid.jlap;
    ifim = grid.ifim; ilam = grid.ilam; jfim = grid.jfim; jlam = grid.jlam;

    fluxDifX_U = (phiU(ifim:ilam, jfi:jla) - 2.*phiU(ifi:ila, jfi:jla) + phiU(ifip:ilap, jfi:jla)) ./ (grid.dx^2);
    fluxDifY_U = (phiU(ifi:ila, jfim:jlam) - 2.*phiU(ifi:ila, jfi:jla) + phiU(ifi:ila, jfip:jlap)) ./ (grid.dy^2);
    fluxDifNetU = D .* (fluxDifX_U + fluxDifY_U);

    fluxDifX_V = (phiV(ifim:ilam, jfi:jla) - 2.*phiV(ifi:ila, jfi:jla) + phiV(ifip:ilap, jfi:jla)) ./ (grid.dx^2);
    fluxDifY_V = (phiV(ifi:ila, jfim:jlam) - 2.*phiV(ifi:ila, jfi:jla) + phiV(ifi:ila, jfip:jlap)) ./ (grid.dy^2);
    fluxDifNetV = D .* (fluxDifX_V + fluxDifY_V);
end
