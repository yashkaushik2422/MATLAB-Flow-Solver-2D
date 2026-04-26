function [fluxConNetU, fluxConNetV] = calculateConvection(U, V, phiU, phiV, grid)
    % CALCULATECONVECTION (STAGGERED GRID)
    % Averages adjacent face velocities to calculate fluxes through the CV boundaries.

    ifi = grid.ifi; ila = grid.ila; jfi = grid.jfi; jla = grid.jla;
    ifip = grid.ifip; ilap = grid.ilap; jfip = grid.jfip; jlap = grid.jlap;
    ifim = grid.ifim; ilam = grid.ilam; jfim = grid.jfim; jlam = grid.jlam;

    % 1. Convection for U-Momentum (Control Volume shifted to vertical faces)

    massFluxEast_U = 0.5 * (phiU(ifip:ilap, jfi:jla) + phiU(ifi:ila, jfi:jla));
    uEast          = 0.5 * (U(ifip:ilap, jfi:jla) + U(ifi:ila, jfi:jla));

    massFluxWest_U = 0.5 * (phiU(ifi:ila, jfi:jla) + phiU(ifim:ilam, jfi:jla));
    uWest          = 0.5 * (U(ifi:ila, jfi:jla) + U(ifim:ilam, jfi:jla));

    fluxConX_U = (massFluxEast_U .* uEast - massFluxWest_U .* uWest) / grid.dx;

    massFluxNorth_U = 0.5 * (phiV(ifi:ila, jfi:jla) + phiV(ifip:ilap, jfi:jla));
    uNorth          = 0.5 * (U(ifi:ila, jfip:jlap) + U(ifi:ila, jfi:jla));

    massFluxSouth_U = 0.5 * (phiV(ifi:ila, jfim:jlam) + phiV(ifip:ilap, jfim:jlam));
    uSouth          = 0.5 * (U(ifi:ila, jfi:jla) + U(ifi:ila, jfim:jlam));

    fluxConY_U = (massFluxNorth_U .* uNorth - massFluxSouth_U .* uSouth) / grid.dy;

    fluxConNetU = fluxConX_U + fluxConY_U;

    % 2. Convection for V-Momentum (Control Volume shifted to horizontal faces)

    massFluxEast_V = 0.5 * (phiU(ifi:ila, jfi:jla) + phiU(ifi:ila, jfip:jlap));
    vEast          = 0.5 * (V(ifip:ilap, jfi:jla) + V(ifi:ila, jfi:jla));

    massFluxWest_V = 0.5 * (phiU(ifim:ilam, jfi:jla) + phiU(ifim:ilam, jfip:jlap));
    vWest          = 0.5 * (V(ifi:ila, jfi:jla) + V(ifim:ilam, jfi:jla));

    fluxConX_V = (massFluxEast_V .* vEast - massFluxWest_V .* vWest) / grid.dx;

    massFluxNorth_V = 0.5 * (phiV(ifi:ila, jfip:jlap) + phiV(ifi:ila, jfi:jla));
    vNorth          = 0.5 * (V(ifi:ila, jfip:jlap) + V(ifi:ila, jfi:jla));

    massFluxSouth_V = 0.5 * (phiV(ifi:ila, jfi:jla) + phiV(ifi:ila, jfim:jlam));
    vSouth          = 0.5 * (V(ifi:ila, jfi:jla) + V(ifi:ila, jfim:jlam));

    fluxConY_V = (massFluxNorth_V .* vNorth - massFluxSouth_V .* vSouth) / grid.dy;

    fluxConNetV = fluxConX_V + fluxConY_V;
end
