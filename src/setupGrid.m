function [grid] = setupGrid(imAll, jmAll, ng, delta)
    % SETUPGRID Initializes the computational mesh and index boundaries.

    grid.imAll = imAll;
    grid.jmAll = jmAll;
    grid.ng    = ng;
    grid.dx    = delta;
    grid.dy    = delta;

    grid.imTotal = imAll + ng;
    grid.jmTotal = jmAll + ng;

    grid.ifi  = (ng / 2) + 1;
    grid.ila  = grid.ifi + imAll - 1;
    grid.ifim = grid.ifi - 1;
    grid.ilam = grid.ila - 1;
    grid.ifip = grid.ifi + 1;
    grid.ilap = grid.ila + 1;

    grid.jfi  = (ng / 2) + 1;
    grid.jla  = grid.jfi + jmAll - 1;
    grid.jfim = grid.jfi - 1;
    grid.jlam = grid.jla - 1;
    grid.jfip = grid.jfi + 1;
    grid.jlap = grid.jla + 1;

    x = linspace(grid.dx / 2, (grid.imTotal - 0.5) * grid.dx, grid.imTotal);
    y = linspace(grid.dy / 2, (grid.jmTotal - 0.5) * grid.dy, grid.jmTotal);

    [grid.X, grid.Y] = meshgrid(x, y);
    grid.X = grid.X';
    grid.Y = grid.Y';
end
