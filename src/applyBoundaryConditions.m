function [phiU, phiV] = applyBoundaryConditions(phiU, phiV, type, grid, varargin)
    % APPLYBOUNDARYCONDITIONS (STAGGERED GRID)
    % Updates ghost cells specifically for staggered face-velocities.

    ifi = grid.ifi; ila = grid.ila; jfi = grid.jfi; jla = grid.jla;
    ifim = grid.ifim; ilap = grid.ilap; jfim = grid.jfim; jlap = grid.jlap;

    switch lower(type)
        case 'periodic'
            phiU(ifim,:) = phiU(ila,:);  phiU(ilap,:) = phiU(ifi,:);
            phiU(:,jfim) = phiU(:,jla);  phiU(:,jlap) = phiU(:,jfi);

            phiV(ifim,:) = phiV(ila,:);  phiV(ilap,:) = phiV(ifi,:);
            phiV(:,jfim) = phiV(:,jla);  phiV(:,jlap) = phiV(:,jfi);

        case 'lid-driven'
            if ~isempty(varargin)
                phi_lid = varargin{1};
            else
                phi_lid = 10.0;
            end

            % STEP 1: APPLY TANGENTIAL (PARALLEL) CONDITIONS
            phiU(:,jfim) = -phiU(:,jfi);
            phiU(:,jlap) = 2.0 * phi_lid - phiU(:,jla);

            phiV(ifim,:) = -phiV(ifi,:);
            phiV(ilap,:) = -phiV(ila,:);

            % STEP 2: APPLY NORMAL CONDITIONS
            phiU(ifim,:) = 0.0;
            phiU(ila,:)  = 0.0;
            phiU(ilap,:) = 0.0;

            phiV(:,jfim) = 0.0;
            phiV(:,jla)  = 0.0;
            phiV(:,jlap) = 0.0;

        otherwise
            error(['Boundary type "', type, '" not recognized.']);
    end
end
