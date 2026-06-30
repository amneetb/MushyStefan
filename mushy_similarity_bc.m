function res = mushy_similarity_bc(ya, yb, par, p)
% MUSHY_SIMILARITY_BC
% Boundary conditions for the reduced mush-region BVP.
%
% States:
%   ya = y(xi=0), yb = y(xi=1)
%   y(1) = Theta, y(2) = dTheta/deta
%
% Parameters:
%   par(1) = lambda_s
%   par(2) = lambda_l

    lambda_s = par(1);
    lambda_l = par(2);

    Gs =  utilities.solid_flux_gradient(lambda_s, p);
    U_l = utilities.liquid_velocity_from_mush(Gs, yb(2), p);
    ql  = utilities.liquid_flux_gradient(lambda_l, U_l, p);  % equals k_l * Theta_l'(lambda_l)

    res = [ya(1) - p.Tsol;          % Theta(lambda_s) = Tsol
           ya(2) - Gs;              % Theta'(lambda_s) = Gs(lambda_s)
           yb(1) - p.Tliq;          % Theta(lambda_l) = Tliq
           p.k_m * yb(2) - ql];     % flux match at lambda_l
end
