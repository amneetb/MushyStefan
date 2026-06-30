function dydxi = mushy_similarity_ode(xi, y, par, p)
% MUSHY_SIMILARITY_ODE
% First-order system on xi in [0,1] for the reduced mush-region BVP.
%
% State:
%   y(1) = Theta(eta)
%   y(2) = dTheta/deta
%
% Parameters:
%   par(1) = lambda_s
%   par(2) = lambda_l

    lambda_s = par(1);
    lambda_l = par(2);
    Delta = lambda_l - lambda_s;

    Theta = y(1);
    Theta_eta = y(2);

    eta = lambda_s + Delta * xi;

    A = p.c_m + p.L / (p.Tliq - p.Tsol);
    beta = (p.rho_l - p.rho_s) / (p.Tliq - p.Tsol);
    rhoTheta = p.rho_s + beta * (Theta - p.Tsol);

    Gs = utilities.solid_flux_gradient(lambda_s, p);
    B  = beta * p.k_m / (2 * p.rho_l * p.rho_s * A);

    % Reduced mush ODE after eliminating V(eta)
    Theta_etaeta = -(2 * p.rho_l * p.rho_s * A / (p.k_m * rhoTheta)) * ...
                   (eta - B * (Gs - Theta_eta)) * Theta_eta;

    dydxi = [Delta * Theta_eta;
             Delta * Theta_etaeta];
end


