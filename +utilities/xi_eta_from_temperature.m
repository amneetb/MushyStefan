function [xi_star, eta_star] = xi_eta_from_temperature(sol, Tstar, lambda_s, lambda_l, method)
%XI_ETA_FROM_TEMPERATURE Find xi and eta such that Theta(xi) = Tstar.
%
% Assumes the first state variable in sol is Theta and the computational
% domain is xi in [0,1], with eta = lambda_s + (lambda_l-lambda_s)*xi.

    if nargin < 5
        method = 'fzero';
    end

    switch lower(method)
        case 'fzero'
            f = @(xi) deval(sol, xi, 1) - Tstar;
            xi_star = fzero(f, [0, 1]);

        case 'interp'
            xi_grid = linspace(0,1,400);
            Theta   = deval(sol, xi_grid, 1);

            if Theta(1) > Theta(end)
                Theta = fliplr(Theta);
                xi_grid = fliplr(xi_grid);
            end

            xi_star = interp1(Theta, xi_grid, Tstar, 'pchip');

        otherwise
            error('Unknown method "%s". Use "fzero" or "interp".', method);
    end

    eta_star = lambda_s + (lambda_l - lambda_s)*xi_star;
end