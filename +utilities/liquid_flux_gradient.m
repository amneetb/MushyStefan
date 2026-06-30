function ql = liquid_flux_gradient(lambda_l, U_l, p)
% ql = k_l * Theta_l'(lambda_l)
    alpha_l = p.k_l / (p.rho_l * p.c_l);
    z = (lambda_l - U_l) / sqrt(alpha_l);
    den = erfc(z);
    ql = -(2 * p.k_l * (p.Tliq - p.Tinf) / sqrt(pi * alpha_l)) * exp(-z^2) / den;
end