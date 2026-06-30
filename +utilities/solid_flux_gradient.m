function Gs = solid_flux_gradient(lambda_s, p)
    alpha_s = p.k_s / (p.rho_s * p.c_s);
    den = erf(lambda_s / sqrt(alpha_s));

    Gs = (2 * p.k_s * (p.Tsol - p.T0) / (p.k_m * sqrt(pi * alpha_s))) * ...
         exp(-(lambda_s^2) / alpha_s) / den;
end