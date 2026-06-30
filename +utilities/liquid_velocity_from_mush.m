
function U_l = liquid_velocity_from_mush(Gs, Theta_eta_lambda_l, p)
    A = p.c_m + p.L / (p.Tliq - p.Tsol);
    beta = (p.rho_l - p.rho_s) / (p.Tliq - p.Tsol);
    U_l = beta * p.k_m / (2 * p.rho_l * p.rho_s * A) * (Gs - Theta_eta_lambda_l);
end