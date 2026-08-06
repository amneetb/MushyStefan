% MUSHY_SIMILARITY_BVP5C_CONTINUATION_MAIN
% Solve the reduced mush-region similarity BVP for a 1D mushy Stefan problem
% with variable density using bvp5c.
%
% Governing similarity ODE after eliminating the mush velocity V(eta):
%
%   k_m*Theta'' + 2*rho_l*rho_s*A/rho(Theta) *
%   ( eta - beta*k_m/(2*rho_l*rho_s*A) * ( Gs(lambda_s) - Theta' ) ) * Theta' = 0
%
% on eta in [lambda_s, lambda_l].
%
% Unknown parameters: lambda_s, lambda_l.
%
% Boundary conditions:
%   Theta(lambda_s) = Tsol
%   Theta'(lambda_s) = Gs(lambda_s)
%   Theta(lambda_l) = Tliq
%   k_m*Theta'(lambda_l) = q_l(lambda_l, U_l),
%   U_l = beta*k_m/(2*rho_l*rho_s*A) * (Gs(lambda_s) - Theta'(lambda_l))
%
% The solid and liquid similarity solutions are handled analytically through
% the endpoint flux matching conditions.

    clc;
    clearvars;

    p0 = get_default_params();

    % Initial guesses for similarity interface locations
    opts_eq = optimoptions('lsqnonlin', ...
    'Display', 'iter', ...
    'FunctionTolerance', 1e-12, ...
    'StepTolerance', 1e-12, ...
    'MaxFunctionEvaluations', 2000);
    peq = p0;
    peq.rho_l = [];
    peq.rho_s = [];
    peq.rho = p0.rho_s;
    peq.alpha_s = peq.k_s / (peq.rho * peq.c_s);
    peq.alpha_l = peq.k_l / (peq.rho * peq.c_l);
    peq.alpha_m = peq.k_m / (peq.rho * (peq.c_m + peq.L / (peq.Tliq - peq.Tsol)));

    x0eq = [1e-5; 1e-4];
    xeq = lsqnonlin(@(x) equalDensityResidual(x, peq), x0eq, [], [], opts_eq);

    lambda_s_guess = xeq(1)
    lambda_l_guess = xeq(2)

    % Initial guess for Theta on xi in [0,1]
    xi_mesh = linspace(0,1,500);
    par_guess = [lambda_s_guess; lambda_l_guess];
    solinit = bvpinit(xi_mesh, @(xi) guess_profile(xi, par_guess, p0), par_guess);

    % Here we use solution of the easy case as an initial guess to solve 
    % for progressively harder cases of larger density ratio.
    RhoS = [p0.rho_s, 4.5, 4.2, 4.1, 3.8, 3.5,...
            3.2, 3, 2.8, 2.5, 2.4, 2.3, 2.2, 2.1,...
            2.0, 1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3,...
            1.2, 1.1, 1.05, 1];
    sol_prev = solinit;
    pnew = [];

    for n = 1:numel(RhoS)

        pnew = p0;
        pnew.rho_s = RhoS(n);

        fprintf('\n============================================\n');
        fprintf('Solving for rho_s = %.6f, rho_l = %.6f\n', pnew.rho_s, pnew.rho_l);
        fprintf('============================================\n');

        opts = bvpset('RelTol',1e-6, 'AbsTol',1e-8, 'NMax',50000, 'Stats','on');

        sol = bvp5c(@(xi,y,par) mushy_similarity_ode(xi,y,par,pnew), ...
                @(ya,yb,par) mushy_similarity_bc(ya,yb,par,pnew), ...
                sol_prev, opts);

        fprintf('lambda_s = %.10f\n', sol.parameters(1));
        fprintf('lambda_l = %.10f\n', sol.parameters(2));
        fprintf('width    = %.10f\n', sol.parameters(2)-sol.parameters(1));

        sol_prev = sol;
    end



    lambda_s = sol.parameters(1);
    lambda_l = sol.parameters(2);

    % Get eta/lambda value where T = Tref within the mush
    [xi_m, lambda_m] = utilities.xi_eta_from_temperature(sol, pnew.Tref, lambda_s, lambda_l, 'fzero');

    fprintf('Solved similarity BVP.\n');
    fprintf('rho_s = %.10f\n', pnew.rho_s);
    fprintf('lambda_s = %.10f\n', lambda_s);
    fprintf('lambda_l = %.10f\n', lambda_l);
    fprintf('lambda_m = %.10f\n', lambda_m);

    % Post-processing on a dense xi grid
    xi = linspace(0,1,400);
    Y = deval(sol, xi);
    Theta = Y(1,:);
    Theta_eta = Y(2,:);
    eta = lambda_s + (lambda_l - lambda_s) * xi;

    Gs = utilities.solid_flux_gradient(lambda_s, pnew);
    B  = beta_coeff(pnew) * pnew.k_m / (2 * pnew.rho_l * pnew.rho_s * A_coeff(pnew));
    V  = B * (Gs - Theta_eta);
    U_l = V(end);

    fprintf('U_l      = %.10f\n', U_l);
    fprintf('Theta''(lambda_s) = %.10f\n', Theta_eta(1));
    fprintf('Theta''(lambda_l) = %.10f\n', Theta_eta(end));

    % Reconstruct solid/liquid similarity profiles for reference
    eta_s = linspace(0, lambda_s, 200);
    Theta_s = solid_profile(eta_s, lambda_s, pnew);

    eta_l = linspace(lambda_l, lambda_l + 12*(lambda_l - lambda_s), 200);
    Theta_l = liquid_profile(eta_l, lambda_l, U_l, pnew);

    figure;
    plot(eta_s, Theta_s, 'LineWidth', 1.5); hold on;
    plot(eta, Theta, 'LineWidth', 1.8); hold on;
    plot(eta_l, Theta_l, 'LineWidth', 1.5);
    xline(lambda_s, '--');
    xline(lambda_l, '--');
    xlabel('\eta'); ylabel('\Theta(\eta)');
    legend('Solid', 'Mush', 'Liquid', 'Location', 'best');
    title('Similarity temperature profiles');
    grid on;

    figure;
    plot(eta, V, 'LineWidth', 1.8);
    xline(lambda_s, '--');
    xline(lambda_l, '--');
    xlabel('\eta'); ylabel('V(\eta)');
    title('Reduced mush velocity function');
    grid on;


% ============================================================
% EQUAL-DENSITY INITIALIZATION
% ============================================================
function R = equalDensityResidual(x, p)
lambda_s = x(1);
lambda_l = x(2);

 if lambda_s <= 0 || lambda_l <= lambda_s
     R = 1e6 * ones(2,1);
     return;
 end

ms = 1 / p.alpha_s;
mm = 1 / p.alpha_m;
ml = 1 / p.alpha_l;

den = erf(sqrt(mm) * lambda_l) - erf(sqrt(mm) * lambda_s);
 if den <= 0
     R = 1e6 * ones(2,1);
     return;
 end

left_solid = (2 * p.k_s * (p.Tsol - p.T0) * sqrt(ms) / sqrt(pi)) ...
    * exp(-ms * lambda_s^2) / erf(sqrt(ms) * lambda_s);

left_mush = (2 * p.k_m * (p.Tliq - p.Tsol) * sqrt(mm) / sqrt(pi)) ...
    * exp(-mm * lambda_s^2) / den;

right_mush = (2 * p.k_m * (p.Tliq - p.Tsol) * sqrt(mm) / sqrt(pi)) ...
    * exp(-mm * lambda_l^2) / den;

right_liq = (2 * p.k_l * (p.Tinf - p.Tliq) * sqrt(ml) / sqrt(pi)) ...
    * exp(-ml * lambda_l^2) / erfc(sqrt(ml) * lambda_l);

R1 = left_solid - left_mush;
R2 = right_mush - right_liq;

% For scaling residuals
S1 = max(1.0, abs(left_solid));
S2 = max(1.0, abs(right_liq));

R = [
    R1 / S1;
    R2 / S2
];
end

function sol = buildEqualDensityInitialSol(lambda_s, lambda_l, xi_mesh, peq)

Delta = lambda_l - lambda_s;

Theta = zeros(size(xi_mesh));
q = zeros(size(xi_mesh));

mm = 1 / peq.alpha_m;
den = erf(sqrt(mm) * lambda_l) - erf(sqrt(mm) * lambda_s);

for i = 1:numel(xi_mesh)
    xi = xi_mesh(i);
    eta = lambda_s + Delta * xi;

    Theta(i) = peq.Tsol + (peq.Tliq - peq.Tsol) * ...
        (erf(sqrt(mm) * eta) - erf(sqrt(mm) * lambda_s)) / den;
    q(i) = (2 * (peq.Tliq - peq.Tsol) * sqrt(mm) / sqrt(pi)) * exp(-mm * eta^2) / den;
end

sol = struct();
sol.x = xi_mesh;
sol.y = [Theta; q];
sol.parameters(1) = lambda_s;
sol.parameters(2) = lambda_l;

end

function y = guess_profile(xi, par, p)
    lambda_s = par(1);
    lambda_l = par(2);
    Delta = lambda_l - lambda_s;
    if Delta <= 0
        Delta = 0.1;
    end

    Theta = p.Tsol + (p.Tliq - p.Tsol) * xi;
    dTheta_deta = (p.Tliq - p.Tsol) / Delta;
    y = [Theta; dTheta_deta];
end

function p = get_default_params()
% Aluminum-like parameters.
    p.rho_s = 5.0;      % kg/m^3
    p.rho_l = 2700.0;      % kg/m^3
    p.c_s   = 910.0;       % J/(kg K)
    p.c_m   = 1000.0;      % J/(kg K)
    p.c_l   = 1042.4;      % J/(kg K)
    p.k_s   = 211.0;       % W/(m K)
    p.k_m   = 130.0;       % W/(m K)
    p.k_l   = 91.0;        % W/(m K)
    p.L     = 383840;      % J/kg

    % Mush interval: 
    p.Tref =  933.6;  % melting temperature
    p.Tsol =  p.Tref - 5;       % K
    p.Tliq =  p.Tref + 5;       % K

    % Outer similarity boundary temperatures
    p.T0    = 800.0;       % K, left solid boundary at eta = 0
    p.Tinf  = 1000.0;      % K, far-field liquid temperature as eta -> inf
end

function alpha_s = alpha_s_coeff(p)
    alpha_s = p.k_s / (p.rho_s * p.c_s);
end

function alpha_l = alpha_l_coeff(p)
    alpha_l = p.k_l / (p.rho_l * p.c_l);
end

function A = A_coeff(p)
    A = p.c_m + p.L / (p.Tliq - p.Tsol);
end

function beta = beta_coeff(p)
    beta = (p.rho_l - p.rho_s) / (p.Tliq - p.Tsol);
end


function Theta_s = solid_profile(eta, lambda_s, p)
    alpha_s = alpha_s_coeff(p);
    den = erf(lambda_s / sqrt(alpha_s));
    Theta_s = p.T0 + (p.Tsol - p.T0) .* erf(eta / sqrt(alpha_s)) ./ den;
end

function Theta_l = liquid_profile(eta, lambda_l, U_l, p)
    alpha_l = alpha_l_coeff(p);
    z0 = (lambda_l - U_l) / sqrt(alpha_l);
    den = erfc(z0);
    Theta_l = p.Tinf + (p.Tliq - p.Tinf) .* erfc((eta - U_l) / sqrt(alpha_l)) ./ den;
end
