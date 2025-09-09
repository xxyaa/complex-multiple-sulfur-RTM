
function alpha = effective_micro_fractionation(key, csSRR, p)
% EFFECTIVE_MICRO_FRACTIONATION (mechanistic metabolic-isotopic model)
% This function implements a simplified but mechanistic version of the metabolic-isotopic
% model described in the Supplementary Materials. It computes an effective sulfur isotope
% fractionation factor (alpha = k34/k32) for microbial sulfate reduction (MSR) and AOM
% based on cellular energetics and cell-specific sulfate reduction rate (csSRR).
%
% Caveats:
% - The real paper embeds a detailed metabolic/isotopic model calibrated to culture data.
%   Here we implement the core steps used in that approach:
%     1) compute reaction free energy ΔG (J mol^-1) for the catabolic reaction using a
%        standard ΔG0 and local concentrations (approximate reaction quotient Q);
%     2) compute energy available per reaction and per cell at given csSRR;
%     3) estimate ATP production rate per cell and compare to ATP demand to infer
%        degree to which enzymatic reversibility / internal equilibration occurs;
%     4) map that degree to an effective epsilon (permil) using an empirical curve
%        anchored by equilibrium fractionation (epsilon_eq) and a maximum kinetic
%        fractionation observed in culture (eps_max).
% - Parameter choices (ΔG0, epsilon_eq, ATP costs) are chosen to be consistent with
%   values cited in the Supplementary Materials and referenced literature, but may
%   require tuning for exact reproduction of paper figures.
%
% Inputs:
%   key     - 'MSR' or 'AOM' (string)
%   csSRR   - cell-specific sulfate reduction rate (mol cell^-1 s^-1)
%   p       - parameter struct from parameters.m
%
% Output:
%   alpha   - effective isotope fractionation factor (ratio, ~1 + eps/1000)

R = p.constants.R;
T = p.env.T0;

% default outputs
alpha = 1.0;

% small floor to avoid numerical issues
cs = max(csSRR, 1e-40);

switch key
    case 'MSR'
        % 1) thermodynamic terms
        % Use standard ΔG0 (J/mol) for acetate-driven sulfate reduction (approx. -47 kJ/mol)
        DG0 = -47e3; % J/mol, approximate for organoclastic MSR (acetate + SO4 -> H2S + HCO3)
        % Approximate reaction quotient Q using concentrations proxies.
        % We don't have full DIC speciation here; use simple proxy: Q ~ [HS]*[HCO3]^2 / ([Ac]*[SO4])
        % To avoid log(0) use small floors
        Ac = 1e-6; SO4 = 1e-3; HS = 1e-6; HCO3 = 1e-2;
        % If csSRR is small we assume near-environmental concentrations; otherwise use floors
        Q = (HS .* (HCO3.^2)) ./ (Ac .* SO4);
        DG = DG0 + R*T .* log(max(Q, 1e-30));
        % 2) energy per reaction and per cell
        % energy available per mole of substrate is -DG (positive energy harvest)
        energy_per_reaction = max(-DG, 0); % J per mol reaction
        % csSRR is mol reaction per cell per s; energy per cell per s:
        energy_per_cell_s = cs * energy_per_reaction; % J cell^-1 s^-1
        % 3) ATP production rate per cell (mol ATP per cell per s)
        % approximate ATP per reaction = chi (stoichiometric number) * m (ATP yield fraction)
        chi = p.thermo.chi_MSR; % average stoichiometric number (paper uses chi ~6)
        DG_ATP = p.thermo.DG_ATP; % J per mol ATP (~45 kJ/mol)
        % maximum theoretical ATP per mol substrate = energy_per_reaction / DG_ATP (mol ATP per mol reaction)
        ATP_yield_per_reaction = max(energy_per_reaction / DG_ATP, 0);
        % ATP per cell per s = csSRR * ATP_yield_per_reaction
        ATP_prod_cell_s = cs * ATP_yield_per_reaction; % mol ATP cell^-1 s^-1
        % convert to molecules per s or compare to a reference ATP demand
        % set an empirical ATP demand rate per cell (mol ATP cell^-1 s^-1) for maintenance
        ATP_demand_ref = 1e-17; % mol ATP cell^-1 s^-1 (tunable)
        % 4) degree of reversibility / approach to equilibrium
        % If ATP production is low relative to demand, enzymes operate nearer to equilibrium -> larger fractionation
        frac = ATP_prod_cell_s ./ (ATP_prod_cell_s + ATP_demand_ref); % 0..1, higher -> more kinetic limitation (less fractionation)
        % Map frac to epsilon (permil). Use bounds eps_min..eps_max from parameters.
        eps_max = p.iso.eps_max_MSR; eps_min = p.iso.eps_min_MSR;
        % We expect larger fractionation when frac is small (low ATP_prod) -> map inversely
        eps = eps_min + (eps_max - eps_min) .* (1 - frac); % permil
        alpha = 1 + eps/1000;
    case 'AOM'
        % For AOM use similar logic but with reaction ΔG0 ~ -30 kJ/mol and smaller eps range
        DG0 = -30e3;
        Ac = 1e-6; SO4 = 1e-3; HS = 1e-6; CH4 = 1e-3;
        Q = 1./(SO4 .* CH4); DG = DG0 + R*T .* log(max(Q,1e-30));
        energy_per_reaction = max(-DG, 0);
        energy_per_cell_s = cs * energy_per_reaction;
        ATP_yield_per_reaction = max(energy_per_reaction / p.thermo.DG_ATP, 0);
        ATP_prod_cell_s = cs * ATP_yield_per_reaction;
        ATP_demand_ref = 1e-17;
        frac = ATP_prod_cell_s ./ (ATP_prod_cell_s + ATP_demand_ref);
        % AOM epsilon smaller
        eps_max = 20; eps_min = 2;
        eps = eps_min + (eps_max - eps_min) .* (1 - frac);
        alpha = 1 + eps/1000;
    otherwise
        alpha = 1.0;
end
end
