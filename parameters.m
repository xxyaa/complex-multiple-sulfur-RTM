
function p = parameters()
% PARAMETERS with unit conversion and phys constants
% Values taken from Supplementary Table S3 & text; units and conversions applied

% domain
p.domain.zmax = 50;    % m
p.domain.Nz   = 201;   % grid points

% time
p.time.t_end = 1e7;    % s

% physical constants
p.phys.rho_sed = 2650;    % kg m^-3 (sediment grain density)
p.constants.M_C = 12e-3;  % kg mol^-1 (carbon)
p.constants.M_Fe = 55.845e-3; % kg mol^-1 (iron)

% boundary (units as in Supplement: SO4 in mM, O2 in µM)
p.boundary.SO4_sw_mM = 28.0;   % mM (will be converted to mol m^-3 below)
p.boundary.O2_sw_uM  = 200.0;  % µM

% convert to internal units (mol m^-3)
p.boundary.SO4_sw = p.boundary.SO4_sw_mM * 1.0;   % 1 mM = 1 mol m^-3
p.boundary.O2_sw  = p.boundary.O2_sw_uM * 1e-3;  % µM -> mol m^-3

% defaults (given as wt% in Table S3)
p.default.Corg_wt = 2.0;  % wt%
p.default.FeOx_wt = 2.0;  % wt%
% convert wt% -> mol m^-3 of bulk sediment:
% mass of C per m3 sediment = wt%/100 * rho_sed (kg m^-3)
% moles per m3 = mass / M_C
p.default.Corg0 = (p.default.Corg_wt/100) * p.phys.rho_sed / p.constants.M_C; % mol m^-3 (solid basis)
p.default.FeOx0 = (p.default.FeOx_wt/100) * p.phys.rho_sed / p.constants.M_Fe; % mol m^-3 (solid basis)

% Sorg initial (as mol per m^3 solid)
p.default.Sorg0 = 1e-3;   % placeholder mol m^-3 solid
p.default.Ac0   = 5e-6;   % 5 µM -> mol m^-3 (treat as porewater conc if needed)

% porosity
p.porosity.phi0 = 0.6;
p.porosity.scalel = 1333;

% transport
p.transport.v = 1e-3 / (365*24*3600); % 1e-3 m y^-1 -> m s^-1
p.transport.Db = 1e-10; % m^2/s

% diffusion (m^2/s)
p.diffusion.SO4_32 = 1.2e-9;
p.diffusion.SO4_34 = p.diffusion.SO4_32 * (1 - 0.017); % slight isotope effect (approx)
p.diffusion.HS_32  = 1.5e-9;
p.diffusion.HS_34  = p.diffusion.HS_32 * (1 - 0.017);
p.diffusion.CH4    = 1.6e-9;
p.diffusion.Ac     = 1.0e-9;

% kinetics (convert fmol cell^-1 d^-1 -> mol cell^-1 s^-1)
fmol_to_mol = 1e-15; day_to_s = 24*3600;
p.kin.MSR.vmax_hi = 200 * fmol_to_mol / day_to_s;
p.kin.MSR.vmax_lo = 200 * fmol_to_mol / day_to_s;
p.kin.MSR.K_SO4_hi = 2.5e-6;   % 2.5 µM
p.kin.MSR.K_SO4_lo = 316e-6;   % 316 µM
p.kin.MSR.K_Ac = 3e-6;         % 3 µM
p.kin.MSR.Ncell_fraction = 0.10; % fraction of cells that are sulfate reducers (10%)

p.kin.AOM.vmax = 200 * fmol_to_mol / day_to_s;
p.kin.AOM.K_SO4 = 0.5e-3; % 0.5 mM
p.kin.AOM.K_CH4 = 5e-3;   % 5 mM

p.kin.MG.vmax = 50 * fmol_to_mol / day_to_s;
p.kin.MG.K_Ac = 50e-6;

% Disproportionation
p.kin.Disp.k = 20 * fmol_to_mol / day_to_s;
p.kin.Disp.K_S0 = 1e-7;
p.kin.Disp.Ncell_fraction = 0.10;

% CH4 bubbling
p.kin.CH4_bub.k = 0.693 / (1*24*3600); % 1 day half-life

% pyrite formation
p.kin.Py.k_HS_FeS = 1e-3;
p.kin.Py.k_S0_FeS = 1e-2;

% FeOx reduction scaling
p.kin.FeOx.k_scale = 1e-3;

% oxidation constants (example scaling)
p.kin.k_CH4_O2 = 0.4e-1 / day_to_s; % 0.04 d^-1
p.kin.k_FeS2_O2_base = 0.693 / (146.8); % placeholder

% thermodynamics & microbial isotope model parameters
p.thermo.DG_ATP = 45e3; % J mol^-1
p.thermo.chi_MSR = 6;
p.thermo.m_MSR = 1;
% microbial isotope empirical mapping parameters (to map csSRR -> εmic)
p.iso.eps_max_MSR = 70;    % max fractionation (permil)
p.iso.cs_half_MSR = 1e-16; % cell-specific rate at half-max effect (mol cell^-1 s^-1)
p.iso.eps_min_MSR = 5;     % minimum fractionation (permil) at very high csSRR

% isotopes (34S fraction)
p.iso.S34_frac = 0.045; % natural abundance ~4.5% 34S fraction
p.iso.alpha_sulfide_oxidation = 0.995; % example alpha for sulfide oxidation by O2
p.iso.alpha_disp_S_to_HS = 0.993;
p.iso.alpha_disp_S_to_SO4 = 1.020;
p.iso.alpha_OMS = 1.0;

% domain solid species list (used in mass balance)
p.domain.solid_species = {'FeS','FeS2','Sorg'};

% environment
p.env.T0 = 278 + 5; % K (5 C)

end
