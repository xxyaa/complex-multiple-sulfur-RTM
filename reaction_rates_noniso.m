
function J = reaction_rates_noniso(c, p, z, Ncell_local)
% Compute base reaction rates (non-isotopic)
SO4 = c.SO4; HS = c.HS; CH4 = c.CH4; S0 = c.S0;
FeS = c.FeS; FeS2 = c.FeS2; Sorg = c.Sorg; FeOx = c.FeOx;
Corg= c.Corg; Ac = c.Ac;

J = struct();
% MSR total volumetric rate (mol m^-3 s^-1)
N_SR_cells = p.kin.MSR.Ncell_fraction * Ncell_local;
v_hi = p.kin.MSR.vmax_hi; v_lo = p.kin.MSR.vmax_lo;
Kso4_hi = p.kin.MSR.K_SO4_hi; Kso4_lo = p.kin.MSR.K_SO4_lo; Kac = p.kin.MSR.K_Ac;
Fth = 1; % thermodynamic drive placeholder (can be refined)
csSRR = ( v_hi * SO4./(SO4 + Kso4_hi) + v_lo * SO4./(SO4 + Kso4_lo) ) .* ( Ac./(Ac + Kac) ) .* Fth;
J.MSR = N_SR_cells .* csSRR;

% AOM
J.AOM = N_SR_cells .* p.kin.AOM.vmax .* ( SO4./(SO4 + p.kin.AOM.K_SO4) ) .* ( CH4./(CH4 + p.kin.AOM.K_CH4) );

% MG
N_MG = max(Ncell_local * 0.01, 1); % small fraction methanogens
J.MG = N_MG .* p.kin.MG.vmax .* ( Ac./(Ac + p.kin.MG.K_Ac) );

% FeOx reduction to S0/FeS/FeS2 (use heuristic tau based on FeOx/S ratio)
ratio = FeOx ./ max(HS,1e-12);
tau = ones(size(ratio)) * 1.5;
tau(ratio < 1) = 0.5;
tau(ratio >=1 & ratio <=2) = 0.5 + 1.*(2 - ratio(ratio>=1 & ratio<=2));
tau(ratio > 2) = 1.5;
kFe = 0.693 ./ tau;
a = 0.3; b = 0.5; c = 0.2;
J.HS_FeOx_S0   = (a/9)  * kFe .* HS .* FeOx * 1e-3;
J.HS_FeOx_FeS  = (b/9)  * kFe .* HS .* FeOx * 1e-3;
J.HS_FeOx_FeS2 = (2*c/9)* kFe .* HS .* FeOx * 1e-3;

% Pyrite formation
J.FeS2_from_HS_FeS = p.kin.Py.k_HS_FeS .* HS .* FeS;
J.FeS2_from_S0_FeS = p.kin.Py.k_S0_FeS .* S0 .* (FeS.^2);

% S0 disproportionation
rate_disp = p.kin.Disp.k .* p.kin.Disp.Ncell_fraction .* S0 ./ (S0 + p.kin.Disp.K_S0);
J.S0_to_HS = 0.75 .* rate_disp;
J.S0_to_SO4 = 0.25 .* rate_disp;

% OMS
J.OMS_from_HS = p.kin.OMS.k_HS .* HS .* Corg;
J.OMS_from_S0 = p.kin.OMS.k_S0 .* S0 .* Corg;

% CH4 bubble loss
Csat = 1e-3;
Omega = CH4 ./ Csat;
J.CH4_bub = p.kin.CH4_bub.k .* max(0, Omega - 1);

% Corg decay to Ac (simplified)
J.Corg_to_Ac = 1e-7 .* Corg;

end
