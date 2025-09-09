
function J = reaction_rates_iso(c, p, z, Ncell_local)
% reaction_rates_iso - compute reaction rates and isotopic splits using effective micro fractionation

% reconstruct bulk pools
SO4 = c.SO4_32 + c.SO4_34;
HS  = c.HS_32 + c.HS_34;
S0  = c.S0_32 + c.S0_34;
Ac  = c.Ac;
Corg = c.Corg;

% compute base J using reaction_rates_noniso (keeps code organized)
Jbase = reaction_rates_noniso(struct('SO4',SO4,'HS',HS,'CH4',c.CH4,'S0',S0,'FeS',c.FeS,'FeS2',c.FeS2,'Sorg',c.Sorg,'FeOx',c.FeOx,'Corg',Corg,'Ac',Ac), p, z, Ncell_local);

% compute csSRR (cell-specific sulfate reduction rate) in mol cell^-1 s^-1
% Jbase.MSR is total volumetric rate (mol m^-3 s^-1). csSRR = Jbase.MSR / (N_SR_cells)
N_SR_cells = p.kin.MSR.Ncell_fraction * Ncell_local;
csSRR = 0;
if N_SR_cells > 0
    csSRR = Jbase.MSR ./ N_SR_cells;
end

% get micro fractionation alpha for MSR and AOM using csSRR
alpha_MSR = effective_micro_fractionation('MSR', csSRR, p);
alpha_AOM = effective_micro_fractionation('AOM', Jbase.AOM, p);

% Now split the sulfur-related J's using alpha values
f34 = p.iso.S34_frac;

% MSR: consumes SO4 -> produces HS (stoichiometry matters but we split flux for isotope bookkeeping)
J.MSR_total = Jbase.MSR;
% split: J_34 proportional to reactant composition adjusted by alpha
den_MSR = (1 - f34) + f34 * alpha_MSR;
J.MSR_34 = J.MSR_total * (f34 * alpha_MSR) / den_MSR;
J.MSR_32 = J.MSR_total - J.MSR_34;

% AOM splitting similarly
J.AOM_total = Jbase.AOM;
den_AOM = (1 - f34) + f34 * alpha_AOM;
J.AOM_34 = J.AOM_total * (f34 * alpha_AOM) / den_AOM;
J.AOM_32 = J.AOM_total - J.AOM_34;

% S0 disproportionation splits (use provided alpha_disp)
J.S0_to_HS_total = Jbase.S0_to_HS; J.S0_to_SO4_total = Jbase.S0_to_SO4;
J.S0_to_HS_34 = J.S0_to_HS_total * (f34 * p.iso.alpha_disp_S_to_HS) / ((1-f34) + f34 * p.iso.alpha_disp_S_to_HS);
J.S0_to_HS_32 = J.S0_to_HS_total - J.S0_to_HS_34;
J.S0_to_SO4_34 = J.S0_to_SO4_total * (f34 * p.iso.alpha_disp_S_to_SO4) / ((1-f34) + f34 * p.iso.alpha_disp_S_to_SO4);
J.S0_to_SO4_32 = J.S0_to_SO4_total - J.S0_to_SO4_34;

% OMS (assume no fractionation for simplicity)
J.OMS_from_HS_34 = Jbase.OMS_from_HS * f34; J.OMS_from_HS_32 = Jbase.OMS_from_HS - J.OMS_from_HS_34;
J.OMS_from_S0_34 = Jbase.OMS_from_S0 * f34; J.OMS_from_S0_32 = Jbase.OMS_from_S0 - J.OMS_from_S0_34;

% Pyrite formation assume negligible fractionation
J.FeS2_from_HS_FeS_34 = Jbase.FeS2_from_HS_FeS * f34; J.FeS2_from_HS_FeS_32 = Jbase.FeS2_from_HS_FeS - J.FeS2_from_HS_FeS_34;
J.FeS2_from_S0_FeS_34 = Jbase.FeS2_from_S0_FeS * f34; J.FeS2_from_S0_FeS_32 = Jbase.FeS2_from_S0_FeS - J.FeS2_from_S0_FeS_34;

% carry over non-S J's
J.CH4_bub = Jbase.CH4_bub;
J.Corg_to_Ac = Jbase.Corg_to_Ac;
J.MG = Jbase.MG;
J.HS_FeOx_S0 = Jbase.HS_FeOx_S0;
J.HS_FeOx_FeS = Jbase.HS_FeOx_FeS;
J.HS_FeOx_FeS2 = Jbase.HS_FeOx_FeS2;
J.HS_FeOx_total = Jbase.HS_FeOx_S0 + Jbase.HS_FeOx_FeS + Jbase.HS_FeOx_FeS2;

% store bulk for diagnostics
J.bulk = Jbase;
end
