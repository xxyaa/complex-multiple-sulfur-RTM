
function R = reaction_source_term_iso(name, J)
switch name
    case 'SO4_32'
        R = - J.MSR_32 - J.AOM_32 + J.S0_to_SO4_32;
    case 'SO4_34'
        R = - J.MSR_34 - J.AOM_34 + J.S0_to_SO4_34;
    case 'HS_32'
        R = + J.MSR_32 + J.AOM_32 - J.S0_to_HS_32 - J.OMS_from_HS_32 - J.FeS2_from_HS_FeS_32;
    case 'HS_34'
        R = + J.MSR_34 + J.AOM_34 - J.S0_to_HS_34 - J.OMS_from_HS_34 - J.FeS2_from_HS_FeS_34;
    case 'S0_32'
        R = + J.HS_FeOx_S0 - J.S0_to_HS_32 - J.S0_to_SO4_32 - J.FeS2_from_S0_FeS_32 - J.OMS_from_S0_32;
    case 'S0_34'
        R = + J.HS_FeOx_S0 - J.S0_to_HS_34 - J.S0_to_SO4_34 - J.FeS2_from_S0_FeS_34 - J.OMS_from_S0_34;
    case 'FeS'
        R = + J.HS_FeOx_FeS - J.FeS2_from_HS_FeS - J.FeS2_from_S0_FeS;
    case 'FeS2'
        R = + J.FeS2_from_HS_FeS + J.FeS2_from_S0_FeS;
    case 'Sorg'
        R = + J.OMS_from_HS + J.OMS_from_S0;
    case 'FeOx'
        R = - (J.HS_FeOx_S0 + J.HS_FeOx_FeS + J.HS_FeOx_FeS2);
    case 'Corg'
        R = - J.Corg_to_Ac - J.bulk.MSR;
    case 'Ac'
        R = + J.Corg_to_Ac - J.bulk.MSR - J.MG;
    otherwise
        R = 0;
end
end
