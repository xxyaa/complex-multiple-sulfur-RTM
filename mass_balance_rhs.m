
function dYdt = mass_balance_rhs(~, Y, p)
names = species_names(); nv = numel(names); Nz = p.domain.Nz;
z = linspace(0,p.domain.zmax,Nz)'; dz = z(2)-z(1);
C = reshape(Y, nv, Nz)'; dCdt = zeros(size(C));
phi = porosity_profile(z,p); Ncell = cell_density(z,p);

for i = 2:Nz-1
    s = struct();
    for k = 1:nv; s.(names{k}) = C(i,k); end
    J = reaction_rates_iso(s, p, z(i), Ncell(i));
    for k = 1:nv
        name = names{k}; Ci = C(i,k); Cup = C(i-1,k); Cdn = C(i+1,k);
        isSolid = ismember(name, p.domain.solid_species);
        if isSolid
            D_b = p.transport.Db;
            diff_term = ((Cup - 2*Ci + Cdn) * D_b) / dz^2;
            adv = p.transport.v * (1 - phi(i));
            adv_term = - adv * (Cdn - Cup) / (2*dz);
        else
            if isfield(p.diffusion, name)
                Dmol = p.diffusion.(name);
            else
                if contains(name,'SO4') Dmol = p.diffusion.SO4_32; elseif contains(name,'HS') Dmol = p.diffusion.HS_32; else Dmol = p.diffusion.CH4; end
            end
            D_eff = phi(i) * Dmol + p.transport.Db;
            diff_term = ((Cup - 2*Ci + Cdn) * D_eff) / dz^2;
            adv = p.transport.v * phi(i);
            adv_term = - adv * (Cdn - Cup) / (2*dz);
        end
        R = reaction_source_term_iso(name, J);
        dCdt(i,k) = diff_term + adv_term + R;
    end
end

% top boundary relaxation for SO4 isotopes
alpha = 1e-5;
d_top = zeros(1,nv);
idx_SO4_32 = find(strcmp(names,'SO4_32')); idx_SO4_34 = find(strcmp(names,'SO4_34'));
SW_SO4 = p.boundary.SO4_sw; % mol m^-3 (since 1 mM = 1 mol m^-3)
d_top(idx_SO4_32) = alpha * (SW_SO4*(1-p.iso.S34_frac) - C(1, idx_SO4_32));
d_top(idx_SO4_34) = alpha * (SW_SO4*(p.iso.S34_frac) - C(1, idx_SO4_34));
dCdt(1,:) = d_top;
dCdt(end,:) = 0;
dYdt = reshape(dCdt', nv*Nz, 1);
end
