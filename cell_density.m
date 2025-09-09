
function Ncell = cell_density(z, p)
b = 1e8; m = -0.5;
z_adj = max(z, 1e-6);
Ncell = b .* (z_adj .^ m); Ncell = Ncell * 1e6; % convert cell cm^-3 to cell m^-3
end
