
function phi = porosity_profile(z, p)
phi = p.porosity.phi0 .* exp(- z ./ p.porosity.scalel );
end
