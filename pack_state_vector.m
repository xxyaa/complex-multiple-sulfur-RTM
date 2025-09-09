
function vec = pack_state_vector(s, names)
n = numel(names); vec = zeros(n,1);
for k=1:n; vec(k) = s.(names{k}); end
end
