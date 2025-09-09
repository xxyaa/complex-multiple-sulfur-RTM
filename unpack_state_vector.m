
function s = unpack_state_vector(vec, names)
s = struct(); for k=1:numel(names); s.(names{k}) = vec(k); end
end
