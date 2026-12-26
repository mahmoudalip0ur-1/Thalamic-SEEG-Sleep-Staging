function U = add_unit(U, name, ix, cls, sozEx)
% ADD_UNIT Append one evaluation unit (used by EVALUATION_UNITS).
if isempty(ix), return; end
U.Names{end+1} = name; U.Idx{end+1} = ix(:); U.Class(end+1) = string(cls); U.SOZEx(end+1) = sozEx;
end
