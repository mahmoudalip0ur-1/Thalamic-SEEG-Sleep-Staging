function [st, hemi, sfx] = parse_label(lab)
% PARSE_LABEL Split an atlas label into structure and hemisphere ("Hippocampus L").
lab = strtrim(regexprep(char(lab), '\s*\((bad channel|AAL3)\)', ''));
sfx = "";
t = regexp(lab, '^(.*)\s([LR])$', 'tokens', 'once');
if isempty(t), st = string(lab); hemi = ""; else, st = string(t{1}); hemi = string(t{2}); end
end
