function c = label_class(lab)
% LABEL_CLASS Tissue class of an atlas label: THAL, WM, GM, EXCL or NONE.
if startsWith(lab, "Thalamus"), c = "THAL";
elseif startsWith(lab, "White matter"), c = "WM";
elseif startsWith(lab, "Extradural") || startsWith(lab, "CSF"), c = "EXCL";
elseif lab == "", c = "NONE";
else, c = "GM";
end
end
