function PE = ordinal_counts(xe, keep, B, nBlk)
% ORDINAL_COUNTS Counts of the six order-3 ordinal patterns per block.
% Patterns are coded 4*(a<b) + 2*(b<c) + (a<c); the last two samples have no pattern (code 255).
a = xe(1:end-2); b = xe(2:end-1); c = xe(3:end);
code = [uint8(a < b) * 4 + uint8(b < c) * 2 + uint8(a < c); 255; 255];
PE = histc(single(reshape(code(keep), B, nBlk)), [0 2 3 4 5 7], 1);
end
