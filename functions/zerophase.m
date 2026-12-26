function y = zerophase(sos, x, padN)
% ZEROPHASE Zero-phase second-order-section filtering with odd-reflection padding.
n  = min(numel(x) - 1, padN);
xp = [2*x(1) - x(n+1:-1:2); x; 2*x(end) - x(end-1:-1:end-n)];
y  = flipud(sosfilt(sos, flipud(sosfilt(sos, xp))));
y  = y(n+1:end-n);
end
