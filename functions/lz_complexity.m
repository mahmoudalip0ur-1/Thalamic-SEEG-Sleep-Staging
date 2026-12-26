function c = lz_complexity(Bin)
% LZ_COMPLEXITY Lempel-Ziv complexity (LZ76, Kaspar-Schuster) of every column of a logical matrix.
[n, m] = size(Bin);
c = ones(1, m); l = ones(1, m); i = zeros(1, m); k = ones(1, m); kmax = ones(1, m);
act = 1:m; off = (0:m-1) * n; alive = true(1, m);
while ~isempty(act)
    eq = Bin(i(act) + k(act) + off(act)) == Bin(l(act) + k(act) + off(act));
    a1 = act(eq);                                   % match: extend
    k(a1) = k(a1) + 1;
    fin1 = a1(l(a1) + k(a1) > n);
    c(fin1) = c(fin1) + 1;
    a0 = act(~eq);                                  % mismatch
    kmax(a0) = max(kmax(a0), k(a0));
    i(a0) = i(a0) + 1;
    e = a0(i(a0) == l(a0));                         % component finished
    c(e) = c(e) + 1; l(e) = l(e) + kmax(e);
    fin2 = e(l(e) + 1 > n);
    rst = e(l(e) + 1 <= n);
    i(rst) = 0; k(rst) = 1; kmax(rst) = 1;
    ne = a0(i(a0) ~= l(a0)); k(ne) = 1;
    alive([fin1 fin2]) = false;
    act = act(alive(act));
end
end
