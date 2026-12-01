function v12_matchlength()
%V12_MATCHLENGTH  Module V12.5: examples for the match-length law and for
%   the two order profiles (Section II and the remark on two order
%   decompositions in Section III of the paper).
%   (a) The string 1100111101000011: cumulative counts N_0..N_5 and the
%       exact-length bins N_k - N_{k+1}.  The bin k = 3 is empty although
%       the suffix is matched up to order 4.
%   (b) Fair bits, n up to 1e6.  The moving-origin match length L_n is
%       computed for every n by an online suffix automaton.  The mean of
%       L_n/log2(n) stays near 1, while its maximum over each decade
%       approaches 2: L_n/log n converges in probability, not almost surely.
%   (c) Circulant testbed (A = 4, delta = 0.35): frequency of empty
%       exact-length bins below L_t, and their distance from L_t.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
% (a)
x = [1 1 0 0 1 1 1 1 0 1 0 0 0 0 1 1]; n = numel(x);
ell = matchlens(x, n);                 % ell(m+1), m = 0..n-1
N = arrayfun(@(k) sum(ell >= k), 0:5);
printf('(a) N_0..N_5 = %s, exact bins N_k-N_{k+1} = %s\n', mat2str(N), mat2str(N(1:5)-N(2:6)));
% (b)
rand('state', 2026); Nb = 1e6; b = (rand(1, Nb) < 0.5) + 1;   % symbols 1,2
L = suffix_automaton_L(b);
r = L ./ log2(max(2, 1:Nb));
for dec = [3 4 5]
  idx = (10^dec):(min(10^(dec+1), Nb) - 1);
  printf('(b) n in [1e%d,1e%d): mean L_n/log2 n = %.3f, max = %.3f\n', dec, dec+1, mean(r(idx)), max(r(idx)));
end
% (c)
A = 4; d = 0.35; tot = 0; withempty = 0; dist = zeros(1, 20);
for sd = 1:8
  y = gen_markov(4000, A, d, sd);
  for t = 2000:10:3990
    e = matchlens(y, t); Lt = max(e);
    Nk = arrayfun(@(k) sum(e >= k), 0:(Lt+1));
    ex = Nk(1:end-1) - Nk(2:end);                 % exact bins k = 0..Lt
    emp = find(ex(1:Lt) == 0) - 1;                % empty bins with k < L_t
    tot += 1; withempty += ~isempty(emp);
    for k = emp, dist(Lt - k) += 1; end
  end
end
printf('(c) steps %d, fraction with an empty bin below L_t: %.3f\n', tot, withempty/tot);
printf('    distance L_t - k of empty bins, counts for 1..6: %s\n', mat2str(dist(1:6)));
end

function L = suffix_automaton_L(s)
% L(n) = length of the longest suffix of s(1..n) that also occurs ending
% before n (the length of the suffix-link target of the newest state).
n = numel(s); K = max(s); maxst = 2*n + 2;
nxt = zeros(maxst, K, 'int32'); link = zeros(maxst, 1, 'int32'); len = zeros(maxst, 1, 'int32');
link(1) = 0; sz = 1; last = 1; L = zeros(1, n);
for i = 1:n
  c = s(i); sz = sz + 1; cur = sz; len(cur) = len(last) + 1;
  p = last;
  while p > 0 && nxt(p, c) == 0, nxt(p, c) = cur; p = link(p); end
  if p == 0
    link(cur) = 1;
  else
    q = nxt(p, c);
    if len(p) + 1 == len(q)
      link(cur) = q;
    else
      sz = sz + 1; cl = sz; len(cl) = len(p) + 1; nxt(cl, :) = nxt(q, :); link(cl) = link(q);
      while p > 0 && nxt(p, c) == q, nxt(p, c) = cl; p = link(p); end
      link(q) = cl; link(cur) = cl;
    end
  end
  last = cur; L(i) = len(link(cur));
end
end
