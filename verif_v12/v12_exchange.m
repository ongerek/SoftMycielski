function v12_exchange()
%V12_EXCHANGE  Module V12.1: conditional exchangeability (the lemma of
%   that name in Section VI).  Given L_t = L, the suffix increments
%   xi_2..xi_L are exchangeable, whereas xi_{L+1} is not.
%   Circulant order-1 testbed (A=4, delta=0.35). For this source the
%   increment xi_k (k>=2) is -log P(x_{t-k+2}|x_{t-k+1}), so it is the
%   indicator of a non-successor ("rare") transition read backward.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
A = 4; delta = 0.35; n = 20000; seeds = 1:8; stride = 20;
nb = 10;                          % relative-position deciles
obs = zeros(1,nb); expc = zeros(1,nb);
first = []; last = []; nxt = []; blockmean = []; halfdiff = [];
for sd = seeds
  x = gen_markov(n, A, delta, sd);
  for t = n/2:stride:n
    ell = matchlens(x, t); L = max(ell);
    if L < 4, continue; end
    k = 2:(L+1);                                   % increment indices
    prev = x(t-k+1); cur = x(t-k+2);
    rare = double(cur ~= mod(prev, A) + 1);        % 1 = non-successor
    blk = rare(1:end-1);                           % xi_2..xi_L (L-1 values)
    J = sum(blk); m = numel(blk);
    pos = ((1:m) - 0.5) / m;                       % relative position in (0,1)
    bin = min(nb, floor(pos*nb) + 1);
    for b = 1:nb
      obs(b)  = obs(b)  + sum(blk(bin == b));
      expc(b) = expc(b) + J/m * sum(bin == b);     % exchangeable expectation
    end
    first(end+1) = blk(1); last(end+1) = blk(end); nxt(end+1) = rare(end);
    blockmean(end+1) = J/m;
    h = floor(m/2); halfdiff(end+1) = sum(blk(1:h)) - sum(blk(m-h+1:m));
  end
end
N = numel(first);
chi2 = sum((obs - expc).^2 ./ expc);
printf('steps used: %d\n', N);
printf('decile obs/exp: %s\n', sprintf('%.3f ', obs./expc));
printf('chi-square (9 dof) = %.2f   [5%% critical value 16.92]\n', chi2);
se = @(v) std(v)/sqrt(numel(v));
printf('mean block fraction           : %.4f\n', mean(blockmean));
printf('first increment in block  xi_2: %.4f (se %.4f)\n', mean(first), se(first));
printf('last  increment in block  xi_L: %.4f (se %.4f)\n', mean(last), se(last));
printf('increment beyond horizon xi_{L+1}: %.4f (se %.4f)\n', mean(nxt), se(nxt));
printf('first-half minus second-half rare count: %.4f (se %.4f)\n', mean(halfdiff), se(halfdiff));
end
