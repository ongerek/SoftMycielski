function v12_markedpoisson()
%V12_MARKEDPOISSON  Module V12.4: the crossing lemma, part (iii), on real
%   sequences (circulant, delta = 0.35).
%   At each step, the past positions with exact match length L_t - j
%   (j = 1, 2, 3) are counted and compared with the Poisson mean
%   lambda_{L-j} - lambda_{L-j+1}, lambda_k = t P_k.  The top class j = 0 is
%   compared with a Poisson(lambda_L - lambda_{L+1}) count conditioned to be
%   at least one.  The next symbol after each top position is checked
%   against P(. | s_r): it should be the successor of x_t with probability
%   1 - delta in every class.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
A = 4; d = 0.35; n = 64000; seeds = 1:8; nsteps = 500; J = 3;
zs = cell(1, J+1); succ = zeros(1, J+1); tot = zeros(1, J+1); r0 = [];
for sd = seeds
  x = gen_markov(n, A, d, sd);
  for t = round(linspace(n/2, n, nsteps))
    ell = matchlens(x, t); L = max(ell); if L < J + 3, continue; end
    k = 2:(L+2); prev = x(t-k+1); cur = x(t-k+2);
    xi = [log(A), -log(1-d) + (log(1-d) - log(d/(A-1)))*(cur ~= mod(prev,A)+1)];
    S = cumsum(xi); lam = t*exp(-S);                 % lam(k) = t P_k, k = 1..L+2
    m = 0:(t-1); far = m <= t - 50;
    s_next = mod(x(t), A) + 1;                       % successor of x_t
    for j = 0:J
      cls = far & (ell == L - j);
      Ncnt = sum(cls);
      mu = lam(L-j) - lam(L-j+1);
      if j == 0
        r0(end+1) = Ncnt / (mu/(1 - exp(-mu)));      % ratio to conditioned mean
      else
        zs{j+1}(end+1) = (Ncnt - mu)/sqrt(mu);
      end
      nxt = x(m(cls) + 1);
      succ(j+1) += sum(nxt == s_next); tot(j+1) += numel(nxt);
    end
  end
end
printf('top class j=0: mean of N_L / E[Poisson | >=1] = %.3f (%d steps)\n', mean(r0), numel(r0));
for j = 1:J
  z = zs{j+1};
  printf('class L-%d: standardized count mean %.3f, variance %.3f (Poisson: 0, 1)\n', j, mean(z), var(z));
end
printf('next symbol = successor of x_t, by class j=0..%d: %s (theory %.2f)\n', J, ...
  sprintf('%.3f ', succ./tot), 1-d);
end
