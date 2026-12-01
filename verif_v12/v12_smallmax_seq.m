function v12_smallmax_seq()
%V12_SMALLMAX_SEQ  Module V12.3: the statistics of the small-maximum lemma
%   on real sequences (circulant, delta=0.35),
%   computed from the realized suffix increments and the realized L_t, and
%   compared with the walk model of v12_smallmax_walk at T = log t.
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
A = 4; d = 0.35; H = -(1-d)*log(1-d) - d*log(d/(A-1));
ns = [4000 64000]; seeds = 1:8; nsteps = 500; svals = [0.5 1 2];
for n = ns
  cS = zeros(1,3); cH = zeros(1,3); cHe = zeros(1,3); cnt = 0; Tsum = 0;
  for sd = seeds
    x = gen_markov(n, A, d, sd);
    for t = round(linspace(n/2, n, nsteps))
      ell = matchlens(x, t); L = max(ell); if L < 2, continue; end
      k = 2:L; prev = x(t-k+1); cur = x(t-k+2);
      xi = [log(A), -log(1-d) + (log(1-d) - log(d/(A-1)))*(cur ~= mod(prev,A)+1)];
      S = [0 cumsum(xi)]; kk = 0:L; T = log(t);
      Lam = T/(L+1)*kk - S; M = max(Lam); E = max(0, Lam(end));
      LH = H*kk - S; MH = max(LH);
      cS  += (M - E <= svals); cH += (MH <= svals); cHe += (MH - LH(end) <= svals);
      cnt += 1; Tsum += T;
    end
  end
  T = Tsum/cnt;
  printf('sequences n=%6d (mean log t = %.2f, %d steps):\n', n, T, cnt);
  printf('   T*Pr[Mself-E<=s]  : %6.2f %6.2f %6.2f\n', T*cS/cnt);
  printf('   sqrtT*Pr[MH<=s]    : %6.3f %6.3f %6.3f\n', sqrt(T)*cH/cnt);
  printf('   sqrtT*Pr[MH-LL<=s] : %6.3f %6.3f %6.3f\n', sqrt(T)*cHe/cnt);
  printf(' walk model at the same T:\n');
  v12_smallmax_walk(T, 2e5);
end
end
