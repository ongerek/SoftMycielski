function v12_smallmax_walk(Ts, N)
%V12_SMALLMAX_WALK  Module V12.2: the small-maximum lemma of Section VI
%   on the walk level (circulant testbed, delta=0.35).
%   Increments xi_1 = log 4, xi_i (i>=2) = -log(1-delta) w.p. 1-delta and
%   -log(delta/3) w.p. delta.  With T = log t, the horizon is drawn from the
%   crossing law of the crossing lemma, part (ii):  L = max{k : S_k < T - log E},  E ~ Exp(1).
%   Columns: T*Pr[Mself - max(0,Lam_L) <= s], s = 0.5, 1, 2   (part (i))
%            sqrt(T)*Pr[M_H <= s], sqrt(T)*Pr[M_H - Lam_L(H) <= s] (part (iv))
%            T*E[A ; Mself - max(0,Lam_L) <= 1], A = sum_k exp(Lam_k - M) (part (iii))
if nargin < 1, Ts = [10 20 40 80 160 320 640]; end
if nargin < 2, N = 2e5; end
A = 4; d = 0.35; H = -(1-d)*log(1-d) - d*log(d/(A-1));
a1 = -log(1-d); a2 = -log(d/(A-1)); svals = [0.5 1 2];
rand('state', 12345);
printf('   T  | T*Pr[Mself-E<=s]       | sqrtT*Pr[MH<=s]   | sqrtT*Pr[MH-LamL<=s] | T*E[A;.] | E[A|.]\n');
for T = Ts
  K = ceil(3*T/H) + 5; batch = max(500, floor(2e7/K));
  cS = zeros(1,3); cH = zeros(1,3); cHe = zeros(1,3); accA = 0; n = 0; nb = ceil(N/batch);
  for b = 1:nb
    xi = a1 + (a2-a1)*(rand(batch, K) < d); xi(:,1) = log(A);
    S  = [zeros(batch,1), cumsum(xi, 2)];          % S(:,k+1) = S_k, k = 0..K
    lev = T - log(-log(rand(batch,1)));
    L = sum(S(:,2:end) < lev, 2);
    ok = L >= 2; S = S(ok,:); L = L(ok); m = numel(L);
    kk = repmat(0:K, m, 1); out = kk > L;
    bs = T ./ (L+1);
    Lam = bs.*kk - S;  Lam(out) = -Inf;
    LH  = H*kk - S;    LH(out)  = -Inf;
    M = max(Lam, [], 2);  LamL = Lam(sub2ind(size(Lam), (1:m)', L+1));
    MH = max(LH, [], 2);  LHL  = LH(sub2ind(size(LH), (1:m)', L+1));
    E = max(0, LamL);
    for q = 1:3
      cS(q)  += sum(M - E <= svals(q));
      cH(q)  += sum(MH <= svals(q));
      cHe(q) += sum(MH - LHL <= svals(q));
    end
    sel = (M - E <= 1);
    Aval = sum(exp(Lam(sel,:) - M(sel)), 2);
    accA += sum(Aval); n += m;
  end
  printf('%5d | %6.2f %6.2f %6.2f | %5.3f %5.3f %5.3f | %5.3f %5.3f %5.3f | %7.1f | %5.2f\n', T, ...
    T*cS/n, sqrt(T)*cH/n, sqrt(T)*cHe/n, T*accA/n, accA/cS(2));
end
end
