function out = lowrank_lmi(N, opts)
% LOWRANK_LMI  Low-memory solver for the ORIGINAL forward-Euler LMI, Eq. (24):
%     min gamma  s.t.  I <= P_j <= gamma*I                          (j = 1..K)
%                      (P_{j+1}-P_j)/dt + A_j'*P_j + P_j*A_j <= 0   (j = 1..K-1)
% with the SAME A_j, K, dt and indexing as transcient_growth_new.m.
%
% It returns a bracket  LB <= gamma* <= UB :
%   STEP 1 (lower bound, no SDP): a rank-r point of the dual problem that is feasible
%           by construction is improved with L-BFGS. Its value is then recomputed
%           independently, so LB is a rigorous lower bound on gamma*.
%   STEP 2 (directions): the dual point tells us which few directions P_j - I needs
%           (complementary slackness), about 10 per time step.
%   STEP 3 (upper bound, ONE small SDP): P_j = I + U_j*S_j*U_j' on those directions.
%   STEP 4 (check): the P_j are checked on the FULL-SIZE constraints with the full A_j.
%
% Usage:  out = lowrank_lmi(48);      % expect LB ~ 31.5523, UB ~ 31.5523-31.5524
%         out = lowrank_lmi(24);      % expect ~ 31.2313 / 31.2314
%         opts.shifts = [-1 0 1]; out = lowrank_lmi(16, opts);   % also try other start steps
% Requires YALMIP + MOSEK on the path (only for the one small SDP in step 3).
addpath(genpath('C:\Users\rabym\Downloads\Research\YALMIP-master'));
addpath(genpath('C:\Program Files\Mosek'));

if nargin < 1 || isempty(N), N = 48; end
if nargin < 2, opts = struct(); end
d = struct('kx',1.2,'kz',0,'Re',500,'kappa',0.1,'t0',0,'T',30,'dt',1,'NN',100, ...
           'r',4,'maxit',10000,'shifts',0,'seed',0,'rho',1e4,'solver','mosek','verbose',0);
f = fieldnames(d);
for k = 1:numel(f), if ~isfield(opts,f{k}), opts.(f{k}) = d.(f{k}); end, end

tic; mem0 = peak_mem_GB();
Afull = build_A(N, opts);  K = numel(Afull);  Kc = K-1;  nfull = size(Afull{1},1);  dt = opts.dt;
Nd = N-2;  r = opts.r;

% ---- use only the velocity block when the two blocks do not talk to each other (kz = 0)
coupling = 0; scale = 0;
for j = 1:K
    coupling = max([coupling, norm(Afull{j}(1:Nd,Nd+1:end),'fro'), norm(Afull{j}(Nd+1:end,1:Nd),'fro')]);
    scale = max(scale, norm(Afull{j},'fro'));
end
decoupled = (coupling <= 1e-13*scale);   % the final check always uses the full A_j, so this is safe
A = cell(K,1);
for j = 1:K
    if decoupled, A{j} = Afull{j}(1:Nd,1:Nd); else, A{j} = Afull{j}; end
end
n = size(A{1},1);  I = eye(n);
H = cell(K,1); for j = 1:K, H{j} = A{j}+A{j}'; H{j} = (H{j}+H{j}')/2; end
fprintf('N = %d: %d matrices A_j (%dx%d), %d dynamics LMIs', N, K, nfull, nfull, Kc);
if decoupled, fprintf(' | blocks decoupled: working on the %dx%d velocity block\n', n, n);
else, fprintf(' | blocks coupled: working at full size\n'); end

% ---- closed-form starting point: best rank-one backward-Euler chain ----------
[lb1, s0, e0, w0] = chain_lb(A, dt);
fprintf('closed-form lower bound %.6f (start step %d, end step %d) | %.0fs\n', lb1, s0, e0, toc);

% ---- STEP 1: optimize the low-rank dual ----------------------------------------
best = struct('lb', -inf);
for sh = opts.shifts(:).'
    s = s0 + sh;  e = e0;
    if s < 1 || s > e, continue; end
    L = e - s + 1;
    pr = prep_dual(A, H, s, e, dt);
    rng(opts.seed);
    W0 = 1e-2*(randn(n,r) + 1i*randn(n,r));  W0(:,1) = w0;
    Z0 = zeros(2*r, r, L);
    for l = 1:L, Z0(1:r,:,l) = eye(r); end
    Z0 = Z0 + 1e-2*(randn(2*r,r,L) + 1i*randn(2*r,r,L));
    x0 = [real(W0(:)); imag(W0(:)); real(Z0(:)); imag(Z0(:))];
    [x, its, nev] = lbfgs(@(xx) dual_fg(xx, pr, r), x0, opts.maxit);
    [val, rho, C, W] = dual_forward(x, pr, r);
    Rs = cell(L,1); for l = 1:L, Rs{l} = pr.X{l}*rho{l}; end
    [lb, negpart] = rigorous_lb(A, Rs, W, s, dt);
    fprintf('start step %d: optimizer value %.6f | RIGOROUS lower bound %.6f (repaired %.1e) | %d iterations, %d evaluations | %.0fs\n', ...
            s, val, lb, negpart, its, nev, toc);
    if lb > best.lb, best = struct('lb',lb,'s',s,'e',e,'Rs',{Rs},'C',{C},'W',W); end
    clear pr
end
if ~isfinite(best.lb), error('No valid start step. Check opts.shifts.'); end
LB = best.lb*(1 - 1e-8);   % rounded DOWN: double round-off in rigorous_lb measured up to 2.7e-10 relative
s = best.s;  Rs = best.Rs;  C = best.C;  L = numel(Rs);

% ---- STEP 2: directions for P_j - I --------------------------------------------
% costates a_l = (P_j - I)*R_j from complementary slackness (backward recursion)
a = cell(L,1);  cnext = zeros(n,r);  Ir = eye(r);
for l = L:-1:1
    j = s + l - 1;  C1 = C{l}(1:r,:);  C2 = C{l}(r+1:end,:);
    E = C2'/(Ir + C2');
    a{l} = sylvester(I - dt*A{j}', -E, cnext + dt*H{j}*Rs{l});
    cnext = (a{l}/(Ir + C2'))*C1';
end
U = cell(K,1);
for l = 1:L, U{s+l-1} = orthc(a{l}); end
for j = s+L:K, u = orthc(a{L}); U{j} = u(:,1); end
for j = s-1:-1:1, U{j} = orthc((I - dt*A{j})' \ U{j+1}); end      % before the start step: pull back
for j = 1:K                                                         % energy-producing directions
    [Vh,Dh] = eig(H{j}); U{j} = orthc([U{j}, Vh(:, real(diag(Dh)) > 1e-10)]);
end
U0 = U;
for j = Kc:-1:1, U{j} = orthc([U0{j}, (I - dt*A{j})' \ U0{j+1}]); end   % next step's directions pulled back
rk = cellfun(@(u) size(u,2), U);
fprintf('directions per step: %d to %d | %.0fs\n', min(rk), max(rk), toc);

% ---- STEP 3: one small SDP (valid upper bound) ---------------------------------
% If the full check fails, the cause decides the retry:
%   - the SDP used its slack (smax > 0): rho is too small for this gamma, so raise rho
%     (a safety margin would just be absorbed by the slack);
%   - no slack used: round-off, so re-solve with a small safety margin.
margin = 0;  rho = opts.rho;  maxatt = 4;
for attempt = 1:maxatt
    o2 = opts;  o2.rho = rho;
    [Sval, gsdp, smax, msz, sol] = restricted_sdp(A, H, U, dt, o2, margin);
    % ---- STEP 4: independent check on the FULL-SIZE constraints ----------------
    P = cell(K,1);  maxP = 0;  minP = inf;
    for j = 1:K
        Pv = I + U{j}*psdpart(Sval{j})*U{j}';  Pv = (Pv+Pv')/2;
        if decoupled, P{j} = blkdiag(Pv, eye(nfull-n)); else, P{j} = Pv; end
        ev = real(eig(Pv));  maxP = max(maxP, max(ev));  minP = min(minP, min(ev));
    end
    worst = -inf;
    for j = 1:Kc
        M = (P{j+1}-P{j})/dt + Afull{j}'*P{j} + P{j}*Afull{j};  M = (M+M')/2;
        worst = max(worst, max(real(eig(M))));
    end
    if worst <= 0 || attempt == maxatt, break; end
    if smax > 1e-8
        rho = rho*1e4;
        fprintf('full check gave max eig M_j = %.1e > 0 with SDP slack %.1e; solving again with rho = %.0e\n', worst, smax, rho);
    else
        margin = max(1e-7, 10*worst);
        fprintf('full check gave max eig M_j = %.1e > 0; solving again with safety margin %.1e\n', worst, margin);
    end
end
% Make the box I <= P_j <= gamma*I hold despite round-off: delta bounds the eigenvalue
% error of the stored P_j. Scaling every P_j by c > 0 multiplies every M_j by c, so M_j <= 0 still holds.
delta = size(P{1},1)*eps*maxP;
valid = (worst <= 0) && (minP > delta);
c = NaN;
if valid
    c = 1/min(1, minP - delta);             % c >= 1 (keeps the identity block >= I)
    for j = 1:K, P{j} = c*P{j}; end
    UB = c*(maxP + delta);                   % rounded UP
else
    UB = NaN;                                % an invalid candidate is never returned as gamma
end
gap = (UB - LB)/UB;
mem1 = peak_mem_GB();

fprintf('\nRESULT for N = %d\n', N);
fprintf('  rigorous lower bound      = %.6f\n', LB);
if valid
    fprintf('  valid upper bound (gamma) = %.6f\n', UB);
else
    fprintf('  upper bound               = NaN   *** NOT VALID: full check failed after %d attempts (candidate %.6f) ***\n', attempt, maxP);
end
fprintf('  relative gap              = %.2e\n', gap);
fprintf('  full-size check (%dx%d): max eig M_j = %.2e, eig P in [1%+.1e, %.6f] before scaling\n', nfull, nfull, worst, minP-1, maxP);
fprintf('  P_j scaled by 1%+.1e so P_j >= I holds with round-off bound %.1e | rho %.0e, %d SDP attempt(s)\n', c-1, delta, rho, attempt);
fprintf('  SDP: gamma %.6f, max slack %.1e, largest LMI %dx%d, solver %.1fs (%s)\n', gsdp, smax, msz, msz, sol.solvertime, sol.info);
fprintf('  total time %.1f s | peak memory %.2f GB (this run used about %.2f GB)\n', toc, mem1, mem1-mem0);
out = struct('LB',LB,'gamma',UB,'gap',gap,'valid',valid,'maxeigM',worst,'start',s,'ranks',rk, ...
             'mem_peak_GB',mem1,'mem_run_GB',mem1-mem0,'time',toc,'P',{P},'U',{U}, ...
             'gamma_candidate',maxP,'scale',c,'rho_used',rho,'attempts',attempt);
end

% =========================================================================
%  STEP 1 helpers: closed-form chain, low-rank dual, L-BFGS, rigorous bound
% =========================================================================
function [best, sb, eb, wb] = chain_lb(A, dt)
% Rank-one chains y_j = (I - dt*A_j)^{-1} y_{j-1} started at step s give the lower bound
%   max over s<=e, w of  ( |y_e|^2 + dt^2*sum_{j=s..e} |A_j y_j|^2 ) / |w|^2 .
K = numel(A); Kc = K-1; n = size(A{1},1); I = eye(n);
best = -inf; sb = 1; eb = 1; wb = zeros(n,1);
for s = 1:Kc
    Phi = I; S = zeros(n);
    for e = s:Kc
        Phi = (I - dt*A{e}) \ Phi;
        AP = A{e}*Phi;
        S = S + dt^2*(AP'*AP);
        G = Phi'*Phi + S; G = (G+G')/2;
        [V,D] = eig(G); [lmax,ix] = max(real(diag(D)));
        if lmax > best, best = lmax; sb = s; eb = e; wb = V(:,ix); end
    end
end
end

function pr = prep_dual(A, H, s, e, dt)
% eigen-decomposition of each A_j (j = s..e) so every step of the dual chain costs O(n^2 r)
n = size(A{1},1); L = e-s+1;
pr = struct('n',n,'L',L,'dt',dt);
pr.lam = cell(L,1); pr.X = cell(L,1); pr.Tm = cell(L,1); pr.Hh = cell(L,1);
Xprev = eye(n);
for l = 1:L
    j = s + l - 1;
    [X,Dg] = eig(A{j});
    pr.lam{l} = diag(Dg);
    pr.X{l} = X;
    pr.Tm{l} = X \ Xprev;                       % moves the previous step into this eigenbasis
    Hh = X'*H{j}*X; pr.Hh{l} = (Hh+Hh')/2;
    Xprev = X;
end
end

function [W, Z] = unpack(x, n, r, L)
m = n*r; k = L*2*r*r;
W = reshape(x(1:m) + 1i*x(m+1:2*m), n, r);
Z = reshape(x(2*m+1:2*m+k) + 1i*x(2*m+k+1:2*m+2*k), 2*r, r, L);
end

function [f, rho, C, W, st] = dual_forward(x, pr, r)
% Dual chain. For each step:  C = Z*(Z'Z)^(-1/2-type factor) has orthonormal columns,
%   R_j - dt*A_j*R_j*(I + C2) = R_{j-1}*C1     (solved in the eigenbasis of A_j)
% value f = 1 + dt*sum_j trace(R_j'*H_j*R_j) / |W|_F^2 .
n = pr.n; L = pr.L; dt = pr.dt; Ir = eye(r);
[W, Z] = unpack(x, n, r, L);
rho = cell(L,1); C = cell(L,1);
st = struct('R',{cell(L,1)},'T',{cell(L,1)},'Q',{cell(L,1)},'TR',{cell(L,1)});
prev = W; num = 0;
for l = 1:L
    Zl = Z(:,:,l);
    G = Zl'*Zl; G = (G+G')/2;
    [R, pchol] = chol(G);                        % upper triangular, Zl = C*R
    if pchol ~= 0, f = NaN; return; end          % degenerate trial point: line search backs off
    Cl = Zl/R;
    D = Ir + Cl(r+1:end,:);
    [Q,T] = schur(D,'complex');                  % D = Q*T*Q'
    tr = pr.Tm{l}*prev;
    rho{l} = solveL(pr.lam{l}, T, Q, tr*Cl(1:r,:), dt);
    num = num + real(sum(sum(conj(rho{l}).*(pr.Hh{l}*rho{l}))));
    C{l} = Cl; st.R{l} = R; st.T{l} = T; st.Q{l} = Q; st.TR{l} = tr;
    prev = rho{l};
end
w2 = sum(abs(W(:)).^2);
f = 1 + dt*num/w2;
st.num = num; st.w2 = w2;
end

function [fneg, g] = dual_fg(x, pr, r)
% minus the dual value and its gradient (reverse sweep through the chain)
n = pr.n; L = pr.L; dt = pr.dt;
[f, rho, C, W, st] = dual_forward(x, pr, r);
if ~isfinite(f), fneg = Inf; g = zeros(size(x)); return; end
gZ = zeros(2*r, r, L); bar = zeros(n, r);
for l = L:-1:1
    bar = bar + 2*(pr.Hh{l}*rho{l});
    mu = solveLadj(pr.lam{l}, st.T{l}, st.Q{l}, bar, dt);
    Cl = C{l};
    barC = [st.TR{l}'*mu; dt*(bsxfun(@times, pr.lam{l}, rho{l}))'*mu];
    B = Cl'*barC;
    bF = tril(B - B', -1) + 1i*diag(imag(diag(B)));
    gZ(:,:,l) = (barC - Cl*B + Cl*bF)/(st.R{l}');
    bar = pr.Tm{l}'*mu*Cl(1:r,:)';
end
gW = dt*(bar/st.w2 - 2*st.num*W/st.w2^2);
gZ = gZ*dt/st.w2;
fneg = -f;
g = -[real(gW(:)); imag(gW(:)); real(gZ(:)); imag(gZ(:))];
end

function y = solveL(lam, T, Q, rhs, dt)
% solves  y - dt*diag(lam)*y*D = rhs  with D = Q*T*Q' (T upper triangular)
b = rhs*Q; r = size(T,1); y = zeros(size(b));
for k = 1:r
    acc = b(:,k) + dt*lam.*(y(:,1:k-1)*T(1:k-1,k));
    y(:,k) = acc./(1 - dt*lam*T(k,k));
end
y = y*Q';
end

function y = solveLadj(lam, T, Q, rhs, dt)
% solves the adjoint equation  y - dt*diag(conj(lam))*y*D' = rhs
b = rhs*Q; r = size(T,1); y = zeros(size(b)); lc = conj(lam);
for k = r:-1:1
    acc = b(:,k) + dt*lc.*(y(:,k+1:r)*T(k,k+1:r)');
    y(:,k) = acc./(1 - dt*lc*conj(T(k,k)));
end
y = y*Q';
end

function [x, it, nf] = lbfgs(fun, x, maxit)
% plain L-BFGS (30 pairs) with a bisection line search (Armijo + curvature condition)
mem = 30; stall = 500; stalltol = 1e-10; c1 = 1e-4; c2 = 0.9;
[f, g] = fun(x); nf = 1;
S = zeros(numel(x),0); Y = S; fhist = zeros(maxit+1,1); fhist(1) = f;
for it = 1:maxit
    q = g; m = size(S,2); al = zeros(m,1);
    for i = m:-1:1
        al(i) = (S(:,i)'*q)/(Y(:,i)'*S(:,i)); q = q - al(i)*Y(:,i);
    end
    if m > 0, q = q*((S(:,m)'*Y(:,m))/(Y(:,m)'*Y(:,m))); end
    for i = 1:m
        b = (Y(:,i)'*q)/(Y(:,i)'*S(:,i)); q = q + (al(i)-b)*S(:,i);
    end
    dir = -q; gd = g'*dir;
    if gd >= 0, dir = -g; gd = g'*dir; S = zeros(numel(x),0); Y = S; end
    if size(S,2) > 0, t = 1; else, t = min(1, 1/norm(g)); end
    tlo = 0; thi = inf; ok = false;
    for ls = 1:40
        [fn, gn] = fun(x + t*dir); nf = nf + 1; gdn = gn'*dir;
        if ~isfinite(fn) || fn > f + c1*t*gd
            thi = t;
        elseif gdn < c2*gd
            tlo = t;
        else
            ok = true; break;
        end
        if isfinite(thi), t = 0.5*(tlo+thi); else, t = 2*t; end
    end
    if ~ok, it = it - 1; break; end
    sv = t*dir; yv = gn - g;
    if sv'*yv > 1e-14*norm(sv)*norm(yv)
        S = [S, sv]; Y = [Y, yv]; %#ok<AGROW>
        if size(S,2) > mem, S(:,1) = []; Y(:,1) = []; end
    end
    x = x + sv; f = fn; g = gn; fhist(it+1) = f;
    if mod(it,1000) == 0, fprintf('   iteration %d: dual value %.8f\n', it, -f); end
    if it > stall && abs(fhist(it+1-stall) - f) < stalltol*abs(f), break; end
end
end

function [lb, neg] = rigorous_lb(A, Rs, W, s, dt)
% Independent evaluation in the original coordinates (no eigenbasis, no solves):
%   Y_j = R_j*R_j',  Omega_s = W*W'/dt,  Lambda_j defined by the stationarity equation.
% Any negative part of Lambda_j is moved into Omega_j, so by weak duality
%   gamma* >= sum tr(Lambda+) / (tr(Omega) + sum tr(Lambda-)).
L = numel(Rs); pos = 0; neg = 0; prev = W;
for l = 0:L
    j = s + l;
    if l < L
        R = Rs{l+1}; AR = A{j}*R;
        [Bq,~] = qr([prev, R, AR], 0);
        p = Bq'*prev; q = Bq'*R; a = Bq'*AR;
        Lam = p*p'/dt - q*q'/dt + a*q' + q*a';
    else
        [Bq,~] = qr(prev, 0); p = Bq'*prev; Lam = p*p'/dt;
    end
    w = real(eig((Lam+Lam')/2));
    pos = pos + sum(w(w > 0)); neg = neg - sum(w(w < 0));
    if l < L, prev = Rs{l+1}; end
end
trOm = sum(abs(W(:)).^2)/dt;
lb = pos/(trOm + neg);
end

function Q = orthc(A)
% orthonormal basis of range(A); directions with singular value < 1e-8 * largest are dropped
[Uq,Sg,~] = svd(A,'econ'); sg = diag(Sg);
Q = Uq(:, sg > 1e-8*sg(1));
end

% =========================================================================
%  STEP 3 helpers (same restricted SDP as colgen_lmi.m, solved once)
% =========================================================================
function [Sval, gam, smax, msz, sol] = restricted_sdp(A, H, U, dt, opts, margin)
K = numel(A); Kc = K-1;
W = cell(Kc,1); R = W;
for j = 1:Kc, [W{j},R{j}] = reduce_step(H{j}, A{j}, U{j}, U{j+1}); end
yalmip('clear');
x = cell(K,1); Eb = cell(K,1); Gs = cell(K,1);
for j = 1:K
    r = size(U{j},2); Eb{j} = hbasis(r); x{j} = sdpvar(r*r,1);
    Gs{j} = embvec(Eb{j}, r);                       % vec(emb(S_j)) = Gs*x
end
g = sdpvar(1,1); s = sdpvar(Kc,1);
Cons = [];
for j = 1:K
    r = size(U{j},2); I2 = eye(2*r);
    Cons = [Cons, reshape(Gs{j}*x{j}, 2*r, 2*r) >= 0];                 %#ok<AGROW>
    Cons = [Cons, (g-1)*I2 - reshape(Gs{j}*x{j}, 2*r, 2*r) >= 0];      %#ok<AGROW>
end
msz = 0;
for j = 1:Kc
    m = size(W{j},2); msz = max(msz, m);
    B1 = W{j}'*U{j}; B2 = W{j}'*U{j+1}; C1 = W{j}'*(A{j}'*U{j});
    % L_r = (B2 S2 B2' - B1 S1 B1')/dt + C1 S1 B1' + B1 S1 C1'   (vec(BEC') = kron(conj(C),B) vec(E))
    K1 = (-kron(conj(B1),B1)/dt + kron(conj(B1),C1) + kron(conj(C1),B1)) * Eb{j};
    K2 = (kron(conj(B2),B2)/dt) * Eb{j+1};
    G1 = embvec(K1, m); G2 = embvec(K2, m);
    ER = [real(R{j}), -imag(R{j}); imag(R{j}), real(R{j})];
    Mdyn = (s(j)-margin)*eye(2*m) - ER - reshape(G1*x{j} + G2*x{j+1}, 2*m, 2*m);
    Cons = [Cons, Mdyn >= 0];                                           %#ok<AGROW>
end
sol = optimize([Cons, s >= 0], g + opts.rho*sum(s), sdpsettings('solver',opts.solver,'verbose',opts.verbose));
if sol.problem ~= 0, fprintf('   (solver note: %s)\n', sol.info); end
gam = value(g); smax = max(value(s));
if isnan(gam), error('The SDP solver returned no solution: %s', sol.info); end
Sval = cell(K,1);
for j = 1:K, r = size(U{j},2); Sval{j} = reshape(Eb{j}*value(x{j}), r, r); end
yalmip('clear');
end

function [W, R] = reduce_step(H, A, U1, U2)
% W spans U_j, U_{j+1}, A_j'*U_j and the positive eigenvectors of H_j;
% outside W the constraint is just H restricted there (negative definite),
% so it is eliminated exactly by a Schur complement.
n = size(H,1);
[Vh,Dh] = eig(H); Vpos = Vh(:, real(diag(Dh)) > 1e-10);
W = orth([U1, U2, A'*U1, Vpos]);
if size(W,2) >= n, W = eye(n); R = H; return; end
Q = null(W');
Hqq = Q'*H*Q; Hqq = (Hqq+Hqq')/2;
if max(real(eig(Hqq))) >= 0, error('Q''HQ not negative definite'); end
F = Hqq \ (Q'*H*W);
T = W - Q*F;
R = T'*H*T; R = (R+R')/2;     % = W'HW - W'HQ (Q'HQ)^{-1} Q'HW
end

function Eb = hbasis(r)
% columns = vec of a real basis of r x r Hermitian matrices (r^2 of them)
Eb = zeros(r*r, r*r); k = 0;
for a = 1:r, k = k+1; E = zeros(r); E(a,a) = 1; Eb(:,k) = E(:); end
for a = 1:r
    for b = a+1:r
        k = k+1; E = zeros(r); E(a,b) = 1;  E(b,a) = 1;   Eb(:,k) = E(:);
        k = k+1; E = zeros(r); E(a,b) = 1i; E(b,a) = -1i; Eb(:,k) = E(:);
    end
end
end

function Gv = embvec(Mv, m)
% columns of Mv are vec of Hermitian m x m matrices; returns vec(emb(M)) columns
p = size(Mv,2); Gv = zeros(4*m*m, p);
for k = 1:p
    M = reshape(Mv(:,k), m, m); M = (M+M')/2;
    E = [real(M), -imag(M); imag(M), real(M)]; Gv(:,k) = E(:);
end
end

function Y = psdpart(Y)
% nearest PSD matrix (drop negative eigenvalues caused by solver round-off)
Y = (Y+Y')/2; [V,D] = eig(Y); dd = max(real(diag(D)),0); Y = V*diag(dd)*V'; Y = (Y+Y')/2;
end

% =========================================================================
function A = build_A(N, o)
% Identical to transcient_growth_new.m (finitediff dx = L/N, clamped D4,
% energy weight V, A = V*(-1i*L)/V, t = t0 + i*dt, i = 1..K).
L = 2; dx = L/N; Nd = N-2;
x = linspace(-L/2, L/2, N); x = x(2:end-1).';
D1 = (diag(-ones(1,Nd-1),1) + diag(ones(1,Nd-1),-1))/(2*dx);
D2 = (diag(-2*ones(1,Nd)) + diag(ones(1,Nd-1),1) + diag(ones(1,Nd-1),-1))/dx^2;
D4 = diag(6*ones(1,Nd)) + diag(-4*ones(1,Nd-1),1) + diag(-4*ones(1,Nd-1),-1) ...
     + diag(ones(1,Nd-2),2) + diag(ones(1,Nd-2),-2);
D4(1,1) = D4(1,1)+1; D4(end,end) = D4(end,end)+1; D4 = D4/dx^4;
kx = o.kx; kz = o.kz; Re = o.Re; kappa = o.kappa;
k2 = (kx^2+kz^2)*eye(Nd); kk = sqrt(kx^2+kz^2)*eye(Nd);
W8 = diag(sqrt(dx*ones(1,Nd)));
V = [W8*(D1+kk), zeros(Nd); zeros(Nd), W8];
c = D2 - k2;  oo4 = 1/(1i*Re)*(D4 - 2*D2*k2 + k2*k2);  oo = -inv(c);  ooo = (1/(1i*Re))*c;
K = round((o.T-o.t0)/o.dt); A = cell(K,1);
for i = 1:K
    t = o.t0 + i*o.dt;
    g = exp(-kappa*t); dg = -kappa*exp(-kappa*t);
    U = zeros(Nd,1); Uy = U; Uyy = U;
    for m = 1:o.NN
        an = (pi*m)^2/Re; d = an - kappa;
        q = exp(-min(kappa,an)*t)*(-expm1(-abs(d)*t))/abs(d);
        amp = -2*Re*(-1)^m/(pi*m)^3*(kappa^2*q - kappa*exp(-an*t));
        U = U + amp*sin(m*pi*x); Uy = Uy + amp*(m*pi)*cos(m*pi*x); Uyy = Uyy - amp*(m*pi)^2*sin(m*pi*x);
    end
    U = U + Re/6*dg*(x.^3 - x) + g*x; Uy = Uy + Re/6*dg*(3*x.^2-1) + g; Uyy = Uyy + Re/6*dg*(6*x);
    Los = oo*(oo4 - kx*diag(U)*c + kx*diag(Uyy));
    Lsq = kx*diag(U) - ooo;  Lc = kz*diag(Uy);
    A{i} = V*(-1i*[Los, zeros(Nd); Lc, Lsq])/V;
end
end

function g = peak_mem_GB()
% peak memory of this MATLAB session in GB (includes MOSEK, which runs inside MATLAB).
% Restart MATLAB before each N so the peak belongs to that run only.
g = NaN;
try
    p = System.Diagnostics.Process.GetCurrentProcess(); p.Refresh();
    g = double(p.PeakWorkingSet64) / 1e9;
catch
end
end