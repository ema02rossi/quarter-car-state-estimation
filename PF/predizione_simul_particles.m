function X_predict = predizione_simul_particles(X, u, w, param, dt)
% PREDIZIONE_SIMUL_PARTICLES
%
% Input:
%   X     : matrice 4 x N delle particelle
%           X(1,:) = delta_s
%           X(2,:) = delta_t
%           X(3,:) = dz_s
%           X(4,:) = dz_u
%
%   u     : ingresso 2 x 1
%           u(1) = u1
%           u(2) = u2
%
%   w     : disturbo stradale
%           può essere:
%           - scalare, stesso w per tutte le particelle
%           - 1 x N, un w diverso per ogni particella
%
%   param : struct parametri fisici
%   dt    : passo di integrazione
%
% Output:
%   X_predict : matrice 4 x N delle particelle predette

% Numero particelle
N = size(X,2);

% Preallocazione
X_predict = zeros(4,N);

% Parametri
ms = param.ms;
mu = param.mu;

ks0   = param.ks0;
alpha = param.alpha;
bs    = param.bs;

kt = param.kt;
bt = param.bt;

% Stati delle particelle
delta_s = X(1,:);      % 1 x N
delta_t = X(2,:);      % 1 x N
dz_s    = X(3,:);      % 1 x N
dz_u    = X(4,:);      % 1 x N

% Gestione di w
if isscalar(w)
    w_vec = w * ones(1,N);
elseif isrow(w) && length(w) == N
    w_vec = w;
elseif iscolumn(w) && length(w) == N
    w_vec = w.';
else
    error('w deve essere scalare, 1xN oppure Nx1.');
end

% Velocità relative
dot_delta_s = dz_s - dz_u;       % 1 x N
dot_delta_t = dz_u - w_vec;      % 1 x N

% Forze
Fs = ks0 .* delta_s + alpha .* delta_s.^3 + bs .* dot_delta_s;
Ft = kt  .* delta_t + bt    .* dot_delta_t;

% Accelerazioni
ddz_s = u(1)./ms - Fs./ms;

ddz_u = Fs./mu - Ft./mu - u(1)./mu + u(2)./mu;

% Eulero in avanti
X_predict(1,:) = X(1,:) + dot_delta_s .* dt;
X_predict(2,:) = X(2,:) + dot_delta_t .* dt;
X_predict(3,:) = X(3,:) + ddz_s .* dt;
X_predict(4,:) = X(4,:) + ddz_u .* dt;

end