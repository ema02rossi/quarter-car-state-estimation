function y_hat = stima_uscita_simul_particles(X, u, v, param)
% STIMA_USCITA_SIMUL_PARTICLES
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
%           u(2) = u2, non usato in questa misura
%
%   v     : rumore di misura
%           può essere:
%           - 2 x 1, stesso rumore applicato a tutte le particelle
%           - 2 x N, rumore diverso per ogni particella
%           - [0;0] nella stima
%
%   param : struct dei parametri fisici
%
% Output:
%   y_hat : matrice 2 x N
%           y_hat(1,:) = ddz_s stimata
%           y_hat(2,:) = height = delta_s + delta_t

ms = param.ms;

ks0   = param.ks0;
alpha = param.alpha;
bs    = param.bs;

% Numero particelle
N = size(X,2);

% Stati delle particelle
delta_s = X(1,:);      % 1 x N
delta_t = X(2,:);      % 1 x N
dz_s    = X(3,:);      % 1 x N
dz_u    = X(4,:);      % 1 x N

% Velocità relativa sospensione
dot_delta_s = dz_s - dz_u;    % 1 x N

% Forza sospensione per ogni particella
Fs = ks0 .* delta_s + alpha .* delta_s.^3 + bs .* dot_delta_s;

% Misura prevista
ddz_s  = u(1)./ms - Fs./ms;
height = delta_s + delta_t;

% Gestione rumore v
if all(size(v) == [2 1])
    ddz_s  = ddz_s  + v(1);
    height = height + v(2);
elseif all(size(v) == [2 N])
    ddz_s  = ddz_s  + v(1,:);
    height = height + v(2,:);
else
    error('v deve essere 2x1 oppure 2xN.');
end

% Output 2 x N
y_hat = [
    ddz_s;
    height
];

end