%---------------------------------------------------
%% Inizializzazione parametri fisici
%---------------------------------------------------

%ms = massa telaio e mu = massa ruota ed assale
ms    = 350;        % kg
mu    = 50;         % kg

%parametri molla smorzatore modello di Duff
ks0   = 20000;      % N/m
alpha = 1e5;        % N/m^3
bs    = 1500;       % N*s/m

%parametri smorzatore modello lineare
kt    = 180000;     % N/m
bt    = 150;        % N*s/m

%accelerazione di gravità
g     = 9.81;       % m/s^2

%crea struct param dove metti i voari parametri
param.ms = ms;
param.mu = mu;
param.kt = kt;
param.bt = bt;
param.bs = bs;
param.ks0 = ks0;
param.alpha = alpha;
param.g = g;


%-------------------------------------
%% Definizione dello stato iniziale e parametri relativi al disturbo di processo w = dzr
%-------------------------------------

%lo stato viene definito come x = [deltas; deltau; dzs; dzu;]

delta_s0 = 0.6;    % posizione verticale del telaio (m)
delta_t0 = 0.15;    % posizione verticale della ruota (m)
dzs0 = 0;   % velocità verticale del telaio (m/s)
dzu0 = 0;   % velocità verticale della ruota (m/s)

u = [50000;30000];

x0 = [delta_s0; delta_t0; dzs0; dzu0];   %stato iniziale del sistema effettivo

Sigma_w = 1e-4;    %varianza del disturbo di processo (m^2/s^2)

paramz.Sigma_w = Sigma_w;

w_bar = 0;  %valor medio del disturbo di processo (m/s)

%-------------------------------------
%% Parametri dei sensori
%-------------------------------------
f_sensor = 300;  % Hz

Sigma_acc = 3.61 * 1e-3; % varianza sul sensore accelerometro

Sigma_lidar = 9 * 1e-4;
%---------------------------------------------------
%% Inizializzazione parametri filtro
%---------------------------------------------------

% Definizione dei parametri del filtro di Kalman

epsi = [-0.005; 0.005; zeros(2,1)];

Q = Sigma_w;  % Covarianza del processo [1x1]
R = diag([Sigma_acc,Sigma_lidar]); % Covarianza della misura [ 2x2]
P0 = 0.1 *eye(4);  % Matrice di covarianza iniziale
x0_hat = x0 + epsi;           % Stima iniziale dello stato

filter_param.Ts = 1/f_sensor;
filter_param.Q = Q;
filter_param.R = R;
filter_param.P0 = P0;
filter_param.x0_hat = x0_hat;

%set simulink bus
sim_bus.params = param;
sim_bus.filter_params = filter_param;
Simulink.Bus.createObject(sim_bus);

%% PARTICEL FILTER

N = 10000; % numero particelle

nx = 4; % dimensione dello stato

% creo le particelle in una distribuzione gaussiana con centro x0 e varianza P0

particles = mvnrnd(x0_hat', P0, N)';   % particles: 4 x N

Weight = ones(1,N)/N; % pesi delle particelle come vettore riga

figure;

state_names = {
    'x 1 = \delta s'
    'x 2 = \delta t'
    'x 3 = \dot z s'
    'x 4 = \dot z u'
};

for i = 1:nx
    subplot(nx,1,i);
    histogram(particles(i,:), 80);   % conteggio particelle per intervallo
    grid on;
    xlabel(state_names{i});
    ylabel('Numero particelle');
    title(['Distribuzione particelle - ', state_names{i}]);
end


dt = filter_param.Ts;

v0 = [0;0]; % per la misura predetta

x_hat = x0_hat;
x = x0;

resampling = 0; %conta il numero di volte in cui viene fatto il resampling

T_tot = 20;

%inizializzo i segnali necessari per il plotting

Nt = round(T_tot/dt) + 1;

NEFF = zeros(1, Nt);
RESAMPLING_FLAG = false(1, Nt);   
X_HAT = zeros(nx,Nt);
X_TILDE = zeros(nx,Nt);
X_TRUE = zeros(nx,Nt);
SIGMA_X = ones(nx, nx, Nt);

% variabili che alloco per il plot
%%
for time = 0 : dt : T_tot

X_TRUE(:,round(time/dt) + 1) = x;

v = [sqrt(Sigma_acc) * randn; sqrt(Sigma_lidar) * randn]; % rumore vero in uscita al tempo time
w = sqrt(Sigma_w) * randn; % rumore di processo vero al tempo time

% correzione
y_m = stima_uscita_simul(x, u, v, param); % misura misurata
y_pre = stima_uscita_simul_particles(particles,u, v0, param); % misura predetta per ogni particella

e = y_m - y_pre; % y_m è 2x1 mentre y_m è 2xN
e1 = e(1,:);
e2 = e(2,:);

% Lik = exp(-0.5 * ((e1.^2 ./ Sigma_acc) + (e2.^2 ./ Sigma_lidar) )); % verosimiglianza
% 
% % aggiorno i pesi e normalizzo
% Weight = Weight .* Lik;
% Weight = Weight ./ sum(Weight);

logLik = -0.5 * ( ...
    (e1.^2 ./ Sigma_acc) + ...
    (e2.^2 ./ Sigma_lidar) );

% stabilizzazione numerica
logLik = logLik - max(logLik);

Lik = exp(logLik);

Weight = Weight .* Lik;

sumW = sum(Weight);

%se anche con logLik ottengo NaN pongo tutti i pesi a 1/N
if sumW <= eps || ~isfinite(sumW)
    warning('Pesi degenerati: reset a pesi uniformi');
    Weight = ones(1,N)/N;
else
    Weight = Weight ./ sumW;
end



Neff = 1 / sum(Weight.^2); % particelle efiicaci per ricampionamento

NEFF(round(time/dt) + 1) = Neff;

x_hat = particles * Weight.'; % stima dello stato al tempo time
x_tilde = x - x_hat;

D = particles - x_hat;      % 4 x N

%calcolo della varianza empirica
Sigma_x = (D .* Weight) * D.';  % 4 x 4


% Salva la stima dello stato per il tracciamento
X_HAT(:, round(time/dt) + 1) = x_hat;
X_TILDE(:, round(time/dt) + 1) = x_tilde;
SIGMA_X(:,:,round(time/dt) + 1) = Sigma_x;

% ricampionamento

if Neff < N/2
    [particles, Weight] = resampling_particel(particles, Weight);
    RESAMPLING_FLAG(round(time/dt) + 1) = true;
    resampling = resampling + 1;
end

% predizione

w_sim = sqrt(Sigma_w) * randn(1, N);

particles = predizione_simul_particles(particles, u, w_sim ,param,dt);

% figure;
% 
% state_names = {
%     'x 1 = \delta s'
%     'x 2 = \delta t'
%     'x 3 = \dot z s'
%     'x 4 = \dot z u'
% };
% 
% for i = 1:nx
%     subplot(nx,1,i);
%     histogram(particles(i,:), 80);   % conteggio particelle per intervallo
%     grid on;
%     xlabel(state_names{i});
%     ylabel('Numero particelle');
%     title(['Distribuzione particelle - ', state_names{i}]);
% end

% simulo il sistema per il prossimo step temporale
x = predizione_simul(x,u,w,param,dt);
end

%%
% Numero campioni salvati
Nt = size(X_HAT, 2);

% Vettore tempo
t = (0:Nt-1) * dt;

figure;

state_names = {
    'x 1 = \delta s'
    'x 2 = \delta t'
    'x 3 = \dot z s'
    'x 4 = \dot z u'
};

for i = 1:nx
    subplot(nx,1,i);
    histogram(particles(i,:), 80);   % conteggio particelle per intervallo
    grid on;
    xlabel(state_names{i});
    ylabel('Numero particelle');
    title(['Distribuzione particelle - ', state_names{i}]);
end


state_names = {
    'x_1 = \delta_s'
    'x_2 = \delta_t'
    'x_3 = \dot z_s'
    'x_4 = \dot z_u'
};

state_units = {
    '[m]'
    '[m]'
    '[m/s]'
    '[m/s]'
};

%% Figura 1: stima dello stato
figure;

for i = 1:4
    subplot(4,1,i);
    plot(t, X_HAT(i,:), 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Stima dello stato: ', state_names{i}]);
end

sgtitle('Particle Filter - Stima dello stato');

%% Figura 2: errore di stima
figure;

for i = 1:4
    subplot(4,1,i);
    plot(t, X_TILDE(i,:), 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Errore di stima: \tilde{x}_{', num2str(i), '}']);
end

sgtitle('Particle Filter - Errore di stima');

%% figura Neff

t = (0:Nt-1) * dt;

figure;
plot(t, NEFF, 'LineWidth', 1.2);
hold on;

yline(N/2, '--', 'Soglia N/2', 'LineWidth', 1.2);

grid on;
xlabel('Tempo [s]');
ylabel('N_{eff}');
title('Numero efficace di particelle');
legend('N_{eff}', 'Soglia di ricampionamento');

idx_resampling = find(RESAMPLING_FLAG);

plot(t(idx_resampling), NEFF(idx_resampling), ...
    'o', 'MarkerSize', 5, 'LineWidth', 1.2);

legend('N_{eff}', 'Soglia N/2', 'Ricampionamento');

%% Plot SIGMA_X
figure;

for i = 1:nx
    subplot(nx,1,i);

    variance_i = squeeze(SIGMA_X(i,i,:));

    plot(t, variance_i, 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(['Var(x_', num2str(i), ')']);
    title(['Varianza stimata dello stato x_', num2str(i)]);
end

sgtitle('Particle Filter - Covarianza dello stato');