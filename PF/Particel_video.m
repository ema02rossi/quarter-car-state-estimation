clear; clc; close all;

%---------------------------------------------------
%% Inizializzazione parametri fisici
%---------------------------------------------------

% ms = massa telaio, mu = massa ruota e assale
ms    = 350;        % kg
mu    = 50;         % kg

% parametri molla-smorzatore modello di Duffing
ks0   = 20000;      % N/m
alpha = 1e5;        % N/m^3
bs    = 1500;       % N*s/m

% parametri pneumatico
kt    = 180000;     % N/m
bt    = 150;        % N*s/m

% accelerazione di gravità
g     = 9.81;       % m/s^2

% struct parametri
param.ms = ms;
param.mu = mu;
param.kt = kt;
param.bt = bt;
param.bs = bs;
param.ks0 = ks0;
param.alpha = alpha;
param.g = g;

%-------------------------------------
%% Stato iniziale e disturbo di processo w = dzr
%-------------------------------------

% Stato:
% x = [delta_s; delta_t; dzs; dzu]

delta_s0 = 0.6;     % m
delta_t0 = 0.15;    % m
dzs0 = 0;           % m/s
dzu0 = 0;           % m/s

u = [50000; 30000];

x0 = [delta_s0; delta_t0; dzs0; dzu0];

Sigma_w = 1e-6;     % varianza disturbo di processo [m^2/s^2]
w_bar = 0;

%-------------------------------------
%% Parametri dei sensori
%-------------------------------------

f_sensor = 500;     % Hz

Sigma_acc   = 3.61e-3;  % varianza accelerometro
Sigma_lidar = 9e-4;     % varianza lidar

%---------------------------------------------------
%% Inizializzazione parametri filtro
%---------------------------------------------------

epsi = [-0.005; 0.005; zeros(2,1)];

Q = Sigma_w;
R = diag([Sigma_acc, Sigma_lidar]);

P0 = 0.1 * eye(4);
x0_hat = x0 + epsi;

filter_param.Ts = 1/f_sensor;
filter_param.Q = Q;
filter_param.R = R;
filter_param.P0 = P0;
filter_param.x0_hat = x0_hat;

% Bus Simulink, se serve
sim_bus.params = param;
sim_bus.filter_params = filter_param;
Simulink.Bus.createObject(sim_bus);

%---------------------------------------------------
%% Particle Filter
%---------------------------------------------------

N = 10000;     % numero particelle
nx = 4;        % dimensione stato

% Particelle iniziali: X0 ~ N(x0_hat, P0)
particles = mvnrnd(x0_hat', P0, N)';   % 4 x N

% Pesi iniziali uniformi
Weight = ones(1,N)/N;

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

% Plot distribuzione iniziale
figure('Name','Distribuzione iniziale particelle');

for i = 1:nx
    subplot(nx,1,i);
    histogram(particles(i,:), 80);
    grid on;
    xlabel(state_names{i});
    ylabel('Numero particelle');
    title(['Distribuzione particelle - ', state_names{i}]);
end

%---------------------------------------------------
%% Setup simulazione
%---------------------------------------------------

dt = filter_param.Ts;
v0 = [0; 0];      % rumore nullo per misura predetta

x_hat = x0_hat;
x = x0;

resampling = 0;

T_tot = 20;
Nt = round(T_tot/dt) + 1;

X_HAT   = zeros(nx, Nt);
X_TILDE = zeros(nx, Nt);
X_TRUE  = zeros(nx, Nt);
NEFF    = zeros(1, Nt);

%---------------------------------------------------
%% Setup video distribuzione particelle
%---------------------------------------------------

video_name = 'distribuzione_particelle_PF.mp4';

vid = VideoWriter(video_name, 'MPEG-4');
vid.FrameRate = 20;
vid.Quality = 95;
open(vid);

% Salva un frame ogni skipFrame step.
% Con dt = 0.002 e skipFrame = 10, hai un frame ogni 0.02 s.
skipFrame = 10;

figVid = figure('Name','Distribuzione particelle nel tempo');
figVid.Position = [100 100 1200 800];

% Limiti orizzontali degli istogrammi.
% Adattali ai valori reali se necessario.
x_limits = [
    0.3    0.9;      % delta_s
   -0.1    0.4;      % delta_t
   -5      5;        % dzs
   -5      5         % dzu
];

%---------------------------------------------------
%% Ciclo Particle Filter
%---------------------------------------------------

for k = 1:Nt

    time = (k-1)*dt;

    X_TRUE(:,k) = x;

    % rumore vero in uscita al tempo corrente
    v = [
        sqrt(Sigma_acc)   * randn;
        sqrt(Sigma_lidar) * randn
    ];

    % rumore di processo vero al tempo corrente
    w = sqrt(Sigma_w) * randn;

    %---------------------------------------------------
    % CORREZIONE
    %---------------------------------------------------

    % misura reale rumorosa
    y_m = stima_uscita_simul(x, u, v, param);       % 2 x 1

    % misura predetta per ogni particella, senza rumore
    y_pre = stima_uscita_simul_particles(particles, u, v0, param);  % 2 x N

    % innovazione
    e = y_m - y_pre;       % 2 x N

    e1 = e(1,:);
    e2 = e(2,:);

    % log-likelihood gaussiana
    logLik = -0.5 * ( ...
        (e1.^2 ./ Sigma_acc) + ...
        (e2.^2 ./ Sigma_lidar) );

    % protezione numerica
    logLik(~isfinite(logLik)) = -realmax;

    % stabilizzazione log-likelihood
    logLik = logLik - max(logLik);

    Lik = exp(logLik);

    % aggiorno i pesi
    Weight = Weight .* Lik;

    % normalizzazione protetta
    sumW = sum(Weight);

    if sumW <= eps || ~isfinite(sumW)
        warning('Pesi degenerati a t = %.4f s: reset a pesi uniformi', time);
        Weight = ones(1,N)/N;
    else
        Weight = Weight ./ sumW;
    end

    % numero efficace di particelle
    Neff = 1 / sum(Weight.^2);
    NEFF(k) = Neff;

    % stima dello stato al tempo corrente
    x_hat = particles * Weight.';
    x_tilde = x - x_hat;

    % salvataggio
    X_HAT(:,k) = x_hat;
    X_TILDE(:,k) = x_tilde;

    %---------------------------------------------------
    % RICAMPIONAMENTO
    %---------------------------------------------------

    if Neff < N/2
        [particles, Weight] = resampling_particel(particles, Weight);
        resampling = resampling + 1;
        fprintf('Resampling #%d a t = %.4f s, Neff = %.1f\n', ...
            resampling, time, Neff);
    end

    %---------------------------------------------------
    % VIDEO DISTRIBUZIONE PARTICELLE
    %---------------------------------------------------

    if mod(k, skipFrame) == 0 || k == 1 || k == Nt

        clf(figVid);

        for i = 1:nx
            subplot(2,2,i);

            histogram(particles(i,:), 80, 'Normalization', 'count');

            grid on;
            hold on;

            xlabel([state_names{i}, ' ', state_units{i}]);
            ylabel('Numero particelle');
            title(['Distribuzione di ', state_names{i}]);

            xlim(x_limits(i,:));

            % linea stato vero
            xline(x(i), 'LineWidth', 2, 'LineStyle', '--');

            % linea stima PF
            xline(x_hat(i), 'LineWidth', 2, 'LineStyle', '-');

            legend('Particelle', 'Stato vero', 'Stima PF', ...
                   'Location', 'best');
        end

        sgtitle(sprintf(['Distribuzione particelle - t = %.3f s, ', ...
                         'Neff = %.0f, resampling = %d'], ...
                         time, Neff, resampling));

        drawnow;

        frame = getframe(figVid);
        writeVideo(vid, frame);
    end

    %---------------------------------------------------
    % PREDIZIONE
    %---------------------------------------------------

    % rumore Monte Carlo per ciascuna particella
    w_sim = sqrt(Sigma_w) * randn(1, N);

    % predizione particelle
    particles = predizione_simul_particles(particles, u, w_sim, param, dt);

    % predizione sistema vero
    x = predizione_simul(x, u, w, param, dt);

    % check numerici
    if any(~isfinite(particles(:)))
        error('Particles contengono NaN/Inf a t = %.4f s', time);
    end

    if any(~isfinite(x))
        error('Stato vero x contiene NaN/Inf a t = %.4f s', time);
    end

    if any(~isfinite(Weight))
        error('Weight contiene NaN/Inf a t = %.4f s', time);
    end

end

% chiusura video
close(vid);
disp(['Video salvato come: ', video_name]);

%---------------------------------------------------
%% Plot risultati
%---------------------------------------------------

t = (0:Nt-1) * dt;

%% Figura 1: stato vero vs stima
figure('Name','Particle Filter - Stato vero vs stima');

for i = 1:4
    subplot(4,1,i);
    plot(t, X_TRUE(i,:), 'LineWidth', 1.2);
    hold on;
    plot(t, X_HAT(i,:), '--', 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Stato: ', state_names{i}]);
    legend('Vero', 'Stimato');
end

sgtitle('Particle Filter - Stato vero vs stato stimato');

%% Figura 2: errore di stima
figure('Name','Particle Filter - Errore di stima');

for i = 1:4
    subplot(4,1,i);
    plot(t, X_TILDE(i,:), 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Errore di stima: \tilde{x}_{', num2str(i), '}']);
end

sgtitle('Particle Filter - Errore di stima');

%% Figura 3: Neff
figure('Name','Particle Filter - Numero efficace particelle');

plot(t, NEFF, 'LineWidth', 1.2);
hold on;
yline(N/2, '--', 'Soglia N/2');
grid on;
xlabel('Tempo [s]');
ylabel('N_{eff}');
title('Numero efficace di particelle');