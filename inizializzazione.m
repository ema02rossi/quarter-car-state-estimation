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

delta_s0 = 0.60;    % posizione verticale del telaio (m)
delta_t0 = 0.15;    % posizione verticale della ruota (m)
dzs0 = 0;   % velocità verticale del telaio (m/s)
dzu0 = 0;   % velocità verticale della ruota (m/s)

x0 = [delta_s0; delta_t0; dzs0; dzu0];   %stato iniziale del sistema effettivo

Sigma_w = 1e-6;    %varianza del disturbo di processo (m^2/s^2)

param.Sigma_w = Sigma_w;

w_bar = 0;  %valor medio del disturbo di processo (m/s)

%-------------------------------------
%% Parametri dei sensori
%-------------------------------------
f_sensor = 50;  % [Hz]

Sigma_acc = 3.61 * 1e-3; % varianza sul sensore accelerometro   [m^2/s^4]

Sigma_lidar = 9e-4; % varianza sul sensore lidar usato per misurare l'altezza del telaio rispetto al suolo  [m^2]
%---------------------------------------------------
%% Inizializzazione parametri filtro
%---------------------------------------------------

% Definizione dei parametri del filtro di Kalman

epsi = [-0.05; 0.05; zeros(2,1)];

Q = Sigma_w;  % Covarianza del processo [1x1]
R = diag([Sigma_acc,Sigma_lidar]); % Covarianza della misura [ 2x2]
P0 = diag([0.01,0.01,0.001,0.001]);  % Matrice di covarianza iniziale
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
