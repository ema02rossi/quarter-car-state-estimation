%% run_and_plot_errore_stima.m

clear;
clc;
close all;

%% 1) Lancio inizializzazione
run('inizializzazione.m');

%% 2) Lancio modello Simulink
modelName = "isi_simulink";

load_system(modelName);

simOut = sim(modelName);

%% 3) Estraggo tempo e dati

errore = simOut.errore_di_stima;

% Uso il tempo del segnale, non tout
t = errore.Time;
data = errore.Data;

% Rimuove dimensioni singleton
data = squeeze(data);

% Porto data nel formato Nt x 4
if size(data,1) == length(t) && size(data,2) == 4
    % formato già corretto
elseif size(data,1) == 4 && size(data,2) == length(t)
    data = data.';
else
    error('Dimensione inattesa: size(data) = [%s], length(t) = %d', ...
        num2str(size(data)), length(t));
end

%% 4) Plot componenti errore di stima

state_names = {
    '$\tilde{x}_1 = \tilde{\delta}_s$'
    '$\tilde{x}_2 = \tilde{\delta}_t$'
    '$\tilde{x}_3 = \widetilde{\dot z_s}$'
    '$\tilde{x}_4 = \widetilde{\dot z_u}$'
};

state_units = {
    '[m]'
    '[m]'
    '[m/s]'
    '[m/s]'
};

figure;

for i = 1:4
    subplot(4,1,i);
    plot(t, data(:,i), 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Errore di stima: ', state_names{i}], 'Interpreter', 'latex');
end

sgtitle('Andamento delle componenti di errore di stima', 'Interpreter', 'latex');

%% Stato

stato = simOut.true_state_sampled;

% Uso il tempo del segnale, non tout
t = stato.Time;
data = stato.Data;

% Rimuove dimensioni singleton
data = squeeze(data);

% Porto data nel formato Nt x 4
if size(data,1) == length(t) && size(data,2) == 4
    % formato già corretto
elseif size(data,1) == 4 && size(data,2) == length(t)
    data = data.';
else
    error('Dimensione inattesa: size(data) = [%s], length(t) = %d', ...
        num2str(size(data)), length(t));
end

%% 4) Plot componenti errore di stima

state_names = {
    'x1'
    'x2'
    'x3'
    'x4'
};

state_units = {
    '[m]'
    '[m]'
    '[m/s]'
    '[m/s]'
};

figure;

for i = 1:4
    subplot(4,1,i);
    plot(t, data(:,i), 'LineWidth', 1.2);
    grid on;
    xlabel('Tempo [s]');
    ylabel(state_units{i});
    title(['Stato: ', state_names{i}], 'Interpreter', 'latex');
end

sgtitle('Andamento delle componenti dello stato', 'Interpreter', 'latex');