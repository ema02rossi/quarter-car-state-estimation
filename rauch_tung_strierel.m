%--------------------------------------------------------------------------------------------------------
%% Questo script implementa offline l'algoritmo di Rauch-Tung-Striebel per la regolarizzazione
%--------------------------------------------------------------------------------------------------------

%--------------------------------------------------------------------------------------------------------
%% Lancio inizializzazione e modello Simulink
%--------------------------------------------------------------------------------------------------------

run('inizializzazione.m');

load_system('isi_simulink.slx');

simOut = sim('isi_simulink.slx');

%--------------------------------------------------------------------------------------------------------
%% Estrazione segnali
%--------------------------------------------------------------------------------------------------------

x_predizione = simOut.x_predizione.Data;
x_correzione = simOut.x_correzione.Data;

P_predizione = simOut.P_predizione.Data;
P_correzione = simOut.P_correzione.Data;

F = simOut.F.Data;

true_state_sampled = simOut.true_state_sampled.Data;

% Numero di campioni
dim = size(x_predizione, 3);

% Tempo della simulazione
t = simOut.tout;

% Se per qualche motivo tout non ha la stessa lunghezza dei segnali,
% uso un vettore temporale artificiale coerente con dim
if length(t) ~= dim
    T_simulazione = t(end);
    t = linspace(0, T_simulazione, dim).';
end

%--------------------------------------------------------------------------------------------------------
%% Implementazione algoritmo Rauch-Tung-Striebel
%--------------------------------------------------------------------------------------------------------

x_regolarizzato = zeros(4, 1, dim);
P_regolarizzata = zeros(4, 4, dim);

for k = dim:-1:1

    if k == dim
        
        x_regolarizzato(:,:,k) = x_correzione(:,:,k);
        P_regolarizzata(:,:,k) = P_correzione(:,:,k);

    else
        
        xkk = x_correzione(:,:,k);
        Pkk = P_correzione(:,:,k);

        xk_1_k = x_predizione(:,:,k+1);
        Pk_1_k = P_predizione(:,:,k+1);

        Fk_1_k = F(:,:,k+1);

        % Guadagno RTS
        Ck = Pkk * (Fk_1_k.') / Pk_1_k;

        % Stato regolarizzato
        x_regolarizzato(:,:,k) = xkk + Ck * ...
            (x_regolarizzato(:,:,k+1) - xk_1_k);

        % Covarianza regolarizzata
        P_regolarizzata(:,:,k) = Pkk + Ck * ...
            (P_regolarizzata(:,:,k+1) - Pk_1_k) * (Ck.');

        % Opzionale: forzo simmetria numerica della matrice di covarianza
        P_regolarizzata(:,:,k) = 0.5 * ...
            (P_regolarizzata(:,:,k) + P_regolarizzata(:,:,k).');

    end

end

%--------------------------------------------------------------------------------------------------------
%% Plot delle quattro componenti di x_regolarizzato
%--------------------------------------------------------------------------------------------------------

for i = 1:4

    figure;

    x_i = squeeze(x_regolarizzato(i, 1, :));

    plot(t, x_i, 'LineWidth', 1.5);
    grid on;

    xlabel('Tempo [s]');
    ylabel(['x_', num2str(i)]);
    title(['Componente ', num2str(i), ' di x\_regolarizzato']);

end

%--------------------------------------------------------------------------------------------------------
%% Plot della traccia di P_regolarizzata
%--------------------------------------------------------------------------------------------------------

traccia_P = zeros(dim, 1);

for k = 1:dim
    traccia_P(k) = trace(P_regolarizzata(:,:,k));
end

figure;

plot(t, traccia_P, 'LineWidth', 1.5);
grid on;

xlabel('Tempo [s]');
ylabel('traccia(P)');
title('Traccia di P\_regolarizzata');

%--------------------------------------------------------------------------------------------------------
%% Calcolo errore tra x_regolarizzato e x_vero
%--------------------------------------------------------------------------------------------------------

errore_x = x_regolarizzato - true_state_sampled;

%--------------------------------------------------------------------------------------------------------
%% Plot delle quattro componenti dell'errore x_regolarizzato - x_vero
%--------------------------------------------------------------------------------------------------------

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

    errore_i = squeeze(errore_x(i, 1, :));

    plot(t, errore_i, 'LineWidth', 1.5);
    grid on;

    xlabel('Tempo [s]', 'Interpreter', 'latex');
    ylabel(state_units{i}, 'Interpreter', 'latex');
    title(['Errore componente ', num2str(i), ': ', state_names{i}], ...
        'Interpreter', 'latex');

end

sgtitle('Errore RTS: $x_{\mathrm{regolarizzato}} - x_{\mathrm{vero}}$', ...
    'Interpreter', 'latex');
