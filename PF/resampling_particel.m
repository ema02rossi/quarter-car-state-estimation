function [particles_new, Weight_new] = resampling_particel(particles, Weight)
% -------------------------------------------------------------------
% funzione che date le particelle e i pesi effettua resampling

% INPUT
% Particles (nx x N),   Weight (1 x N)
% -------------------------------------------------------------------

[nx, N] = size(particles);
particles_new = zeros(nx,N);

idx = zeros(1,N); % indice dove memorizzo dove la particella news andrà

cumulative = cumsum(Weight); % funzione cumulativa di probabilità
cumulative(end) = 1;

u = rand(1, N); % N numeri random tra 0 e 1
j = 1;

for i = 1:N
    while u(i) > cumulative(j)
        j = j + 1;
    end
    idx(i) = j; % l'indice rispetto alle particelle vecchie di quella che sarà la particella nuova
    particles_new(:, i) = particles(:, idx(i)); % Resample 
end

Weight_new = ones(1, N) / N;

end
