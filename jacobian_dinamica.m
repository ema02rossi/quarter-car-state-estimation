function [F,D] = jacobian_dinamica(x_hat, u, w, param, dt)

%piccolo incremento per calcolare jacobiano numerico
epsilon = 1e-8;

f0 = predizione_simul(x_hat, u, w, param, dt);

F = zeros(4,4); % matrice linearizzato Fk

for i = 1 : 4
    x_hat_perturbed = x_hat; % Create a copy of x_hat for perturbation
    x_hat_perturbed(i) = x_hat_perturbed(i) + epsilon; % Perturb the i-th element
    f1 = predizione_simul(x_hat_perturbed, u, w, param, dt); % Evaluate the perturbed state
    F(:, i) = (f1 - f0) / epsilon; % Compute the Jacobian column
end

f1 = predizione_simul(x_hat, u, w + epsilon, param, dt);
D = (f1 - f0) / epsilon; % Compute the Jacobian for the input perturbation


end