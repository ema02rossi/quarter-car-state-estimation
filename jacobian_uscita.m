function [H, M] = jacobian_uscita(x_hat, u, v, param)

%piccolo incremento per calcolare jacobiano numerico
epsilon = 1e-8;

h0 = stima_uscita_simul(x_hat, u, v, param);

H = zeros(2,4);
M = zeros(2,2);

for i = 1 : 4
    x_hat_perturbed = x_hat; % Create a copy of x_hat for perturbation
    x_hat_perturbed(i) = x_hat_perturbed(i) + epsilon; % Perturb the i-th element
    h1 = stima_uscita_simul(x_hat_perturbed, u, v, param); % Evaluate the perturbed state
    H(:, i) = (h1 - h0) / epsilon; % Compute the Jacobian column
end


for j = 1 : 2
    v_perturbed = v;
    v_perturbed(j) = v_perturbed(j) + epsilon;
    h1 = stima_uscita_simul(x_hat, u, v_perturbed, param);
    M(:,j) = (h1 - h0) / epsilon; % Compute the Jacobian for the input perturbation

end
end