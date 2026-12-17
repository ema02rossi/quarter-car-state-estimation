function y_hat = stima_uscita_simul(x_hat, u, v, param)

%nota: implementato con rumore di v che verrà messo a zero nella stima

 %spacchetto param per ricavare i parametri fisici del sistema

ms = param.ms;
mu = param.mu;

ks0 = param.ks0;
alpha  = param.alpha;
bs = param.bs;

kt = param.kt;
bt = param.bt;

g = param.g;


% definisco i deltaz e le rielative derivate
delta_s = x_hat(1);
delta_t = x_hat(2);

dot_delta_s = x_hat(3) - x_hat(4);

%definisco Fs ed Ft
Fs = ks0 * delta_s + alpha * delta_s^3 + bs * dot_delta_s;

ddz_s = u(1)/ms - Fs/ms + v(1);

height = delta_s + delta_t + v(2);


%stimo le accelerazioni in uscita
y_hat = [ddz_s; height];



end