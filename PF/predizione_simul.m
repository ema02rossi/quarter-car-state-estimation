function x_predict = predizione_simul(x, u, w, param, dt)

x_predict = zeros(length(x),1);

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

delta_s = x(1);
delta_t = x(2);

dot_delta_s = x(3) - x(4);
dot_delta_t = x(4) - w;

%definisco Fs ed Ft

Fs = ks0 * delta_s + alpha * delta_s^3 + bs * dot_delta_s;
Ft = kt * delta_t + bt * dot_delta_t;

ddx1 = u(1)/ms - Fs/ms;
ddx2 = Fs/mu - Ft/mu -u(1)/mu + u(2)/mu;


% discretizziamo secondo Eulero in avanti

x_predict(1) = x(1) + dot_delta_s * dt;
x_predict(2) = x(2) + dot_delta_t * dt;

x_predict(3) = x(3) + ddx1 * dt;
x_predict(4) = x(4) + ddx2 * dt;

end