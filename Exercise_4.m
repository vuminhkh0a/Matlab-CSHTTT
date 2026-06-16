% Ex 4: Rice sum of sinusoids 

clear; clc;

% Ex 4.1
f_m = 91;
b = 1;
N1 = 9;
N2 = 10;

n1 = 1:N1;
c1 = sqrt(2*b/N1) * ones(1, N1);
f1 = f_m * sin(pi*(n1 - 0.5)/(2*N1));
th1 = 2*pi*n1/(N1+1);

n2 = 1:N2;
c2 = sqrt(2*b/N2) * ones(1, N2);
f2 = f_m * sin(pi*(n2 - 0.5)/(2*N2));
th2 = 2*pi*n2/(N2+1);

% Ex 4.3 
f_s = 270800;
T_sim = 0.4;
t = 0:1/f_s:T_sim;

g1 = deterministic_g(c1, f1, th1, t);
g2 = deterministic_g(c2, f2, th2, t);
g_process = g1 + 1i*g2;
alpha = abs(g_process);
alpha_dB = 20*log10(alpha);

figure(1);
plot(t, alpha_dB);
title('Ex 4.3: The channel amplitude in dB');
xlabel('t'); ylabel('\alpha(t)');
legend('\alpha(t) in dB');

% Ex 4.4 
f_s2 = 50000;
T_sim2 = 20;
t2 = 0:1/f_s2:T_sim2;

g1_2 = deterministic_g(c1, f1, th1, t2);
g2_2 = deterministic_g(c2, f2, th2, t2);
g_process2 = g1_2 + 1i*g2_2;
alpha2 = abs(g_process2);

x_hist = 0:0.1:3;
hist_alpha = hist(alpha2, x_hist);

figure(2);
stem(x_hist, hist_alpha / length(alpha2) / (x_hist(2)-x_hist(1)));
hold on;
k_param = 0;
ohm_p_param = 2;
p_alpha = (2.*x_hist.*(k_param+1)/ohm_p_param) .* exp(-k_param - ((k_param+1).*x_hist.^2/ohm_p_param)) .* besseli(0, (2.*x_hist.*sqrt(k_param*(k_param+1)/ohm_p_param)));
plot(x_hist, p_alpha, 'r');
title('Ex 4.4: The PDF of \alpha(x)');
xlabel('x'); ylabel('P_{\alpha}(x)');
legend('p_{\alpha}(x) Simulation', 'Rayleigh distribution (Theory)');
hold off;

% Ex 4.5 & 4.6 
f_s3 = 1000;
T_s3 = 1/f_s3;
t3 = (10000*T_s3):T_s3:(20000*T_s3);
g1_3 = deterministic_g(c1, f1, th1, t3);

phi_g1g1 = xcorr(g1_3, 'biased');
tau_max = 0.08;
tau = 0:T_s3:tau_max;
phi_g1g1_select = phi_g1g1((length(phi_g1g1)+1)/2 : (length(phi_g1g1)+1)/2 + tau_max/T_s3);

f_c = 900e6; c_0 = 3e8; v = 109.2e3/3600; f_m_theory = v*f_c/c_0;
phi_g1g1_theory = (ohm_p_param/2) * besselj(0, 2*pi*f_m_theory*tau);

fay = zeros(1, length(tau));
for n = 1:N1
    fay = fay + (c1(n)^2/2) * cos(2*pi*f1(n).*tau);
end

figure(3);
plot(tau, fay, 'b-');
hold on;
plot(tau, phi_g1g1_theory, 'r-');
plot(tau, phi_g1g1_select, 'k.');
title('Ex 4.6: The autocorrelation function (ACF) of the process g1');
xlabel('\tau in seconds'); ylabel('\phi_{g1g1}(\tau)');
legend('Simulation model (Theory)', 'Reference model', 'Simulation');
hold off;

% Ex 4.8 
PSD_S = fft(phi_g1g1);
len_S = length(PSD_S);
f_PSD = (-(len_S-1)/2 : (len_S-1)/2) / len_S * f_s3;

f_ref = -f_m:1:f_m;
S_f = ohm_p_param/2/pi/f_m ./ sqrt(1 - (f_ref/f_m).^2);

f_tilde = [-f1(N1:-1:1), f1];
S_mm_tilde = [c1(N1:-1:1).^2, c1.^2]/4;

figure(4);
plot(f_PSD, fftshift(abs(PSD_S)/len_S), 'b--');
hold on;
plot(f_ref, S_f, 'r-');
stem(f_tilde, S_mm_tilde, 'm:x');
ax = axis; ax(1) = -100; ax(2) = 100; ax(3) = 0; ax(4) = 0.08; axis(ax);
title('Ex 4.8: Power spectral density of the simulation model');
xlabel('Doppler frequency, f in Hz'); ylabel('PSD, S_{g_1g_1}(f)');
legend('Simulation', 'Reference Model', 'Simulation Model');
hold off;

function y = deterministic_g(c, f, th, t)
    y = zeros(size(t));
    for n = 1:length(f)
        y = y + c(n) * cos(2*pi*f(n).*t + th(n));
    end
end