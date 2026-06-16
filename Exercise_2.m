% Ex 2: ACF, PSD, Rice, and Chi-square distribution
% Ex 2.1: ACF
% Ex 2.2: PSD
% Ex 2.3: Rice distribution
% Ex 2.4: Chi-square distribution

clear; clc;

% Ex 2.1 
f_c = 900e6;
c_0 = 3e8;
v = 109.2e3 / 3600;
f_m = v * f_c / c_0;
ohm_p = 2;
t = 0:0.001:0.08;

phi_gIgI = (ohm_p/2) * besselj(0, 2*pi*f_m*t);

figure(1);
plot(t, phi_gIgI);
title('Ex 2.1: The autocorrelation function ACF');
xlabel('\tau');
ylabel('\phi_{gIgI}(\tau)');
legend('\phi_{gIgI}(\tau)');

% Ex 2.2 
z = -100:1:100;
S_gIgI = zeros(1, length(z));
for i = 1:length(z)
    f = z(i);
    if abs(f) <= f_m
        S_gIgI(i) = (ohm_p / (2*pi*f_m)) / sqrt(1 - (f/f_m)^2);
    end
end

figure(2);
plot(z, S_gIgI);
title('Ex 2.2: The power spectral density (PSD)');
xlabel('f');
ylabel('S_{gIgI}(f)');
legend('S_{gIgI}(f)');

% Ex 2.3 
x_rice = 0:0.01:3;
ohm_p_rice = 1;
k_vals = [0, 3, 80];
colors = {'b-', 'r.', 'g-.'};

figure(3);
hold on;
for i = 1:length(k_vals)
    k = k_vals(i);
    p_alpha = (2.*x_rice.*(k+1)/ohm_p_rice) .* exp(-k - ((k+1).*x_rice.^2/ohm_p_rice)) .* besseli(0, (2.*x_rice.*sqrt(k*(k+1)/ohm_p_rice)));
    plot(x_rice, p_alpha, colors{i});
end
title('Ex 2.3: The Rice Distribution');
xlabel('x');
ylabel('p_{\alpha}(x)');
legend('k=0', 'k=3', 'k=80');
hold off;

% --- Ex 2.4 ---
figure(4);
hold on;
for i = 1:length(k_vals)
    k = k_vals(i);
    p_alpha2 = (k+1)/ohm_p_rice .* exp(-k - ((k+1).*x_rice./ohm_p_rice)) .* besseli(0, (2*sqrt(k*(k+1).*x_rice./ohm_p_rice)));
    plot(x_rice, p_alpha2, colors{i});
end
title('Ex 2.4: The non-central chi-square Distribution');
xlabel('x');
ylabel('p_{\alpha^2}(x)');
legend('k=0', 'k=3', 'k=80');
hold off;