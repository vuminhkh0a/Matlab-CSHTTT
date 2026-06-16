% Ex 6: BEP of a QPSK system over AWGN and Rayleigh
% Ex 6.1, 6.2: BEP over AWGN
% Ex 6.3, 6.4: BEP over Rayleigh fading

clear; clc;

x = round(rand(1, 100000));
S = zeros(1, length(x)/2);
for i = 1:2:length(x)
    if x(i)==0 && x(i+1)==0
        S((i+1)/2) = exp(1i*pi/4);
    elseif x(i)==0 && x(i+1)==1
        S((i+1)/2) = exp(1i*3*pi/4);
    elseif x(i)==1 && x(i+1)==1
        S((i+1)/2) = exp(1i*5*pi/4);
    elseif x(i)==1 && x(i+1)==0
        S((i+1)/2) = exp(1i*7*pi/4);
    end
end

% Ex 6.1, 6.2
SNR_db_awgn = 0:2:8;
BEP_awgn_sim = zeros(1, length(SNR_db_awgn));
for i = 1:length(SNR_db_awgn)
    errors = cha(SNR_db_awgn(i), S, x);
    BEP_awgn_sim(i) = errors / length(x);
end

SNR_linear = 10.^(SNR_db_awgn/10);
BEP_awgn_theo = erfc(sqrt(2*SNR_linear)/sqrt(2))/2;

figure(1);
semilogy(SNR_db_awgn, BEP_awgn_theo, 'ro--'); hold on;
semilogy(SNR_db_awgn, BEP_awgn_sim, 'bx--');
title('Ex 6.2: The bit error probability (AWGN)');
xlabel('SNR in dB'); ylabel('P_b');
legend('Theory', 'Simulation');
grid on; hold off;

% Ex 6.3 & 6.4
S_ray = S(1:20000);
x_ray = x(1:40000);

f_m = 91; b = 1/2; N1 = 9; N2 = N1 + 1;
n1 = 1:N1; f1 = f_m * sin(pi/2/N1*(n1 - 0.5));
c1 = sqrt(2*b/N1) * ones(size(f1)); th1 = rand(size(f1)) * 2*pi;
n2 = 1:N2; f2 = f_m * sin(pi/2/N2*(n2 - 0.5));
c2 = sqrt(2*b/N2) * ones(size(f2)); th2 = rand(size(f2)) * 2*pi;

f_s = 270800; T_symb = 1/f_s;
t = (0:length(S_ray)-1) * T_symb;

g1 = zeros(size(t)); g2 = zeros(size(t));
for n = 1:N1, g1 = g1 + c1(n)*cos(2*pi*f1(n)*t + th1(n)); end
for n = 1:N2, g2 = g2 + c2(n)*cos(2*pi*f2(n)*t + th2(n)); end
g = g1 + 1i*g2;

FS = g .* S_ray;
theta_m = [pi/4, 3*pi/4, 5*pi/4, 7*pi/4];
S_m = exp(1i*theta_m);

SNR_db_ray = 0:5:30;
BEP_ray_sim = zeros(1, length(SNR_db_ray));
for i = 1:length(SNR_db_ray)
    errors = receiver(SNR_db_ray(i), S_m, FS, x_ray, S_ray, g);
    BEP_ray_sim(i) = errors / length(x_ray);
end

Gamma_average = 2 * b * 10.^(SNR_db_ray/10);
BEP_ray_theo = (1 - sqrt(Gamma_average ./ (1 + Gamma_average))) / 2;

figure(2);
semilogy(SNR_db_ray, BEP_ray_theo, 'r.--'); hold on;
semilogy(SNR_db_ray, BEP_ray_sim, 'bo');
title('Ex 6.4: BEP of slow flat Rayleigh fading channel');
xlabel('SNR in dB (\gamma_b)'); ylabel('P_b');
legend('BEP of QPSK over fading channel (Theory)', 'Simulation');
grid on; hold off;

function y = cha(SNR_db, S, x)
    Es = var(S); Eb = Es / 2;
    N_0 = Eb / 10^(SNR_db/10);
    N0 = sqrt(N_0/2) * (randn(size(S)) + 1i*randn(size(S)));
    NS = S + N0;
    
    theta_m = [pi/4, 3*pi/4, 5*pi/4, 7*pi/4];
    S_m = exp(1i*theta_m);
    R = zeros(1, length(x));
    
    for i = 1:length(S)
        d = abs(S_m - NS(i));
        [~, min_idx] = min(d);
        if min_idx == 1
            R(2*i-1) = 0; R(2*i) = 0;
        elseif min_idx == 2
            R(2*i-1) = 0; R(2*i) = 1;
        elseif min_idx == 3
            R(2*i-1) = 1; R(2*i) = 1;
        else
            R(2*i-1) = 1; R(2*i) = 0;
        end
    end
    y = sum(R ~= x);
end

function chann_1 = receiver(SNR_db, S_m, FS, x, S, g)
    Es = var(S); Eb = Es / 2;
    N_0 = Eb / 10^(SNR_db/10);
    N0 = sqrt(N_0/2) * (randn(size(FS)) + 1i*randn(size(FS)));
    NFS = (FS + N0) ./ g;
    
    R = zeros(1, length(x));
    for i = 1:length(FS)
        d = abs(S_m - NFS(i));
        [~, min_idx] = min(d);
        if min_idx == 1
            R(2*i-1) = 0; R(2*i) = 0;
        elseif min_idx == 2
            R(2*i-1) = 0; R(2*i) = 1;
        elseif min_idx == 3
            R(2*i-1) = 1; R(2*i) = 1;
        else
            R(2*i-1) = 1; R(2*i) = 0;
        end
    end
    chann_1 = sum(R ~= x);
end