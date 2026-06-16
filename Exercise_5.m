% Ex 5: QPSK modulation and constellation diagrams
% Ex 5.1: QPSK modulation
% Ex 5.2: QPSK modulation with noise

clear; clc;

% Ex 5.1 
x = round(rand(1, 10000));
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

figure(1);
plot(S, '*');
hold on;
t = 0:0.01:2*pi;
plot(exp(1i*t), 'r--');
title('Ex 5.1: The complex signal-space diagram for 4-QPSK');
xlabel('\phi(t)'); ylabel('S_m');
axis([-1.2 1.2 -1.2 1.2]); axis square;
hold off;

% Ex 5.2 
Es = var(S);
Eb = Es / 2;
SNR_db = 6;
N_0 = Eb / 10^(SNR_db/10);

N = sqrt(N_0/2) * (randn(size(S)) + 1i*randn(size(S)));
R = S + N;

figure(2);
plot(R, '.');
hold on;
plot(S, 'r*', 'MarkerSize', 8, 'LineWidth', 1.5);
plot(exp(1i*t), 'r--');
title('Ex 5.2: The complex signal-space diagram of 4-QPSK with Noise');
xlabel('I'); ylabel('Q');
legend('Received R', 'Transmitted S');
axis([-2 2 -2 2]); axis square;
hold off;