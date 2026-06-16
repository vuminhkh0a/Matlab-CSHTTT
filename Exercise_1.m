% Ex 1: Gaussian PDF
% Ex 1.1: PDF 
% Ex 1.2: Gaussian noise

clear; clc;

% Ex 1.1
t_a = 0.05;
x = -4:t_a:4;
p = (1/sqrt(2*pi)) * exp(-x.^2/2);
check1 = trapz(x, p);

figure(1);
plot(x, p);
title('Ex 1.1: PDF of a Gaussian distributed random variable', 'FontSize', 12);
xlabel('x', 'FontSize', 12);
ylabel('P(x)', 'FontSize', 12);

% Ex 1.2
mu = 0;
sigma_mu = 1;
n = 1000000;
y = randn(1, n);

m = mean(y);
variance = std(y)^2;

x2 = -4:0.1:4;
c = hist(y, x2);
p_theo = (1/(sqrt(2*pi)*sigma_mu)) * exp(-(x2-mu).^2/(2*sigma_mu^2));

figure(2);
stem(x2, c/n/(x2(2)-x2(1)));
hold on;
plot(x2, p_theo, 'r', 'LineWidth', 1.5);
title('Ex 1.2: Gaussian distributed PDF (Theoretical vs Experimental)');
xlabel('X');
ylabel('P(X)');
legend('Experimental', 'Theoretical');
hold off;