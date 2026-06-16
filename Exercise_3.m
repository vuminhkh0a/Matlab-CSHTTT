% Ex 3: LCR, ADF, and Nakagami distribution
% Ex 3.1: LCR
% Ex 3.2: ADF
% Ex 3.3.1: Nakagami distribution
% Ex 3.3.2: Nakagami distributions

clear; clc;

% Ex 3.1, 3.2 
k_vals = [0, 3, 10];
R = 0.0001:0.05:4.51;
ohm_p = 1;
rau = R ./ sqrt(ohm_p);
colors = {'b-', 'r.', 'k-.'};

figure(1); hold on;
figure(2); hold on;

for idx = 1:length(k_vals)
    k = k_vals(idx);
    L_R = sqrt(2*pi*(k+1)) .* rau .* exp(-k - (k+1).*rau.^2) .* besseli(0, (2.*rau.*sqrt(k*(k+1))));

    figure(1);
    plot(R, L_R, colors{idx});

    CDF = zeros(1, length(R));
    for j = 1:length(R)
        r = R(j);
        x = linspace(0, r);
        p = (2.*x.*(k+1)/ohm_p) .* exp(-k - ((k+1).*x.^2/ohm_p)) .* besseli(0, (2.*x.*sqrt(k*(k+1)/ohm_p)));
        CDF(j) = trapz(x, p);
    end
    ADF = CDF ./ L_R;

    figure(2);
    plot(R, ADF, colors{idx});
end

figure(1);
title('Ex 3.1: The Level Crossing Rate (LCR)');
xlabel('R'); ylabel('L_R(R)/f_m');
legend('k=0', 'k=3', 'k=10');
hold off;

figure(2);
axis([0 2 0 3]);
title('Ex 3.2: The average duration of fading (ADF)');
xlabel('R'); ylabel('t(R)*f_m');
legend('k=0', 'k=3', 'k=10');
hold off;

% Ex 3.3.1 
m_vals = [0.5, 1, 4, 20];
x_nak = 0:0.05:3;
styles = {'b-', 'r.', 'g-.', 'm--'};

figure(3); hold on;
for idx = 1:length(m_vals)
    m = m_vals(idx);
    p_alpha = (2*m^m .* x_nak.^(2*m-1) / (gamma(m)*ohm_p^m)) .* exp(-m .* x_nak.^2 / ohm_p);
    plot(x_nak, p_alpha, styles{idx});
end
title('Ex 3.3.1: The Nakagami distribution p_{\alpha}(x)');
xlabel('x'); ylabel('p_{\alpha}(x)');
legend('m=0.5', 'm=1', 'm=4', 'm=20');
hold off;

% Ex 3.3.2 
figure(4); hold on;
k_rice = 2;
m_nak = 1.8;
x_comp = 0:0.01:3;

p_rice = (2.*x_comp.*(k_rice+1)/ohm_p) .* exp(-k_rice - ((k_rice+1).*x_comp.^2/ohm_p)) .* besseli(0, (2.*x_comp.*sqrt(k_rice*(k_rice+1)/ohm_p)));
plot(x_comp, p_rice, 'b-');

p_nak = (2*m_nak^m_nak .* x_comp.^(2*m_nak-1) / (gamma(m_nak)*ohm_p^m_nak)) .* exp(-m_nak .* x_comp.^2 / ohm_p);
plot(x_comp, p_nak, 'r-.');

title('Ex 3.3.2: The Rice & Nakagami distribution p_{\alpha}(x)');
xlabel('x'); ylabel('p_{\alpha}(x)');
legend('Rice p_{\alpha}(x) with k=2', 'Nakagami p_{\alpha}(x) with m=1.8');
hold off;