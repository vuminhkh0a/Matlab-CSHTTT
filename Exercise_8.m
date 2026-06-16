% Ex 8: Symbol error ratio of an OFDM system over a time variant channel
% Ex 8.1, 8.2: Time invariant channel with and without guard interval
% Ex 8.3: Time variant channel Monte Carlo

clear; clc;

NFFT = 64;
M_ary = 16;
t_a = 50e-9;
rho = [1.0, 0.6095, 0.4945, 0.3940, 0.2371, 0.1900, 0.1159, 0.0699, 0.0462]; 
h = sqrt(rho);
N_P = length(rho);
H_ch = fft([h, zeros(1, NFFT - N_P)]);

NofOFDMSymbol = 1000;
length_data = NofOFDMSymbol * NFFT;

source_data = randi([0, M_ary-1], length_data, 1);
symbols = source_data;

QAM_Symbol = custom_16qam_mod(symbols); 
Data_Pattern = reshape(QAM_Symbol, NFFT, NofOFDMSymbol).';

% Ex 8.1, 8.2: Time Invariant Channel
G_vals = [9, 0];
colors = {'bo', 'r*'};
snr_min = 0; snr_max = 25; step = 5;
snr_range = snr_min:step:snr_max;

figure(1); hold on;

ser_inv_G9 = zeros(1, length(snr_range)); 

for g_idx = 1:length(G_vals)
    G = G_vals(g_idx);
    ser_inv = zeros(1, length(snr_range));
    
    for s_idx = 1:length(snr_range)
        snr_raw = snr_range(s_idx);
        snr_adj = snr_raw - 10*log10((NFFT+G)/NFFT);
        
        rs_frame = [];
        for i = 1:NofOFDMSymbol
            OFDM_signal_tem = OFDM_Modulator(Data_Pattern(i,:), NFFT, G);
            rs = conv(OFDM_signal_tem, h);
            rs = custom_awgn(rs, snr_adj);
            rs_frame = [rs_frame; rs];
        end
        
        data_symbol = [];
        for i = 1:NofOFDMSymbol
            if (N_P > G+1) && (i > 1)
                prev = rs_frame(i-1, :);
                ISI_term = prev(NFFT+2*G+1 : NFFT+G+N_P-1);
                ISI = [ISI_term, zeros(1, length(prev) - length(ISI_term))];
                rs_i = rs_frame(i, :) + ISI;
            else
                rs_i = rs_frame(i, :);
            end
            
            Demod_sig = OFDM_Demodulator(rs_i, NFFT, NFFT, G);
            d = Demod_sig ./ H_ch;
            demod_sym = custom_16qam_demod(d);
            data_symbol = [data_symbol; demod_sym.'];
        end
        errors = sum(symbols(:) ~= data_symbol(:));
        ratio = errors / length(symbols(:));
        ser_inv(s_idx) = ratio;
    end
    
    if G == 9
        ser_inv_G9 = ser_inv;
    end
    
    semilogy(snr_range, ser_inv, colors{g_idx}, 'LineWidth', 1.2, 'MarkerSize', 8);
end
title('Ex 8.2: Comparison of SER with and without Guard Interval');
xlabel('SNR in dB'); ylabel('SER');
legend('G=9', 'G=0');
grid on; hold off;

% Ex 8.3: Time Variant Channel (Monte Carlo)
G = 9;
symbol_duration = NFFT * t_a;
num_sums = 40;
f_dmax = 50.0;

Number_Relz = 10; 
ser_relz = zeros(Number_Relz, length(snr_range));

for relz = 1:Number_Relz
    u = rand(N_P, num_sums);
    for s_idx = 1:length(snr_range)
        snr_raw = snr_range(s_idx);
        snr_adj = snr_raw - 10*log10((NFFT+G)/NFFT);
        
        rs_frame = []; h_frame = []; initial_time = 0;
        
        for i = 1:NofOFDMSymbol
            OFDM_signal_tem = OFDM_Modulator(Data_Pattern(i,:), NFFT, G);
            [h_var, t_next] = MCM_channel_model(u, initial_time, num_sums, symbol_duration, f_dmax, rho);
            h_frame = [h_frame; h_var];
            
            rs = conv(OFDM_signal_tem, h_var);
            rs = custom_awgn(rs, snr_adj);
            rs_frame = [rs_frame; rs];
            initial_time = t_next;
        end
        
        data_symbol = [];
        for i = 1:NofOFDMSymbol
            if (N_P > G+1) && (i > 1)
                prev = rs_frame(i-1, :);
                ISI_term = prev(NFFT+2*G+1 : NFFT+G+N_P-1);
                ISI = [ISI_term, zeros(1, length(prev) - length(ISI_term))];
                rs_i = rs_frame(i, :) + ISI;
            else
                rs_i = rs_frame(i, :);
            end
            
            Demod_sig = OFDM_Demodulator(rs_i, NFFT, NFFT, G);
            H_curr = fft([h_frame(i,:), zeros(1, NFFT - N_P)]);
            d = Demod_sig ./ H_curr;
            demod_sym = custom_16qam_demod(d);
            data_symbol = [data_symbol; demod_sym.'];
        end
        errors = sum(symbols(:) ~= data_symbol(:));
        ratio = errors / length(symbols(:));
        ser_relz(relz, s_idx) = ratio;
    end
end
ser_variant = mean(ser_relz, 1);

figure(2);
semilogy(snr_range, ser_inv_G9, 'bo', 'LineWidth', 1.2, 'MarkerSize', 8); hold on;
semilogy(snr_range, ser_variant, 'r*', 'LineWidth', 1.2, 'MarkerSize', 8);
title('Ex 8.3: Comparison of SER (Invariant vs Time-Variant Channel)');
xlabel('SNR in dB'); ylabel('SER');
legend('Time-invariant channel, f_{Dmax}=0', 'Time-variant channel, f_{Dmax}=50 Hz');
grid on; hold off;


function y = OFDM_Modulator(data, NFFT, G)
    chnr = length(data);
    x = [data, zeros(1, NFFT - chnr)];
    a = ifft(x);
    y = [a(NFFT-G+1:NFFT), a];
end

function y = OFDM_Demodulator(data, chnr, NFFT, G)
    x_remove_guard = data(G+1:NFFT+G);
    x = fft(x_remove_guard);
    y = x(1:chnr);
end

function [h_out, t_next] = MCM_channel_model(u, initial_time, num_sums, sym_dur, f_dmax, chan_coeffs)
    t = initial_time;
    Channel_Length = length(chan_coeffs);
    h_vector = zeros(1, Channel_Length);
    for k = 1:Channel_Length
        u_k = u(k, :);
        phi = 2 * pi * u_k;
        f_d = f_dmax * sin(2 * pi * u_k);
        h_tem = chan_coeffs(k) * 1/sqrt(num_sums) * sum(exp(1i.*phi) .* exp(1i*2*pi.*f_d.*t));
        h_vector(k) = h_tem;
    end
    h_out = h_vector;
    t_next = initial_time + sym_dur;
end

% Custom 16-QAM Modulator (Normalized average power = 1)
function sym_out = custom_16qam_mod(sym_in)
    I = 2 * mod(sym_in, 4) - 3;
    Q = 2 * floor(sym_in / 4) - 3;
    sym_out = (I + 1i * Q) / sqrt(10);
end

% Custom 16-QAM Demodulator
function sym_out = custom_16qam_demod(rx_in)
    rx_unnorm = rx_in * sqrt(10);
    I_est = max(0, min(3, round((real(rx_unnorm) + 3) / 2)));
    Q_est = max(0, min(3, round((imag(rx_unnorm) + 3) / 2)));
    sym_out = I_est + 4 * Q_est;
end

% Custom AWGN Adder
function rs_noisy = custom_awgn(rs, snr_dB)
    sig_power = mean(abs(rs).^2);
    noise_power = sig_power / (10^(snr_dB / 10));
    noise = sqrt(noise_power/2) * (randn(size(rs)) + 1i * randn(size(rs)));
    rs_noisy = rs + noise;
end