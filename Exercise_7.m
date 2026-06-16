% Ex 7: BEP of a QPSK system with convolutional coding

clear; clc;

num_bits = 50000; 
meg = round(rand(1, num_bits));

x = conv_encode(meg);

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

SNR_db = 0:5;
BEP_coded = zeros(1, length(SNR_db));

for i = 1:length(SNR_db)
    errors = cha2_custom(SNR_db(i), S, meg);
    BEP_coded(i) = errors / length(meg);
end

SNR_uncoded = 0:8;
BEP_uncoded = zeros(1, length(SNR_uncoded));
for i = 1:length(SNR_uncoded)
    Es = var(S); Eb = Es / 2; N_0 = Eb / 10^(SNR_uncoded(i)/10);
    N0 = sqrt(N_0/2) * (randn(size(S)) + 1i*randn(size(S)));
    NS = S + N0;
    S_m = exp(1i * [pi/4, 3*pi/4, 5*pi/4, 7*pi/4]);
    R_uncoded = zeros(1, length(x));
    
    for k = 1:length(S)
        [~, min_idx] = min(abs(S_m - NS(k)));
        if min_idx == 1, R_uncoded(2*k-1) = 0; R_uncoded(2*k) = 0;
        elseif min_idx == 2, R_uncoded(2*k-1) = 0; R_uncoded(2*k) = 1;
        elseif min_idx == 3, R_uncoded(2*k-1) = 1; R_uncoded(2*k) = 1;
        else, R_uncoded(2*k-1) = 1; R_uncoded(2*k) = 0; end
    end
    BEP_uncoded(i) = sum(R_uncoded ~= x) / length(x);
end

figure(1);
semilogy(SNR_db, BEP_coded, 'b.--', 'LineWidth', 1.5, 'MarkerSize', 12); hold on;
semilogy(SNR_uncoded, BEP_uncoded, 'r.--', 'LineWidth', 1.5, 'MarkerSize', 12);
title('Ex 7: The bit error probability');
xlabel('SNR in dB'); ylabel('P_b');
legend('P_b with coder (Custom Viterbi)', 'P_b without coder');
grid on; hold off;

% =========================================================================
% LOCAL FUNCTIONS (No Toolboxes Required)
% =========================================================================

function coded_bits = conv_encode(meg)
    % Custom convolutional encoder (Rate 1/2, K=3, polynomials 7 and 5)
    N = length(meg);
    coded_bits = zeros(1, 2*N);
    r1 = 0; r2 = 0;
    for i = 1:N
        b = meg(i);
        out1 = mod(b + r1 + r2, 2);
        out2 = mod(b + r2, 2);
        coded_bits(2*i - 1) = out1;
        coded_bits(2*i)     = out2;
        r2 = r1;
        r1 = b;
    end
end

function y = cha2_custom(SNR_db, S, meg)
    % QPSK Demodulation + Custom Viterbi Decoding
    Es = var(S); Eb = Es / 2;
    N_0 = Eb / 10^(SNR_db/10);
    N0 = sqrt(N_0/2) * (randn(size(S)) + 1i*randn(size(S)));
    NS = S + N0;
    
    theta_m = [pi/4, 3*pi/4, 5*pi/4, 7*pi/4];
    S_m = exp(1i*theta_m);
    R = zeros(1, length(S)*2);
    
    for i = 1:length(S)
        d = abs(S_m - NS(i));
        [~, md] = min(d);
        if md == 1
            R(2*i-1) = 0; R(2*i) = 0;
        elseif md == 2
            R(2*i-1) = 0; R(2*i) = 1;
        elseif md == 3
            R(2*i-1) = 1; R(2*i) = 1;
        else
            R(2*i-1) = 1; R(2*i) = 0;
        end
    end
    
    % Viterbi Hard Decoding
    r_decoded = viterbi_decode_hard(R);
    y = sum(r_decoded ~= meg);
end

function decoded = viterbi_decode_hard(rec_bits)
    % Hard decision Viterbi Decoder for Rate 1/2, K=3, polynomials 7 and 5
    N = length(rec_bits) / 2;
    decoded = zeros(1, N);
    
    % Expected outputs for transitions: {state 0..3, input 0..1}
    expected_out = { [0 0], [1 1];
                     [1 1], [0 0];
                     [1 0], [0 1];
                     [0 1], [1 0] };
                 
    % Previous states lookup: row i = prev states that lead to state (i-1)
    prev_states = [0, 1;   % Lead to state 0 (00)
                   2, 3;   % Lead to state 1 (01)
                   0, 1;   % Lead to state 2 (10)
                   2, 3];  % Lead to state 3 (11)
               
    % Input bit that caused the transition from the corresponding prev_state
    input_for_prev = [0, 0; 
                      0, 0; 
                      1, 1; 
                      1, 1];
                  
    path_metrics = [0, Inf, Inf, Inf];
    path_memory = zeros(4, N);
    
    for i = 1:N
        y1 = rec_bits(2*i - 1);
        y2 = rec_bits(2*i);
        new_metrics = zeros(1, 4);
        
        for curr_state = 0:3
            p1 = prev_states(curr_state + 1, 1);
            in1 = input_for_prev(curr_state + 1, 1);
            out1_exp = expected_out{p1 + 1, in1 + 1};
            dist1 = (y1 ~= out1_exp(1)) + (y2 ~= out1_exp(2));
            metric1 = path_metrics(p1 + 1) + dist1;
            
            p2 = prev_states(curr_state + 1, 2);
            in2 = input_for_prev(curr_state + 1, 2);
            out2_exp = expected_out{p2 + 1, in2 + 1};
            dist2 = (y1 ~= out2_exp(1)) + (y2 ~= out2_exp(2));
            metric2 = path_metrics(p2 + 1) + dist2;
            
            if metric1 <= metric2
                new_metrics(curr_state + 1) = metric1;
                path_memory(curr_state + 1, i) = p1;
            else
                new_metrics(curr_state + 1) = metric2;
                path_memory(curr_state + 1, i) = p2;
            end
        end
        path_metrics = new_metrics;
    end
    
    % Traceback from minimum metric state
    [~, best_last_state] = min(path_metrics);
    curr_state = best_last_state - 1;
    
    for i = N:-1:1
        prev_state = path_memory(curr_state + 1, i);
        decoded(i) = floor(curr_state / 2);
        curr_state = prev_state;
    end
end