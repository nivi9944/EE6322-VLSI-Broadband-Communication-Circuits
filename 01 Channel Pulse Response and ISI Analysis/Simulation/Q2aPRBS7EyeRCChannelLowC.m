%% EE6322 - Q2 & Q1.a Comparison (PRBS vs Worst-Case)
% Roll Number: EE23B051 -> Last 3 digits: 051
clear; clc; close all;

%% 1. System Parameters (Channel 1.a)
T = 110e-12;         % Bit period (110 ps)
dt = 0.5e-12;        % Fine time step
sps = round(T/dt);   % Samples per symbol

R_S = 50; R_L = 50; R_ch = 1;            
C_a = 1.25e-12;      % Channel 1.a

% Equivalent Circuit Calculations
R_th = (R_S + R_ch) * R_L / (R_S + R_ch + R_L);
DC_Gain = R_L / (R_S + R_ch + R_L);
tau_a = R_th * C_a;

%% 2. Generate and Transmit PRBS-7 (Q2)
N_prbs = 127;
prbs_bits = zeros(1, N_prbs);
shift_reg = ones(1, 7); 

for i = 1:N_prbs
    prbs_bits(i) = shift_reg(7);
    shift_reg = [xor(shift_reg(7), shift_reg(6)), shift_reg(1:6)];
end

tx_bits = repmat(2 * prbs_bits - 1, 1, 10);
tx_sig = repelem(tx_bits, sps);

alpha = exp(-dt/tau_a);
beta = DC_Gain * (1 - alpha);
rx_sig = filter(beta, [1, -alpha], tx_sig);

%% 3. Extract PRBS Traces and Calculate Q2 Opening
start_idx = N_prbs * sps + 1;
valid_rx = rx_sig(start_idx:end);

trace_len = 2 * sps; 
N_traces = floor((length(valid_rx) - trace_len) / sps);
eye_matrix = zeros(trace_len + 1, N_traces);

for i = 1:N_traces
    idx = (i - 1) * sps + 1;
    eye_matrix(:, i) = valid_rx(idx : idx + trace_len);
end

t_eye = (0:trace_len) * dt;
sample_idx = sps + 1; % Index corresponding to t = T (110 ps)

% Extract all voltages at the sampling instant
sampled_voltages = eye_matrix(sample_idx, :);
v_1 = sampled_voltages(sampled_voltages > 0);
v_0 = sampled_voltages(sampled_voltages < 0);

% Calculate Q2 Opening (Minimum '1' minus Maximum '0')
q2_min_1 = min(v_1);
q2_max_0 = max(v_0);
q2_eye_opening = q2_min_1 - q2_max_0;

%% 4. Calculate Q1 Worst-Case Overlay (Superposition)
bits_k = -5:1; 
seq_WC1_0 = [-1, -1, -1, -1, -1,  1, -1]; 
seq_WC1_1 = [-1, -1, -1, -1, -1,  1,  1]; 
seq_WC0_1 = [ 1,  1,  1,  1,  1, -1,  1]; 
seq_WC0_0 = [ 1,  1,  1,  1,  1, -1, -1]; 

V_WC1_0 = zeros(size(t_eye)); V_WC1_1 = zeros(size(t_eye));
V_WC0_1 = zeros(size(t_eye)); V_WC0_0 = zeros(size(t_eye));

for idx = 1:length(bits_k)
    t_sh = t_eye - bits_k(idx) * T;
    
    s1 = zeros(size(t_sh));
    s1(t_sh >= 0) = DC_Gain * (1 - exp(-t_sh(t_sh >= 0) / tau_a));
    
    t_sh_del = t_sh - T;
    s2 = zeros(size(t_sh));
    s2(t_sh_del >= 0) = DC_Gain * (1 - exp(-t_sh_del(t_sh_del >= 0) / tau_a));
    
    p_shifted = s1 - s2;
    
    V_WC1_0 = V_WC1_0 + seq_WC1_0(idx) * p_shifted;
    V_WC1_1 = V_WC1_1 + seq_WC1_1(idx) * p_shifted;
    V_WC0_1 = V_WC0_1 + seq_WC0_1(idx) * p_shifted;
    V_WC0_0 = V_WC0_0 + seq_WC0_0(idx) * p_shifted;
end

%% 5. Generate Combined Plot
figure('Name', 'Q2 vs Q1 Comparison', 'Color', 'w');

% 5a. Plot Q2 PRBS Traces (Darker Blue, Thicker)
plot(t_eye/1e-12, eye_matrix, 'Color', [0 0.2 0.6], 'LineWidth', 1.5); hold on;

% 5b. Plot Q1 Worst-Case Boundaries (Dotted, Less Thick)
p1 = plot(t_eye/1e-12, V_WC1_0, 'k:', 'LineWidth', 1.5);
plot(t_eye/1e-12, V_WC1_1, 'k:', 'LineWidth', 1.5);
p2 = plot(t_eye/1e-12, V_WC0_1, 'r:', 'LineWidth', 1.5);
plot(t_eye/1e-12, V_WC0_0, 'r:', 'LineWidth', 1.5);

% 5c. Mark the Q2 Eye Opening at t = T
plot([T/1e-12, T/1e-12], [q2_max_0, q2_min_1], 'k-', 'LineWidth', 2); % Vertical bar
plot(T/1e-12, q2_min_1, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 8); % Top arrow
plot(T/1e-12, q2_max_0, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 8); % Bottom arrow

% Print value near the arrows
text((T/1e-12) + 2, 0, sprintf(' Opening:\n %.4f V', q2_eye_opening), ...
    'Color', 'k', 'FontWeight', 'bold', 'FontSize', 11);

% Formatting
plot(xlim, [0 0], 'k-', 'LineWidth', 1); % Center line
xlim([0, 2*T/1e-12]);
ylim([-0.6, 0.6]);
xlabel('Time (ps)', 'FontWeight', 'bold'); 
ylabel('Voltage (V)', 'FontWeight', 'bold');
title('PRBS-7 Eye Diagram with Worst-Case Overlay (Channel 1.a)', 'FontWeight', 'bold');
legend([p1, p2], 'Q1 Worst-Case "1"', 'Q1 Worst-Case "0"', 'Location', 'northeast');
grid on;
set(gca, 'FontSize', 12);

% Print exact comparison to command window
fprintf('====================================================\n');
fprintf('   Q2 vs Q1 COMPARISON (CHANNEL 1.a)\n');
fprintf('====================================================\n');
fprintf('Q2 PRBS-7 Eye Opening        : %.4f V\n', q2_eye_opening);
fprintf('Q1 Worst-Case Eye Opening    : %.4f V\n', V_WC1_0(sample_idx) - V_WC0_1(sample_idx));
fprintf('====================================================\n');