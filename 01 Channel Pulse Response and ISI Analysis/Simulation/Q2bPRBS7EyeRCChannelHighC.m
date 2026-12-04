%% EE6322 - Impulse Convolution Method (Friend's Architecture)
clear; clc; close all;

%% 1. System Parameters (Channel 1.b)
T = 110e-12;         % Bit period (110 ps)
sps = 220;           % Samples per symbol
dt = T / sps;        % Fine time step (0.5 ps)

R_S = 50; R_L = 50; R_ch = 1;            
C_b = 12.5e-12;      % 12.5 pF

R_th = (R_S + R_ch) * R_L / (R_S + R_ch + R_L);
DC_Gain = R_L / (R_S + R_ch + R_L);
tau_b = R_th * C_b;

%% 2. Generate PRBS-7
N_prbs = 127;
prbs_bits = zeros(1, N_prbs);
shift_reg = ones(1,7);
for i = 1:N_prbs
    prbs_bits(i) = shift_reg(7);
    shift_reg = [xor(shift_reg(7),shift_reg(6)), shift_reg(1:6)];
end

N_repeats = 15;
tx_bits = repmat(2*prbs_bits - 1, 1, N_repeats);
total_bits = length(tx_bits);

%% 3. Friend's Architecture: Impulse Train Convolution
% Create an impulse train (zeros everywhere except the start of a bit)
upsampled = zeros(1, total_bits * sps);
upsampled(1:sps:end) = tx_bits;

% Generate the Pulse Response Kernel (p_t = step(t) - step(t-T))
% We expand the span to 20 UI to capture the heavy 12.5 pF tail
span_ui_pos = 20; 
t_kernel = (0 : (span_ui_pos * sps - 1)) * dt;

step_1 = DC_Gain * (1 - exp(-t_kernel/tau_b));
step_2 = DC_Gain * (1 - exp(-(t_kernel-T)/tau_b)) .* (t_kernel >= T);
p_kernel = step_1 - step_2;

% Convolve impulse train with the pulse kernel
rx_sig = conv(upsampled, p_kernel, 'full');

% Trim the convolution tail to match the original timeframe
rx_sig = rx_sig(1 : length(upsampled));

%% 4. Extract Eye Traces and Calculate Eye Opening
% Discard the first PRBS cycle (transients)
start_bit_idx = N_prbs + 1;
valid_tx_bits = tx_bits(start_bit_idx:end); % Track the bits for classification

start_idx = (start_bit_idx - 1) * sps + 1;
valid_rx = rx_sig(start_idx:end);

trace_len = 2 * sps;
N_traces = floor((length(valid_rx) - trace_len) / sps);
N_traces = min(N_traces, length(valid_tx_bits) - 2); % Safe boundary check

eye_matrix = zeros(trace_len + 1, N_traces);
for i = 1:N_traces
    idx = (i-1)*sps + 1;
    eye_matrix(:,i) = valid_rx(idx:idx+trace_len);
end

t_eye = (0:trace_len) * dt;

% --- NEW: Extracting the sampled voltages at t = T ---
sample_idx = sps + 1; 

v_1 = []; v_0 = [];
for i = 1:N_traces
    samp_val = eye_matrix(sample_idx, i);
    % Evaluate against the NEXT bit in the sequence because t=T is the center of the 2UI window
    if valid_tx_bits(i+1) == 1
        v_1(end+1) = samp_val;
    else
        v_0(end+1) = samp_val;
    end
end

min_1 = min(v_1);
max_0 = max(v_0);
eye_opening = min_1 - max_0;

%% 5. Plot
figure('Name', 'Impulse Convolution Eye Diagram', 'Color', 'w');
plot(t_eye/1e-12, eye_matrix, 'Color', [0 0.2 0.6], 'LineWidth', 1.0); hold on;

% --- NEW: Draw Measurement Markers ---
plot([T/1e-12, T/1e-12], [max_0, min_1], 'k-', 'LineWidth', 2); % Vertical measurement bar
plot(T/1e-12, min_1, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 8); % Top arrow
plot(T/1e-12, max_0, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 8); % Bottom arrow

% Print value vertically centered near the arrows
text((T/1e-12) + 2, mean([min_1, max_0]), sprintf(' Eye Opening:\n %.4f V', eye_opening), ...
    'Color', 'k', 'FontWeight', 'bold', 'FontSize', 11);

% Formatting
plot(xlim, [0 0], 'k-', 'LineWidth', 1);
xlim([0, 2*T/1e-12]);
ylim([-0.6, 0.6]);
xlabel('Time (ps)', 'FontWeight', 'bold'); 
ylabel('Voltage (V)', 'FontWeight', 'bold');
title('PRBS-7 Eye Diagram (Impulse Convolution Method)', 'FontWeight', 'bold');
grid on;
set(gca, 'FontSize', 12);

% Print exact value to command window
fprintf('====================================================\n');
fprintf('   IMPULSE CONVOLUTION MEASUREMENT (CHANNEL 1.b)\n');
fprintf('====================================================\n');
fprintf('Calculated Eye Opening : %.4f V\n', eye_opening);
fprintf('====================================================\n');