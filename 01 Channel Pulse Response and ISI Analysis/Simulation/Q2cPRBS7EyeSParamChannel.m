%% EE6322 - Channel 1.c (S-Parameters) - ROBUST LTI CONVOLUTION
clear; clc; close all;

%% 1. System Parameters
T = 110e-12;         % Bit period (110 ps)
sps = 220;           % Samples per symbol
dt = T / sps;        % Fine time step (0.5 ps)

%% 2. Load and Process the S-Parameter File
filename = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Channel Models', 'Differential Channel S-parameters.s2p'); 
try
    S = sparameters(filename);
catch
    error('Could not load %s. Ensure the file is in your current MATLAB directory.', filename);
end
freq = S.Frequencies;

% Robustly extract insertion loss. 
% Includes a fallback just in case the file loaded as a 4-port matrix.
if size(S.Parameters, 1) == 4
    S21 = squeeze(0.5 * (S.Parameters(2,1,:) - S.Parameters(2,3,:) - S.Parameters(4,1,:) + S.Parameters(4,3,:)));
else
    S21 = squeeze(S.Parameters(2,1,:)); 
end

% High-resolution frequency grid for IFFT to prevent aliasing
N_fft = 2^18; 
fs = 1 / dt;  
df = fs / N_fft;
f_pos = (0 : N_fft/2)' * df;

% Extrapolate to DC
f_data = [0; freq];
mag_data = [abs(S21(1)); abs(S21)];
phase_data = [0; unwrap(angle(S21))];

% Interpolate onto the linear IFFT grid
mag_interp = interp1(f_data, mag_data, f_pos, 'linear', 0);
phase_interp = interp1(f_data, phase_data, f_pos, 'linear', 0);

% Smooth cosine taper to prevent time-domain ringing
f_start_taper = 15e9;
f_stop_taper = 20e9;
taper = ones(size(f_pos));
taper(f_pos > f_stop_taper) = 0;
idx_taper = (f_pos > f_start_taper) & (f_pos <= f_stop_taper);
taper(idx_taper) = 0.5 * (1 + cos(pi * (f_pos(idx_taper) - f_start_taper) / (f_stop_taper - f_start_taper)));

S21_interp = mag_interp .* taper .* exp(1j * phase_interp);

% Construct full double-sided spectrum
H_f = zeros(N_fft, 1);
H_f(1:N_fft/2+1) = S21_interp;
H_f(N_fft/2+2:end) = conj(flipud(S21_interp(2:end-1)));

%% 3. Generate the Channel Impulse Response
% By not truncating, we guarantee we catch the signal regardless of massive propagation delays
h_c = real(ifft(H_f));

% Find physical time-of-flight delay using a single pulse
single_pulse = zeros(size(h_c));
single_pulse(1:sps) = 1;
p_c = filter(h_c, 1, single_pulse);
[~, max_idx] = max(abs(p_c)); 

%% 4. Generate Continuous NRZ PRBS-7 Waveform
N_prbs = 127;
prbs_bits = zeros(1, N_prbs);
shift_reg = ones(1, 7); 

for i = 1:N_prbs
    prbs_bits(i) = shift_reg(7);
    shift_reg = [xor(shift_reg(7), shift_reg(6)), shift_reg(1:6)];
end

N_repeats = 15; 
tx_bits_single = 2 * prbs_bits - 1;
tx_bits = repmat(tx_bits_single, 1, N_repeats);

% Upsample to continuous NRZ waveform
tx_sig = kron(tx_bits, ones(1, sps));

%% 5. Filter the Waveform Through the Channel
rx_sig = filter(h_c, 1, tx_sig);

%% 6. Extract Eye Traces and Calculate Eye Opening
start_bit_idx = N_prbs + 1;
valid_tx_bits = tx_bits(start_bit_idx:end);

% Phase Alignment: Center the trace extraction around the physical peak index
start_sig_idx = (start_bit_idx - 1) * sps + max_idx - sps;

% Safety pad in case the extraction window exceeds the array size
required_len = length(valid_tx_bits) * sps;
if (start_sig_idx + required_len - 1) > length(rx_sig)
    rx_sig = [rx_sig, zeros(1, (start_sig_idx + required_len) - length(rx_sig))];
end

valid_rx = rx_sig(start_sig_idx : end);

trace_len = 2 * sps; 
N_traces = floor((length(valid_rx) - trace_len) / sps);
N_traces = min(N_traces, length(valid_tx_bits) - 2);

eye_matrix = zeros(trace_len + 1, N_traces);
for i = 1:N_traces
    idx = (i - 1) * sps + 1;
    eye_matrix(:, i) = valid_rx(idx : idx + trace_len);
end

t_eye = (0:trace_len) * dt;
sample_idx = sps + 1; % Aligned directly to the peak at t = 110 ps

v_1 = []; v_0 = [];
for i = 1:N_traces
    samp_val = eye_matrix(sample_idx, i);
    % Center sample correctly corresponds to bit 'i' due to custom phase alignment
    if valid_tx_bits(i) == 1
        v_1(end+1) = samp_val;
    else
        v_0(end+1) = samp_val;
    end
end

min_1 = min(v_1);
max_0 = max(v_0);

if isempty(min_1) || isempty(max_0)
    eye_opening = 0;
else
    eye_opening = min_1 - max_0;
end

%% 7. Plot the Eye Diagram
figure('Name', 'Robust LTI Eye Diagram (Channel 1.c)', 'Color', 'w');

% Plot PRBS Traces smoothly
plot(t_eye/1e-12, eye_matrix, 'Color', [0 0.2 0.6], 'LineWidth', 1.0); hold on;

% Draw Measurement Markers Safely
if ~isempty(min_1) && ~isempty(max_0)
    plot([T/1e-12, T/1e-12], [max_0, min_1], 'k-', 'LineWidth', 2); 
    plot(T/1e-12, min_1, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 8); 
    plot(T/1e-12, max_0, 'k^', 'MarkerFaceColor', 'k', 'MarkerSize', 8); 

    text((T/1e-12) + 2, mean([min_1, max_0]), sprintf(' Eye Opening:\n %.4f V', eye_opening), ...
        'Color', 'k', 'FontWeight', 'bold', 'FontSize', 11);
end

% Formatting & Dynamic Y-Lim 
plot(xlim, [0 0], 'k-', 'LineWidth', 1);
xlim([0, 2*T/1e-12]);

% Adjust Y-limits dynamically so it never looks flat again
ymax = max(abs(eye_matrix(:))) * 1.2;
if ymax < 0.1, ymax = 0.5; end 
ylim([-ymax, ymax]);

xlabel('Time (ps)', 'FontWeight', 'bold'); 
ylabel('Voltage (V)', 'FontWeight', 'bold');
title('PRBS-7 Eye Diagram (Channel 1.c: S-Parameters)', 'FontWeight', 'bold');
grid on;
set(gca, 'FontSize', 12);

% Print exactly what the code computed to the command window
fprintf('====================================================\n');
fprintf('   ROBUST LTI CONVOLUTION (CHANNEL 1.c)\n');
fprintf('====================================================\n');
fprintf('Calculated Peak Delay Index  : %d (%.2f ns)\n', max_idx, max_idx*dt*1e9);
fprintf('Calculated Eye Opening       : %.4f V\n', eye_opening);
fprintf('====================================================\n');