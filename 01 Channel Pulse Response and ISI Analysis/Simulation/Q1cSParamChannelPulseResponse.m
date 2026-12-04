%% EE6322 - Q1.c (Absolute Time, Stem Markers, IFFT)
% Roll Number: EE23B051 -> Last 3 digits: 051
clear; clc; close all;

%% 1. System Parameters
T = 110e-12;         % Bit period (110 ps)
dt = 0.5e-12;        % Fine time step (0.5 ps)
sps = round(T/dt);

%% 2. Load and Process the .s2p File
filename = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Channel Models', 'Differential Channel S-parameters.s2p'); 
S = sparameters(filename);
freq = S.Frequencies;
S21 = squeeze(S.Parameters(2,1,:)); 

%% 3. IFFT Conversion to Time Domain
% Setup high-resolution frequency grid to prevent aliasing
N_fft = 2^18; 
fs = 1 / dt;
df = fs / N_fft;
f_pos = (0 : N_fft/2)' * df;

% Extract magnitude and phase, extrapolate to DC
f_data = [0; freq];
mag_data = [abs(S21(1)); abs(S21)];
phase_data = [0; unwrap(angle(S21))];

% Interpolate onto the new frequency grid
mag_interp = interp1(f_data, mag_data, f_pos, 'linear', 0);
phase_interp = interp1(f_data, phase_data, f_pos, 'linear', 0);

% Apply a smooth Tukey window to prevent Gibbs ringing from the 20GHz cutoff
f_start_taper = 15e9;
f_stop_taper = 20e9;
taper = ones(size(f_pos));
taper(f_pos > f_stop_taper) = 0;
idx_taper = (f_pos > f_start_taper) & (f_pos <= f_stop_taper);
taper(idx_taper) = 0.5 * (1 + cos(pi * (f_pos(idx_taper) - f_start_taper) / (f_stop_taper - f_start_taper)));

mag_interp = mag_interp .* taper;
S21_interp = mag_interp .* exp(1j * phase_interp);

% Create double-sided spectrum for IFFT
H_f = zeros(N_fft, 1);
H_f(1:N_fft/2+1) = S21_interp;
H_f(N_fft/2+2:end) = conj(flipud(S21_interp(2:end-1)));

%% 4. Calculate Pulse Response
t_pulse = (0 : N_fft-1)' * dt;

% Generate ideal 1V input pulse
input_pulse = double((t_pulse >= 0) & (t_pulse <= T));

% Convolve input pulse with channel via FFT/IFFT
P_f = fft(input_pulse) .* H_f;
p_c = real(ifft(P_f)) * 0.5; % Multiply by 0.5 for matched 50-ohm source

%% 5. Identify Cursors and Calculate Worst-Case Sequences
[h0, max_idx] = max(p_c);
t_sample = t_pulse(max_idx);
threshold = 0.01 * h0; 

ISI_sum = 0;
valid_k = [];
wc1_seq_arr = [];
wc0_seq_arr = [];

% Scan from 15 UI Past down to -15 UI Future
for k = 15:-1:-15
    idx_k = max_idx + k * sps;
    
    if k == 0
        valid_k(end+1) = k;
        wc1_seq_arr(end+1) = 1;
        wc0_seq_arr(end+1) = -1;
        
    elseif idx_k > 0 && idx_k <= length(p_c)
        tail_val = p_c(idx_k);
        
        if abs(tail_val) >= threshold
            valid_k(end+1) = k;
            ISI_sum = ISI_sum + abs(tail_val);
            
            if tail_val > 0
                wc1_seq_arr(end+1) = -1;
                wc0_seq_arr(end+1) = 1;
            else
                wc1_seq_arr(end+1) = 1;
                wc0_seq_arr(end+1) = -1;
            end
        end
    end
end

WC_1 = h0 - ISI_sum;    
WC_0 = -h0 + ISI_sum;   
wc_eye = WC_1 - WC_0;

%% 6. Generate Plot 1: Absolute Time Pulse Response (Window 1)
figure(1);

% Plot reference 0V baseline
plot([0, 15000], [0 0], 'k-', 'LineWidth', 0.5); hold on;

% Plot Input Pulse and Received Pulse
plot(t_pulse/1e-12, input_pulse, 'k--', 'LineWidth', 1.5); 
plot(t_pulse/1e-12, p_c, 'Color', [0 0.5 0], 'LineWidth', 2); 

% Plot Main Cursor Stem and Marker
t_samp_ps = t_sample/1e-12;
plot([t_samp_ps, t_samp_ps], [0, h0], 'r-', 'LineWidth', 1.5); % Stem to x-axis
plot(t_samp_ps, h0, 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
text(t_samp_ps, h0 + 0.05, ' Main Cursor', 'Color', 'r', 'FontWeight', 'bold');

% Plot ISI Cursor Stems and Markers
for i = 1:length(valid_k)
    k = valid_k(i);
    if k ~= 0
        idx_k = max_idx + k * sps;
        t_k = t_pulse(idx_k)/1e-12;
        p_k = p_c(idx_k);
        
        % Draw stem line to x-axis
        plot([t_k, t_k], [0, p_k], 'k-', 'LineWidth', 1);
        % Draw marker
        plot(t_k, p_k, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
    end
end

% Set axes to view both the 1V input at t=0 and the 0.2V output at t=12.35ns
xlim([-500, t_samp_ps + 20*T/1e-12]);
ylim([-0.1, 1.1]); 
xlabel('Absolute Time (ps)'); 
ylabel('Voltage (V)');
title('1.c Input Pulse vs. Received Pulse Response (Flight Time visible)');
legend('0V Baseline', '1V Input Pulse', 'Received Pulse', 'Location', 'northeast');
grid on;

%% 7. Generate Plot 2: Worst-Case Eye Diagram 1 UI (Window 2)
figure(2);
t_eye = 0 : dt : T;

% Add branches for the next bit (k = -1) to draw the right side of the eye
valid_k = [valid_k, -1];
wc1_pathA = [wc1_seq_arr, 1];
wc1_pathB = [wc1_seq_arr, -1];
wc0_pathA = [wc0_seq_arr, 1];
wc0_pathB = [wc0_seq_arr, -1];

V_WC1_A = zeros(size(t_eye)); V_WC1_B = zeros(size(t_eye));
V_WC0_A = zeros(size(t_eye)); V_WC0_B = zeros(size(t_eye));

% Superposition loop
for idx = 1:length(valid_k)
    k = valid_k(idx);
    
    p_shifted = zeros(size(t_eye));
    for j = 1:length(t_eye)
        orig_idx = max_idx - sps + k*sps + j - 1;
        if orig_idx > 0 && orig_idx <= length(p_c)
            p_shifted(j) = p_c(orig_idx);
        end
    end
    
    V_WC1_A = V_WC1_A + wc1_pathA(idx) * p_shifted;
    V_WC1_B = V_WC1_B + wc1_pathB(idx) * p_shifted;
    V_WC0_A = V_WC0_A + wc0_pathA(idx) * p_shifted;
    V_WC0_B = V_WC0_B + wc0_pathB(idx) * p_shifted;
end

plot(t_eye/1e-12, V_WC1_A, 'b', 'LineWidth', 2); hold on;
plot(t_eye/1e-12, V_WC1_B, 'b', 'LineWidth', 2);
plot(t_eye/1e-12, V_WC0_A, 'r', 'LineWidth', 2);
plot(t_eye/1e-12, V_WC0_B, 'r', 'LineWidth', 2);

plot(xlim, [0 0], 'k-', 'LineWidth', 1);
plot([T/1e-12, T/1e-12], [-0.07, 0.07], '--k', 'LineWidth', 1.5);

% Mark sampling spots
sample_idx = length(t_eye);
plot(T/1e-12, V_WC1_A(sample_idx), 'ko', 'MarkerFaceColor', 'b', 'MarkerSize', 8);
plot(T/1e-12, V_WC0_A(sample_idx), 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 8);

xlim([0, T/1e-12]);
ylim([-0.07, 0.07]); 
xlabel('Time (ps)'); 
ylabel('Voltage (V)');
title(sprintf('1.c Worst-Case Eye Diagram (Opening: %.4f V)', wc_eye));
legend('WC "1"', '', 'WC "0"', '', 'Location', 'northwest');
grid on;