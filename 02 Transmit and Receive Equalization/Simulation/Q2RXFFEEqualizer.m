%% EE6322 - 5-Tap Rx-FFE (Hardware Accurate)
% Normalization: w0 = 1
% Delay mapping accounted for causality.
clear; clc; close all;

%% ========================================================================
%  SECTION 1: SYSTEM PARAMETERS & CHANNEL PULSE RESPONSE
%  ========================================================================
T = 110e-12;         % Bit period (110 ps)
sps = 220;           % Samples per symbol
dt = T / sps;        % Fine time step (0.5 ps)

% Load S-Parameters & Extract Pulse Response
filename = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'Channel Models', 'Differential Channel S-parameters.s2p'); 
S = sparameters(filename);
S21 = squeeze(S.Parameters(2,1,:)); 
freq = S.Frequencies;

% IFFT Setup with Tapering
N_fft = 2^18; 
fs = 1 / dt;  
df = fs / N_fft;
f_pos = (0 : N_fft/2)' * df;

f_data = [0; freq];
mag_data = [abs(S21(1)); abs(S21)];
phase_data = [0; unwrap(angle(S21))];

mag_interp = interp1(f_data, mag_data, f_pos, 'linear', 0);
phase_interp = interp1(f_data, phase_data, f_pos, 'linear', 0);

f_start_taper = 15e9; f_stop_taper = 20e9;
taper = ones(size(f_pos));
taper(f_pos > f_stop_taper) = 0;
idx_taper = (f_pos > f_start_taper) & (f_pos <= f_stop_taper);
taper(idx_taper) = 0.5 * (1 + cos(pi * (f_pos(idx_taper) - f_start_taper) / (f_stop_taper - f_start_taper)));

S21_interp = mag_interp .* taper .* exp(1j * phase_interp);
H_f = zeros(N_fft, 1);
H_f(1:N_fft/2+1) = S21_interp;
H_f(N_fft/2+2:end) = conj(flipud(S21_interp(2:end-1)));

% Channel Impulse & Pulse Response
h_c = real(ifft(H_f));
single_pulse = zeros(size(h_c));
single_pulse(1:sps) = 1;
p_c = filter(h_c, 1, single_pulse) * 0.5; % 0.5 multiplier for matched Tx source
[~, max_idx] = max(abs(p_c)); 

%% ========================================================================
%  PART 1: EQUALIZER COEFFICIENT CALCULATION (ZERO-FORCING)
%  ========================================================================
N_pre = 2;
N_post = 2;
N_taps = N_pre + N_post + 1; % 5 Taps

% Build 5x5 Convolution Matrix P
P = zeros(N_taps, N_taps);
for row = 1:N_taps
    for col = 1:N_taps
        n = row - (N_pre + 1); % Forced zero time index
        k = col - (N_pre + 1); % Tap index

        idx = max_idx + (n - k) * sps;
        if idx > 0 && idx <= length(p_c)
            P(row, col) = p_c(idx);
        end
    end
end

% Target Vector D (Force main cursor to 1, rest to 0)
D = zeros(N_taps, 1); 
D(N_pre + 1) = 1; 

% Solve and Normalize for Rx-FFE (Main Tap w0 = 1)
W_raw = P \ D;
W_rx = W_raw / W_raw(N_pre + 1); 

fprintf('\n================ REPORT PART 1 =====================\n');
fprintf('   5-TAP Rx-FFE COEFFICIENTS (Normalized to w0 = 1)\n');
fprintf('====================================================\n');
for i = 1:N_taps
    fprintf('Tap w_{%2d} : %8.4f\n', i - (N_pre + 1), W_rx(i));
end
fprintf('====================================================\n');


%% ========================================================================
%  PART 2: WORST-CASE EYE DIAGRAM (1 UI)
%  ========================================================================
% Create the T-spaced FIR filter 
rx_fir_filter = zeros(1, (N_taps-1)*sps + 1);
rx_fir_filter(1:sps:end) = W_rx;

% Calculate EQUALIZED Pulse Response
p_c_eq = filter(rx_fir_filter, 1, p_c);
[h0_eq, max_idx_eq] = max(abs(p_c_eq));
t_pulse_eq = (0 : length(p_c_eq)-1)' * dt;

threshold = 0.01 * h0_eq; 
valid_k = [];
wc1_seq = [];
wc0_seq = [];

wc1_str = '...';
wc0_str = '...';

% Scan Equalized Cursors for WC Sequence
for k = 15:-1:-8
    idx_k = max_idx_eq + k * sps;
    if k == 0
        valid_k(end+1) = k;
        wc1_seq(end+1) = 1;
        wc0_seq(end+1) = -1;
        wc1_str = [wc1_str, '[1]'];
        wc0_str = [wc0_str, '[0]'];
    elseif idx_k > 0 && idx_k <= length(p_c_eq)
        tail_val = p_c_eq(idx_k);
        if abs(tail_val) >= threshold
            valid_k(end+1) = k;
            if tail_val > 0
                wc1_seq(end+1) = -1;
                wc0_seq(end+1) = 1;
                wc1_str = [wc1_str, '0'];
                wc0_str = [wc0_str, '1'];
            else
                wc1_seq(end+1) = 1;
                wc0_seq(end+1) = -1;
                wc1_str = [wc1_str, '1'];
                wc0_str = [wc0_str, '0'];
            end
        else
            wc1_str = [wc1_str, 'x'];
            wc0_str = [wc0_str, 'x'];
        end
    end
end
wc1_str = [wc1_str, '...'];
wc0_str = [wc0_str, '...'];

% Superposition for 1 UI Worst Case plot 
t_wc = 0 : dt : T;
V_WC1 = zeros(size(t_wc));
V_WC0 = zeros(size(t_wc));

for idx = 1:length(valid_k)
    k = valid_k(idx);
    p_shifted = zeros(size(t_wc));
    for j = 1:length(t_wc)
        orig_idx = max_idx_eq - sps + k*sps + j - 1;
        if orig_idx > 0 && orig_idx <= length(p_c_eq)
            p_shifted(j) = p_c_eq(orig_idx);
        end
    end
    V_WC1 = V_WC1 + wc1_seq(idx) * p_shifted;
    V_WC0 = V_WC0 + wc0_seq(idx) * p_shifted;
end

wc_eye_open = V_WC1(end) - V_WC0(end);

fprintf('\n================ REPORT PART 2 =====================\n');
fprintf('   WORST-CASE DATA (EQUALIZED)\n');
fprintf('====================================================\n');
fprintf('WC "1" Sequence : %s\n', wc1_str);
fprintf('WC "0" Sequence : %s\n', wc0_str);
fprintf('WC Eye Opening  : %.4f V (%.1f mV)\n', wc_eye_open, wc_eye_open*1000);
fprintf('====================================================\n');


%% ========================================================================
%  PART 3: PRBS-7 SEQUENCE EYE DIAGRAM
%  ========================================================================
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
tx_sig_base = kron(tx_bits, ones(1, sps));

% 1. Pass Ideal Signal Through Channel (WITH 0.5 MATCHED SCALING)
rx_sig_uneq = filter(h_c, 1, tx_sig_base) * 0.5;

% 2. Apply Rx-FFE to the Degraded Channel Output
rx_sig_eq = filter(rx_fir_filter, 1, rx_sig_uneq);

fprintf('\n================ REPORT PART 3 =====================\n');
fprintf('   PRBS-7 SIMULATION COMPLETE (See Plots)\n');
fprintf('====================================================\n');


%% ========================================================================
%  PLOT GENERATION (ALL SEPARATE WINDOWS)
%  ========================================================================

% --- PLOT 1: EQUALIZED PULSE RESPONSE WITH h_{-4} to h_{+4} ---
figure('Color', 'w', 'Position', [100 100 1100 500], 'Name', 'Equalized Pulse Response');
plot(t_pulse_eq/1e-12, p_c_eq, 'Color', [0 0.45 0.74], 'LineWidth', 2); hold on;
plot(xlim, [0 0], 'k-', 'LineWidth', 1);

k_range = -4:4;
h_vals = zeros(length(k_range), 1);
for i = 1:length(k_range)
    k = k_range(i);
    idx = max_idx_eq + k * sps;
    if idx > 0 && idx <= length(p_c_eq)
        t_ps = t_pulse_eq(idx) / 1e-12;
        val = p_c_eq(idx);
        h_vals(i) = val;

        if k == 0
            m_color = 'r'; text_color = 'r';
        elseif k < 0
            m_color = 'm'; text_color = 'm';
        else
            m_color = 'k'; text_color = [0.2 0.2 0.2];
        end

        plot([t_ps, t_ps], [0, val], '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
        plot(t_ps, val, 'o', 'MarkerSize', 8, 'MarkerFaceColor', m_color, 'MarkerEdgeColor', 'k');

        % Format near-zero ZF values nicely
        if abs(val) < 1e-10, val_disp = 0; else, val_disp = val; end
        
        label_str = sprintf('h_{%d}\n%.4f V', k, val_disp);
        y_offset = 0.02 + abs(k)*0.01; 
        if val >= 0
            text(t_ps, val + y_offset, label_str, 'FontWeight', 'bold', 'FontSize', 10, 'Color', text_color, 'HorizontalAlignment', 'center');
        else
            text(t_ps, val - y_offset, label_str, 'FontWeight', 'bold', 'FontSize', 10, 'Color', text_color, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        end
    end
end
t_center_ps = t_pulse_eq(max_idx_eq) / 1e-12;
xlim([t_center_ps - 6*T/1e-12, t_center_ps + 6*T/1e-12]);
ylim([min(min(h_vals)-0.05, -0.1), max(h_vals) + 0.15]);
xlabel('Absolute Time (ps)', 'FontWeight', 'bold'); ylabel('Voltage (V)', 'FontWeight', 'bold');
title('EQUALIZED Pulse Response (Zero-Forcing proven at \pm 1, \pm 2 UI)', 'FontWeight', 'bold');
grid on; set(gca, 'FontSize', 11);

% --- PLOT 2: 1 UI WORST-CASE EYE ---
figure('Color', 'w', 'Name', 'Worst-Case Eye (1 UI)', 'Position', [150 150 700 500]);
plot(t_wc/1e-12, V_WC1, 'b', 'LineWidth', 2); hold on;
plot(t_wc/1e-12, V_WC0, 'r', 'LineWidth', 2);
plot(xlim, [0 0], 'k-', 'LineWidth', 1);

plot([T/1e-12, T/1e-12], [V_WC0(end), V_WC1(end)], 'k|-', 'LineWidth', 2.5, 'MarkerSize', 8);
text(T/1e-12 - 3, 0, sprintf('WC Opening:\n%.1f mV', wc_eye_open*1000), 'Color', 'k', 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'FontSize', 11);

xlim([0, T/1e-12]); ylim([-max(abs([V_WC1(end), V_WC0(end)]))*1.3, max(abs([V_WC1(end), V_WC0(end)]))*1.3]);
xlabel('Time (ps)', 'FontWeight', 'bold'); ylabel('Voltage (V)', 'FontWeight', 'bold');
title('1 UI Worst-Case Eye (5-Tap Rx-FFE)', 'FontWeight', 'bold');
legend('WC "1" Trajectory', 'WC "0" Trajectory', 'Location', 'northwest');
grid on; set(gca, 'FontSize', 11);

% --- PLOT 3: PRBS EYE DIAGRAM (Channel Input - IDEAL NRZ) ---
figure('Color', 'w', 'Position', [100 200 600 450], 'Name', 'Channel Input');
plot_basic_eye(tx_sig_base, sps, N_prbs, dt, T, 'Channel Input (Ideal NRZ Signal)');

% --- PLOT 4: PRBS EYE DIAGRAM (Channel Output No Eq) ---
figure('Color', 'w', 'Position', [720 200 600 450], 'Name', 'Channel Output');
start_idx = N_prbs*sps + max_idx - sps;
plot_basic_eye(rx_sig_uneq(start_idx:end), sps, N_prbs, dt, T, 'Channel Output (No Eq)');

% --- PLOT 5: PRBS EYE DIAGRAM (Comparator Input) ---
figure('Color', 'w', 'Position', [400 400 600 450], 'Name', 'Comparator Input');
start_idx_eq = N_prbs*sps + max_idx_eq - sps;
plot_measured_eye(rx_sig_eq(start_idx_eq:end), sps, N_prbs, dt, T, 'Comparator Input (With 5-Tap Rx-FFE)');

%% --- HELPER FUNCTIONS ---
function plot_basic_eye(sig, sps, N_prbs, dt, T, title_str)
    trace_len = 2 * sps; 
    N_traces = min(floor((length(sig) - trace_len) / sps), N_prbs*5); 
    t_eye = (0:trace_len) * dt;
    eye_mat = zeros(trace_len + 1, N_traces);
    for i = 1:N_traces
        idx = (i - 1) * sps + 1;
        eye_mat(:, i) = sig(idx : idx + trace_len);
    end
    plot(t_eye/1e-12, eye_mat, 'b'); hold on;
    plot(xlim, [0 0], 'k-');
    xlim([0, 2*T/1e-12]);
    xlabel('Time (ps)', 'FontWeight', 'bold'); ylabel('Voltage (V)', 'FontWeight', 'bold');
    title(title_str, 'FontWeight', 'bold'); grid on; set(gca, 'FontSize', 10);
end

function plot_measured_eye(sig, sps, N_prbs, dt, T, title_str)
    trace_len = 2 * sps; 
    N_traces = min(floor((length(sig) - trace_len) / sps), N_prbs*5); 
    t_eye = (0:trace_len) * dt;
    eye_mat = zeros(trace_len + 1, N_traces);
    for i = 1:N_traces
        idx = (i - 1) * sps + 1;
        eye_mat(:, i) = sig(idx : idx + trace_len);
    end
    
    plot(t_eye/1e-12, eye_mat, 'Color', [0 0 0.8]); hold on;
    plot(xlim, [0 0], 'k-');
    
    center_idx = sps + 1;
    v_center = eye_mat(center_idx, :);
    v1_min = min(v_center(v_center > 0));
    v0_max = max(v_center(v_center < 0));
    vert_open = v1_min - v0_max;
    
    left_crossings = []; right_crossings = [];
    for i = 1:N_traces
        tr = eye_mat(:, i);
        L_idx = find(tr(1:sps) .* tr(2:sps+1) <= 0, 1, 'last');
        if ~isempty(L_idx)
            t_cross = t_eye(L_idx) - tr(L_idx)*(t_eye(L_idx+1)-t_eye(L_idx))/(tr(L_idx+1)-tr(L_idx));
            left_crossings(end+1) = t_cross;
        end
        R_idx = find(tr(sps+1:end-1) .* tr(sps+2:end) <= 0, 1, 'first') + sps;
        if ~isempty(R_idx)
            t_cross = t_eye(R_idx) - tr(R_idx)*(t_eye(R_idx+1)-t_eye(R_idx))/(tr(R_idx+1)-tr(R_idx));
            right_crossings(end+1) = t_cross;
        end
    end
    t_left = max(left_crossings); t_right = min(right_crossings);
    horz_open_UI = (t_right - t_left) / T;
    
    plot([T/1e-12, T/1e-12], [v0_max, v1_min], 'r|-', 'LineWidth', 2.5, 'MarkerSize', 8);
    text(T/1e-12 + 5, 0, sprintf('Vert: %.1f mV', vert_open*1000), 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 11);
    
    y_horz = 0.03 * max(abs(eye_mat(:))); 
    plot([t_left/1e-12, t_right/1e-12], [y_horz, y_horz], 'r|-', 'LineWidth', 2.5, 'MarkerSize', 8);
    text(T/1e-12, y_horz + 0.05*max(abs(eye_mat(:))), sprintf('Horz: %.3f UI', horz_open_UI), 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 11, 'HorizontalAlignment', 'center');
    
    xlim([0, 2*T/1e-12]); ymax = max(abs(eye_mat(:))) * 1.1; ylim([-ymax, ymax]);
    xlabel('Time (ps)', 'FontWeight', 'bold'); ylabel('Voltage (V)', 'FontWeight', 'bold');
    title(title_str, 'FontWeight', 'bold'); grid on; set(gca, 'FontSize', 10);
end