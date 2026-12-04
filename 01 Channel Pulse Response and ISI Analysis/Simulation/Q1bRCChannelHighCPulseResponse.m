%% EE6322 - Q1.b (Channel 1.b: 12.5 pF)
% Roll Number: EE23B051 -> Last 3 digits: 051
clear; clc; close all;

%% 1. System Parameters
T = 110e-12;         % Bit period (110 ps)
R_S = 50;            % Source resistance (Ohms)
R_L = 50;            % Load resistance (Ohms)
R_ch = 1;            % Channel series resistance (Ohms)
C_b = 12.5e-12;      % Channel 1.b Capacitance: 12.5 pF

%% 2. Equivalent Circuit Calculations
R_th = (R_S + R_ch) * R_L / (R_S + R_ch + R_L);
DC_Gain = R_L / (R_S + R_ch + R_L);
tau_b = R_th * C_b;

%% 3. Manual Pulse Response Array Calculation
dt = 0.1e-12;        
% Extended the time vector to 20*T to capture the slow discharge
t_pulse = -T : dt : 20*T;       

% Calculate step response
step_resp = zeros(size(t_pulse));
step_resp(t_pulse >= 0) = DC_Gain * (1 - exp(-t_pulse(t_pulse >= 0) / tau_b));

% Calculate delayed step response
t_del = t_pulse - T;
step_del = zeros(size(t_pulse));
step_del(t_del >= 0) = DC_Gain * (1 - exp(-t_del(t_del >= 0) / tau_b));

% Final 1V normalized pulse response
p_b = step_resp - step_del;
input_pulse = double((t_pulse >= 0) & (t_pulse <= T));

% Anonymous function for exact sampling in the loop
V_step = @(t, tau) DC_Gain * (1 - exp(-t./tau)) .* (t >= 0);
P_resp = @(t, tau) V_step(t, tau) - V_step(t - T, tau);

%% 4. Worst-Case Sequence Calculation (Scanning Pre & Post Cursors)
h0 = P_resp(T, tau_b); 
threshold = 0.01 * h0; % 1/100th threshold rule

ISI_sum = 0;
valid_k = [];
wc1_seq_arr = [];
wc0_seq_arr = [];
wc1_str = '...';
wc0_str = '...';

% Scan from 20 UI (past/post-cursors) down to -5 UI (future/pre-cursors)
for k = 20:-1:-5
    % Evaluate the pulse response at t = T + k*T
    tail_val = P_resp(T + k*T, tau_b);
    
    if k == 0
        % Current Bit
        valid_k(end+1) = k;
        wc1_seq_arr(end+1) = 1;
        wc0_seq_arr(end+1) = -1;
        wc1_str = [wc1_str, '[1]'];
        wc0_str = [wc0_str, '[0]'];
        
    elseif abs(tail_val) >= threshold
        valid_k(end+1) = k;
        ISI_sum = ISI_sum + abs(tail_val);
        
        % If tail is positive, a '0' (-1V) pulls it down.
        if tail_val > 0
            wc1_seq_arr(end+1) = -1;
            wc0_seq_arr(end+1) = 1;
            wc1_str = [wc1_str, '0'];
            wc0_str = [wc0_str, '1'];
        else
            wc1_seq_arr(end+1) = 1;
            wc0_seq_arr(end+1) = -1;
            wc1_str = [wc1_str, '1'];
            wc0_str = [wc0_str, '0'];
        end
    else
        % Below 1% threshold
        wc1_str = [wc1_str, 'x'];
        wc0_str = [wc0_str, 'x'];
    end
end
wc1_str = [wc1_str, '...'];
wc0_str = [wc0_str, '...'];

% Calculate Worst-Case Voltages (Bipolar signaling: +/- 1V)
WC_1 = h0 - ISI_sum;    
WC_0 = -h0 + ISI_sum;   
wc_eye = WC_1 - WC_0;

% Print Results
fprintf('====================================================\n');
fprintf('   Q1.b RESULTS: PRE/POST CURSOR SCAN\n');
fprintf('====================================================\n');
fprintf('Main Cursor (h0)               : %.4f V\n', h0);
fprintf('Total ISI Sum                  : %.4f V\n', ISI_sum);
fprintf('Worst-Case ''1'' Sequence        : %s\n', wc1_str);
fprintf('Worst-Case ''0'' Sequence        : %s\n', wc0_str);
fprintf('Worst-Case ''1'' Voltage         : %.4f V\n', WC_1);
fprintf('Worst-Case ''0'' Voltage         : %.4f V\n', WC_0);
fprintf('Worst-Case Eye Opening         : %.4f V\n\n', wc_eye);

%% 5. Generate Plot 1: Pulse Response (Window 1)
figure(1);
plot(t_pulse/1e-12, input_pulse, 'k--', 'LineWidth', 1.5); hold on;
plot(t_pulse/1e-12, p_b, 'r', 'LineWidth', 2); 

yl = [-0.1, 0.6];
plot([T/1e-12, T/1e-12], yl, '--k', 'LineWidth', 1.5);
text(T/1e-12, yl(1) + 0.05*(yl(2)-yl(1)), ' Sampling Instant', 'Color', 'k');

xlim([-110, 20*T/1e-12]); % Zoomed out to see the long tail
ylim(yl);
xlabel('Time (ps)'); 
ylabel('Voltage (V)');
title('Input Pulse & Channel 1.b Response (C = 12.5 pF)');
legend('1V Input', 'Pulse Response');
grid on;

%% 6. Generate Plot 2: Worst-Case Eye Diagram (1 UI Window)
% Plot strictly over 1 Time Period (0 to T)
t_eye = 0 : dt : T;

V_WC1 = zeros(size(t_eye));
V_WC0 = zeros(size(t_eye));

% Superposition loop
for idx = 1:length(valid_k)
    k = valid_k(idx);
    time_shift = k * T;
    t_sh = t_eye - time_shift;
    
    s1 = zeros(size(t_sh));
    s1(t_sh >= 0) = DC_Gain * (1 - exp(-t_sh(t_sh >= 0) / tau_b));
    
    t_sh_del = t_sh - T;
    s2 = zeros(size(t_sh));
    s2(t_sh_del >= 0) = DC_Gain * (1 - exp(-t_sh_del(t_sh_del >= 0) / tau_b));
    
    p_shifted = s1 - s2;
    
    V_WC1 = V_WC1 + wc1_seq_arr(idx) * p_shifted;
    V_WC0 = V_WC0 + wc0_seq_arr(idx) * p_shifted;
end

figure(2);
plot(t_eye/1e-12, V_WC1, 'b', 'LineWidth', 2); hold on;
plot(t_eye/1e-12, V_WC0, 'r', 'LineWidth', 2);

% Plot reference zero-line
plot(xlim, [0 0], 'k-', 'LineWidth', 1);

% Mark sampling spots at t = T (Right edge of the 1 UI plot)
sample_idx = length(t_eye);
plot(T/1e-12, V_WC1(sample_idx), 'ko', 'MarkerFaceColor', 'b', 'MarkerSize', 8);
plot(T/1e-12, V_WC0(sample_idx), 'ko', 'MarkerFaceColor', 'r', 'MarkerSize', 8);

xlim([0, T/1e-12]);
ylim([-0.6, 0.6]);
xlabel('Time (ps)'); 
ylabel('Voltage (V)');
title(sprintf('Worst-Case Eye Diagram (1 UI) - Opening: %.4f V', wc_eye));
legend('WC "1" Trajectory', 'WC "0" Trajectory', 'Location', 'northwest');
grid on;