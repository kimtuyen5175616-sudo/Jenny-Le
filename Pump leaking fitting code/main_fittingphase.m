close all;
clearvars;

%% define filenames for the data to be analyzed
FileNames_data = '20260214 lp_100kHz_20Hz_pos_20mW_50mV_1_5.4X';
% load the arrays for the out-of-phase signal, in-phase signal,
[V_out_data,V_in_data,f]=GetData_out_in_f_VSUM(FileNames_data);

%% load raw data in 
theta = atan2(V_out_data, V_in_data); % rad unit

% % Fit polynomial to data
p = polyfit(f, theta, 2);

% Extract parameters
delay_2 = p(1); % 2nd order
delay_1 = p(2); % 1st order
delay_0  = p(3); % constant

% Evaluate model
y_fit = delay_0 + delay_1 * f + delay_2 * f.^2;

% Plot
figure(2)
plot(f, y_fit, 'b-', 'linewidth', 1.5); hold on
plot(f, theta, 'ko', 'linewidth', 1.5);
grid on
xlabel('f (Hz)');
ylabel('Phase (rad)');
title('Fitting Phase');
legend('Polyfit', 'Data');

% Print results
fprintf('Fitted delay_2 = %.4e\n', delay_2);
fprintf('Fitted delay_1 = %.4e\n', delay_1);
fprintf('Fitted delay_0 = %.4e\n', delay_0);
