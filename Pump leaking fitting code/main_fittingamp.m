close all;
clearvars;

%% define filenames for the data to be analyzed
FileNames_data = '20260214 lp_100kHz_20Hz_nag_20mW_50mV_1_5.4X';
% load the arrays for the out-of-phase signal, in-phase signal,
[V_out_data,V_in_data,f]=GetData_out_in_f_VSUM(FileNames_data);

%% load raw data in 
V_amplitude = sqrt(V_in_data.^2+V_out_data.^2);
V_amplitude_normalized = V_amplitude/0.0378; %normalized amplitude with amplitude at 10Hz to make it 1


% Fit polynomial to data
p = polyfit(sqrt(f), V_amplitude_normalized, 3);

Amplitude_corrected_3 = p(1); % 2nd order
Amplitude_corrected_2 = p(2); % 2nd order
Amplitude_corrected_1 = p(3); % 1st order
Amplitude_corrected_0 = p(4); % constant

y_fit = Amplitude_corrected_0 + Amplitude_corrected_1 * sqrt(f) + Amplitude_corrected_2 * sqrt(f).^2+ Amplitude_corrected_3 * sqrt(f).^3;

% Plot
figure(2)
plot(sqrt(f), y_fit, 'b-', 'linewidth', 1.5); hold on
plot(sqrt(f), V_amplitude_normalized, 'ko', 'linewidth', 1.5);
grid on
xlabel('sqrt(f) (Hz)');
ylabel('Amplitude corrected (V)');
title('Fitting Amp');
legend('Polyfit', 'Data');

% Print results
fprintf('Fitted Amplitude_3 = %.4e\n', Amplitude_corrected_3);
fprintf('Fitted Amplitude_2 = %.4e\n', Amplitude_corrected_2);
fprintf('Fitted Amplitude_1 = %.4e\n', Amplitude_corrected_1);
fprintf('Fitted Amplitude_0 = %.4e\n', Amplitude_corrected_0);
