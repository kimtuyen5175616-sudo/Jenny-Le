close all;
clearvars;

%% define filenames for the data to be analyzed
FileNames_data = '20260214 lp_100kHz_20Hz_nag_20mW_50mV_1_5.4X';

%% ========================= fitting ==============================
% load the arrays for the out-of-phase signal, in-phase signal,
[V_out_data,V_in_data,f]=GetData_out_in_f_VSUM(FileNames_data);

V_amplitude = abs(V_in_data + 1i*V_out_data);
theta = atan2(V_out_data, V_in_data); % rad unit

%% plot fitting
figure(14)
subplot(2,2,1)
semilogx(f, V_in_data,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('In-phase (V)')

subplot(2,2,2)
semilogx(f, V_out_data,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('Out-of-phase (V)')

subplot(2,2,3)
semilogx(f, V_amplitude,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('Amplitude (V)')

subplot(2,2,4)
semilogx(f, theta,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
grid on
xlabel('f (Hz)');
ylabel('Phase (rad)')
