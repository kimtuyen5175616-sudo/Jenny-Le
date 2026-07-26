close all;
clearvars;

%% define filenames for the data to be analyzed
FileNames_data = '20260214 lp_100kHz_20Hz_nag_20mW_50mV_1_5.4X';

%% ========================= fitting ==============================
% load the arrays for the out-of-phase signal, in-phase signal,
[V_out_data,V_in_data,f]=GetData_out_in_f_VSUM(FileNames_data);
theta = atan2(V_out_data, V_in_data); %rad %error"Imaginary parts of complex X and/or Y arguments ignored"

%% option3
Amplitude_corrected_3 = 6.92e-9; % 3rd order
Amplitude_corrected_2 = -4.45e-6; % 2nd order
Amplitude_corrected_1 = 6.88e-4; % 1st order
Amplitude_corrected_0 = 9.93e-1 ; % constant

delay_2 = 1.65e-11; % 2nd order
delay_1 = -1.05e-5; % 1st order
delay_0 = 5.35e-3; % const
complex_leaking = (Amplitude_corrected_0 + Amplitude_corrected_1 * sqrt(f) + Amplitude_corrected_2 * sqrt(f).^2+ Amplitude_corrected_3 * sqrt(f).^3).* (exp(1i*(delay_0 + delay_1*f + delay_2*f.^2)));
% complex_leaking=exp(1i*(delay_0 + delay_1*f + delay_2*f.^2));


Vcomplex_data=V_in_data+V_out_data.*(1i);
Vcorrected_complex=Vcomplex_data./complex_leaking;
Vcorrected_in=real(Vcorrected_complex);
Vcorrected_out=imag(Vcorrected_complex);
theta_corrected= angle(Vcorrected_complex);
V_amplitude = sqrt(Vcorrected_in.^2 + Vcorrected_out.^2);

%% plot fitting

figure(14)
subplot(2,2,1)
semilogx(f, Vcorrected_in,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca, 'XTick', [10 1e2 1e3 1e4 1e5]);
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('Corrected in-phase (V)')

subplot(2,2,2)
semilogx(f, Vcorrected_out,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca, 'XTick', [10 1e2 1e3 1e4 1e5]);
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('Corrected out-of-phase (V)')

subplot(2,2,3)
semilogx(f, V_amplitude,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca, 'XTick', [10 1e2 1e3 1e4 1e5]);
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
ax = gca;
ax.YAxis.Exponent = -3;
grid on
xlabel('f (Hz)');
ylabel('Corrected amplitude (V)')

subplot(2,2,4)
semilogx(f, theta_corrected,'ko','linewidth',1.5); hold on
box on; axis tight;
set(gca, 'XTick', [10 1e2 1e3 1e4 1e5]);
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
grid on
xlabel('f (Hz)');
ylabel('Corrected phase (rad)')
