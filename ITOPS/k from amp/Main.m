% main code for data analysis for amplitude based I-TOPS updated by Jinchi on Nov 12, 2024
% sample: bulk transparent medium/ metal coating/ material to measure
% model: only consider dn/dT signal in the transparent medium
% signal and fitted properties:
% amplitude --> thermal conductivity or thermal boundary conductance

close all;
clearvars;

%  ============================== data ====================================
V_in=3.295679E-4;
V_out=-2.848647E-4;
f=3.070290E+2;                    % modulation frequency (Hz)
V_SUM=9.122016E-2*4;               % SUM signal of the detector (V) *4 for new detector
V_amp_data = sqrt(V_in.^2 + V_out.^2); % amplitude (R) of the lock-in signal (V)                    
F_eff = 1;            % calibration factor (determined using the code "Main_calibration")

% ======================= sample parameters ===============================
% down parameters: metal coating/ interface/ bulk material to measure
% Ni foil
lambda_down=[91 91 91];        
eta_down=[1,1,1];                    
C_down=[3.95 3.95 3.95]*1e6;
h_down=[70 1 250]*1e-9;

% up parameter: PDMS
lambda_up=0.23;     % thermal conductivity (W/m-K) in surface normal direction; 
eta_up=1.0;         % anisotropy of thermal conductivity, eta=kx/ky  kx is in-plane; ky is surface normal direction
C_up=1.7*1e6;       % specific heat (J/m^3-K) of liquid. 
n = 1.4;            % approximate liquid refractive index. 
dndT=-3.86e-4;    % dn/dT (K-1) of liquid. 
h_up=0.8e-3;        % thickness (m) of sample; set to large value

% ======================== experimental parameters ========================
%>>
% lens
obj=5;                   % e.g., 5 for 5x lens; 10 for 10x lens
lens_transmittance = 0.75; % transmittance of lens for pump laser, 0.94 for 1x, 0.86 for 2x, 0.92 for both 5x for TOPS 2.0
focal_length = 5/obj*40e-3; % focal length of the objective lens

% laser spot size and beam offset
r_rms=5/obj*12.8e-6;     % root-mean-square focused pump and probe beam 1/e^2 radius (m)
xoffset=5/obj*13.5e-6;   % Beam offset (m); pump beam moved downwards by setting 13um move of the gimbal mount
C_probe = 0.65;                         % calibrated using CaF_2; depends on the ratio of xoffset and w_rms (was 1.07)
w_1_d = 0.9e-3;                        % probe beam 1/e^2 radius at the detector

% set laser power
incident_pump=3e-3;        % average power of digital power (square wave) pump before lens (W)
incident_probe=1.5e-3;    % laser power of cw probe  before lens(W)

% absorbance laser power
% Index of refraction of metal coating at the wavelength of the pump laser
% n_metal=2.63; % for NbV at lamda 780nm
% k_metal=3.59;
% sample_reflectance=abs(n_metal-n+(1i)*k_metal)^2/abs(n_metal+n+(1i)*k_metal)^2; % reflectance of the sample surface
% sample_absorbance=1-sample_reflectance;  % absorbance of sample surface
sample_absorbance=0.31;

air_to_transparent_material_transmittance = 0.97; % set to: ~0.96 for liquid in silica cuvette and air/silica interface
% Amplitude of the primary cosine component of the absorbed pump laser
A_pump=incident_pump*lens_transmittance*air_to_transparent_material_transmittance*sample_absorbance*(4.0/pi);
% total DC component of the absorbed pump and probe laser
A_dc=(incident_pump+incident_probe)*lens_transmittance*air_to_transparent_material_transmittance*sample_absorbance;

% ========================= signal processing =============================
% to the imperfection of pump modulation and detector response
Amplitude_corrected_3 = -6.08e-09; % 3rd order
Amplitude_corrected_2 = 1.18e-06; % 2nd order
Amplitude_corrected_1 = 1.50e-04; % 1st order
Amplitude_corrected_0 = 1 ; % constant

delay_2 = 7.33e-12; % 2nd order
delay_1 = -1.10e-05; % 1st order
delay_0 = 5.08e-03;  % const
complex_leaking = (Amplitude_corrected_0 + Amplitude_corrected_1 * sqrt(f) + Amplitude_corrected_2 * sqrt(f).^2+ Amplitude_corrected_3 * sqrt(f).^3).* (exp(1i*(delay_0 + delay_1*f + delay_2*f.^2)));

% correct the measured data using the "leaking" data
V_corrected_amp = V_amp_data/abs(complex_leaking);

% convert signal (in unit of voltage) to deflection angle (in unit of rad)
det_factor=(8/pi)^0.5*(focal_length/w_1_d);
% det_factor is the factor such that:
% V_signal*sqrt(2)/V_SUM = det_factor*theta
theta_exp_amp=V_corrected_amp*sqrt(2)/V_SUM/det_factor;

% calculate the estimated steady state heating using the estimated thermal
% conductivity of the bulk material to measure (as set above)
T_ss_heat_est=2*pi*ss_heat(lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,A_dc);
% ========================= fitting ==============================

% calculate the model prediction as a function of property to measure
% below is an example for measuring lambda_down(3);
% for general case, simply replace lambda_down(3) by the thermal coductivity to measure
lambda_range = lambda_down(3)*(0.5:0.001:10); % the range needs to be large enough to cover possible value of the measured property
theta_model_amp_range = zeros(length(lambda_range),1);
for i_lambda = 1:length(lambda_range)
    lambda_down(3) = lambda_range(i_lambda);
theta_model=theta_dndT_model(dndT,f,lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,C_probe,A_pump,xoffset);
theta_model_amp_range(i_lambda)=F_eff*abs(theta_model);
end

% fit the value of property to measure by interpolation
lambda_measure = interp1(theta_model_amp_range,lambda_range,theta_exp_amp)
