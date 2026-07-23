% main code for signal analysis of I-TOPS updated by Jinchi on Nov 12, 2024
% sample: bulk transparent material to measure/ metal coating/ substrate (or air)
% model: only consider dn/dT signal in the transparent material
% signal and fitted properties:
% in-phase and out-of-phase --> thermal conductivity and dn/dT of the transparent material
% or
% ratio --> thermal conductivity of the transparent material

close all;
clearvars;

% define filenames for the data to be analyzed
FileNames_data = 'Ni-PDMS-0721-ITOPS-5x_pump3_probe1.5_p3-96mW';

% ======================= sample parameters ===============================

% down parameters: metal coating/ interface/ bulk material to measure
% Ni foil
lambda_down=[91 91 91];        
eta_down=[1,1,1];                    
C_down=[3.95 3.95 3.95]*1e6;
h_down=[70 1 250]*1e-9;

% up parameter:
% % up parameter: PDMS
lambda_up=0.2;   %thermal conductivity (W/m-K) in surface normal direction; 
eta_up=1.0;        % anisotropy of thermal conductivity, eta=kx/ky  kx is in-plane; ky is surface normal direction
C_up=1.7*1e6;    % specific heat (J/m^3-K) of liquid. 
n = 1.4;          % approximate liquid refractive index. 
dndT= -4*1e-4;      % dn/dT (K-1) of liquid. 
h_up=0.8e-3;         % thickness (m) of sample; set to large value
% ======================== experimental parameters ========================

%>>
obj=5  %objective
% lens
lens_transmittance = 0.88; % transmittance of lens for pump laser, check for 20x
focal_length = 5/obj*40e-3; % focal length of the objective lens

% laser spot size and beam offset
r_rms= 12.8e-6;     % root-mean-square focused pump and probe beam 1/e^2 radius (m)
xoffset= 13.5e-6;   % Beam offset (m); pump beam moved downwards by setting 13um move of the gimbal mount
C_probe = 0.65;                         % calibrated using CaF_2; depends on the ratio of xoffset and w_rms (was 1.07)
w_1_d = 0.9e-3;                        % probe beam 1/e^2 radius at the detector

% set laser power
incident_pump=3e-3;        % average power of digital power (square wave) pump before lens (W)
incident_probe=1.5e-3;    % laser power of cw probe  before lens(W)

%>>
% absorbance laser power
% Index of refraction of metal coating at the wavelength of the pump laser
% n_metal=2.67; % for NbV Nb0.43V0.57 at lamda 660nm
% k_metal=3.35;
% sample_reflectance=abs(n_metal-n+(1i)*k_metal)^2/abs(n_metal+n+(1i)*k_metal)^2; % reflectance of the sample surface
% sample_absorbance=1-sample_reflectance;  % absorbance of sample surface
sample_absorbance=0.31;

air_to_transparent_material_transmittance = 0.97; % set to: ~0.96 for liquid in silica cuvette and air/silica interface
% Amplitude of the primary cosine component of the absorbed pump laser
A_pump=incident_pump*lens_transmittance*air_to_transparent_material_transmittance*sample_absorbance*(4.0/pi);
% total DC component of the absorbed pump and probe laser
A_dc=(incident_pump+incident_probe)*lens_transmittance*air_to_transparent_material_transmittance*sample_absorbance;

% ======================== type of fitting ================================

% fitting1 fits lambda_up and dndT using in-phase_and_out-of-phase
% fitting2 fits lambda_up using ratio
% set one of them to 1 and the other to 0
FDPBD_fitting1=1;
FDPBD_fitting2=0;

flag_save = 0; % 1 if need to save data (experimental and fitting curve)

% ========================= signal processing =============================

% load the arrays for the out-of-phase signal, in-phase signal,
% ratio (-in-phase/out-of-phase), frequency, and the detector SUM voltage
[V_out_data,V_in_data,V_ratio_data,V_SUM_data,f]=GetData_out_in_ratio_f_VSUM(FileNames_data);

% calculate the "leaking" data for correction of the frequency response due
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
[Vcorrected_in,Vcorrected_out,Vcorrected_ratio]=datacorrection_complex_leaking(V_out_data,V_in_data,complex_leaking);

% calculate the average detector SUM voltage
V_SUM_avg = mean(V_SUM_data)*4;

% finding out-of-phase peak fc and reduce the frequency range to fc/10 to fc*10
% assuming that the signal is collected starting from high frequency
length_raw_data = length(f);
Vout_and_f = sortrows([abs(Vcorrected_out) f]);
fc = Vout_and_f(length(f),2);
highlim = 0;
lowlim = 0;
for i_fr = 1:length(f)
    f_temp = f(i_fr);
    if f_temp<fc/10
        lowlim = lowlim + 1;
    else
        if f_temp>fc*10
            highlim = highlim + 1;
        end
    end
end
f = f(1+highlim:length_raw_data-lowlim);
Vcorrected_in=Vcorrected_in(1+highlim:length_raw_data-lowlim);
Vcorrected_out=Vcorrected_out(1+highlim:length_raw_data-lowlim);
Vcorrected_ratio=Vcorrected_ratio(1+highlim:length_raw_data-lowlim);

% calculate the estimated steady state heating using the estimated thermal
% conductivity of the bulk material to measure (as set above)
T_ss_heat_est=2*pi*ss_heat(lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,A_dc);

% convert signal (in unit of voltage) to deflection angle (in unit of rad)
det_factor=(8/pi)^0.5*(focal_length/w_1_d);
% det_factor is the factor such that:
% V_signal*sqrt(2)/V_SUM = det_factor*theta
theta_exp_in=Vcorrected_in*sqrt(2)/V_SUM_avg/det_factor;
theta_exp_out=Vcorrected_out*sqrt(2)/V_SUM_avg/det_factor;
theta_exp_ratio=-theta_exp_in./theta_exp_out;

% ============================= fitting ===================================

if FDPBD_fitting1==1

    % this fitting approach written by Jingyi Zhou in September 2022

    f2=[f,f];
    Xguess=[lambda_up,dndT];
    lb=[0,-100];   % set lower bounds to fitting parameters
    ub=[100,100];  % set upper bounds to fitting parameters

    max_theta_exp_in = max(abs(theta_exp_in));
    theta_exp_all=[theta_exp_out,theta_exp_in];
    theta_exp_all_norm=[theta_exp_out,theta_exp_in]./[max_theta_exp_in,3.0*max_theta_exp_in];
    % dgc note: changed weightings for in-phase and out-of-phase simultaneous
    % fitting to weight the out-of-phase signal a fixed factor of 3 more than the in-phase

    options = optimoptions('lsqcurvefit','Algorithm','levenberg-marquardt');
    [Xsol,resnorm,residual,exitflag,output,lambda,J]=lsqcurvefit(@(X,f2) FIT_inout(X,f2,max_theta_exp_in,...
        lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,C_probe,A_pump,xoffset),...
        Xguess,f2,theta_exp_all_norm,lb,ub,options);
    confidenceinterval95=nlparci(Xsol,residual,'jacobian',J)

    % reset the experimental parameters to the fitted values
    lambda_up=Xsol(1);
    dndT = Xsol(2);
    % print the fitted values in command window
    lambda_measure = lambda_up
    dndT_measure = dndT

% Confidence intervals
fprintf('\n95%% Confidence Intervals:\n');
fprintf('lambda_up: [%.4f, %.4f] W/mK\n', confidenceinterval95(1,1), confidenceinterval95(1,2));
fprintf('dndT     : [%.4e, %.4e] 1/K\n', confidenceinterval95(2,1), confidenceinterval95(2,2));

end

if FDPBD_fitting2==1

    Xguess=lambda_up;
    Xsol=lsqcurvefit(@(X,f) FIT_ratio(X,f,...
        dndT,lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,C_probe,A_pump,xoffset),...
        Xguess,f,Vcorrected_ratio);

    lambda_up=Xsol;   % reset the experimental parameters to the fitted values
    lambda_measure = lambda_up


end

% ============================= fitting results ===========================

% calculate the model prediction of theta using fitted properties
theta_model=theta_dndT_model(dndT,f,lambda_down,C_down,h_down,eta_down,...
    lambda_up,C_up,h_up,eta_up,r_rms,C_probe,A_pump,xoffset);
theta_model_out=imag(theta_model);
theta_model_in=real(theta_model);
theta_model_ratio=-theta_model_in./theta_model_out;

% calculate the steady state heating using the fitted thermal
% conductivity of the bulk material to measure
T_ss_heat = 2*pi*ss_heat(lambda_down,C_down,h_down,eta_down,lambda_up,C_up,h_up,eta_up,r_rms,A_dc)

% plot the fitting of theta
figure(1)
subplot(1,2,1)
semilogx(f,1e6*theta_exp_in,'ko','linewidth',1.5); hold on
semilogx(f,1e6*theta_exp_out,'kx','linewidth',1.5); hold on
semilogx(f,1e6*theta_model_in,'r-','linewidth',1.5); hold on
semilogx(f,1e6*theta_model_out,'r--','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
xlabel('f (Hz)');
ylabel('in, out-of-phase (\murad)')
subplot(1,2,2)
loglog(f, theta_exp_ratio,'ko','linewidth',1.5); hold on
loglog(f, theta_model_ratio,'r-','linewidth',1.5); hold on
box on; axis tight;
set(gca,'linewidth',1.5,'fontsize',16,'fontname','Arial');
xlabel('f (Hz)');
ylabel('ratio')

% write data and model to a file test.dat
if flag_save == 1
    fileID = fopen('test.dat','w');
    fprintf(fileID,'%12.3e %12.3e %12.3e %12.3e %12.3e %12.3e %12.3e %12.3e\n', [f, V_SUM_data, theta_exp_in, theta_exp_out, ...
        theta_exp_ratio, theta_model_in, theta_model_out, theta_model_ratio]');
    fclose(fileID);
end
