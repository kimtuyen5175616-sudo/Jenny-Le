"""
Main code for signal analysis of I-TOPS updated and optimized for Python.
sample: bulk transparent material to measure / metal coating / substrate (or air)
model: only consider dn/dT signal in the transparent material
signal and fitted properties:
  in-phase and out-of-phase --> thermal conductivity and dn/dT of transparent material
  or
  ratio --> thermal conductivity of transparent material
"""

import sys
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.stats import t

# Add parent directory to sys.path to import itops_core if needed
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from itops_core import (
    bifdtr_bo_temp, theta_dndT_model, ss_heat,
    datacorrection_complex_leaking, get_data_out_in_ratio_f_vsum
)


def main():
    # Define filenames for the data to be analyzed
    FileNames_data = 'Ni-PDMS-0721-ITOPS-5x_pump3_probe1.5_p3-96mW'

    # ======================= Sample Parameters ===============================
    # Down parameters: metal coating / interface / bulk material to measure (Ni foil)
    lambda_down = np.array([91.0, 91.0, 91.0])
    eta_down = np.array([1.0, 1.0, 1.0])
    C_down = np.array([3.95, 3.95, 3.95]) * 1e6
    h_down = np.array([70.0, 1.0, 250.0]) * 1e-9

    # Up parameter: PDMS
    lambda_up = 0.2     # thermal conductivity (W/m-K) in surface normal direction
    eta_up = 1.0        # anisotropy of thermal conductivity (kx/ky)
    C_up = 1.7e6        # specific heat (J/m^3-K) of liquid
    n = 1.4             # approximate liquid refractive index
    dndT = -4.0e-4      # dn/dT (1/K) of liquid
    h_up = 0.8e-3       # thickness (m) of sample; set to large value

    # ======================== Experimental Parameters ========================
    obj = 5  # objective
    lens_transmittance = 0.88      # transmittance of lens for pump laser
    focal_length = 5.0 / obj * 40e-3 # focal length of objective lens

    # Laser spot size and beam offset
    r_rms = 12.8e-6      # RMS focused pump/probe beam 1/e^2 radius (m)
    xoffset = 13.5e-6    # Beam offset (m)
    C_probe = 0.65       # Calibrated probe factor
    w_1_d = 0.9e-3       # Probe beam 1/e^2 radius at detector

    # Laser power
    incident_pump = 3e-3   # Average pump power before lens (W)
    incident_probe = 1.5e-3 # Laser power of CW probe before lens (W)

    # Index of refraction of metal coating at pump wavelength (780nm)
    n_metal = 2.63
    k_metal = 3.59
    sample_reflectance = np.abs(n_metal - n + 1j * k_metal)**2 / np.abs(n_metal + n + 1j * k_metal)**2
    sample_absorbance = 1.0 - sample_reflectance

    air_trans = 0.97
    A_pump = incident_pump * lens_transmittance * air_trans * sample_absorbance * (4.0 / np.pi)
    A_dc = (incident_pump + incident_probe) * lens_transmittance * air_trans * sample_absorbance

    # ======================== Type of Fitting ================================
    # FDPBD_fitting1 fits lambda_up and dndT using in-phase and out-of-phase
    # FDPBD_fitting2 fits lambda_up using ratio
    FDPBD_fitting1 = 1
    FDPBD_fitting2 = 0

    flag_save = 0  # 1 if saving output data to test.dat

    # ========================= Signal Processing =============================
    # Search for data file
    data_path = f"{FileNames_data}.txt"
    if not os.path.exists(data_path):
        # Search parent or workspace directories for matching data file if missing
        possible_paths = [
            os.path.join(os.path.dirname(__file__), f"{FileNames_data}.txt"),
            os.path.join(os.path.dirname(__file__), "..", f"{FileNames_data}.txt"),
            os.path.join("Pump leaking fitting code", "3. Ni crystal 5x", "1402_Ni_0.5_0.5_5x_1_112.txt")
        ]
        found = False
        for p in possible_paths:
            if os.path.exists(p):
                data_path = p
                found = True
                print(f"Loaded dataset from: {data_path}")
                break
        if not found:
            print(f"Warning: File {FileNames_data}.txt not found. Generating synthetic test data for demonstration.")
            f_gen = np.logspace(2, 6, 40)
            theta_syn = theta_dndT_model(dndT, f_gen, lambda_down, C_down, h_down, eta_down,
                                         lambda_up, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
            det_factor = np.sqrt(8.0 / np.pi) * (focal_length / w_1_d)
            V_SUM_avg = 0.36
            V_SUM_data = np.full_like(f_gen, V_SUM_avg / 4.0)
            Vcorrected_in = np.real(theta_syn) * det_factor * V_SUM_avg / np.sqrt(2)
            Vcorrected_out = np.imag(theta_syn) * det_factor * V_SUM_avg / np.sqrt(2)
            V_in_data = Vcorrected_in
            V_out_data = Vcorrected_out
            V_ratio_data = -V_in_data / V_out_data
            f = f_gen
            complex_leaking = np.ones_like(f, dtype=complex)
            Vcorrected_ratio = -Vcorrected_in / Vcorrected_out
    
    if os.path.exists(data_path):
        V_out_data, V_in_data, V_ratio_data, V_SUM_data, f = get_data_out_in_ratio_f_vsum(data_path)
        
        # Leaking correction parameters
        Amplitude_corrected_3 = -6.08e-09
        Amplitude_corrected_2 = 1.18e-06
        Amplitude_corrected_1 = 1.50e-04
        Amplitude_corrected_0 = 1.0

        delay_2 = 7.33e-12
        delay_1 = -1.10e-05
        delay_0 = 5.08e-03

        sqrt_f = np.sqrt(f)
        amp_corr = (Amplitude_corrected_0 + Amplitude_corrected_1 * sqrt_f + 
                    Amplitude_corrected_2 * f + Amplitude_corrected_3 * f * sqrt_f)
        phase_corr = np.exp(1j * (delay_0 + delay_1 * f + delay_2 * f**2))
        complex_leaking = amp_corr * phase_corr

        Vcorrected_in, Vcorrected_out, Vcorrected_ratio = datacorrection_complex_leaking(V_out_data, V_in_data, complex_leaking)

    V_SUM_avg = np.mean(V_SUM_data) * 4.0

    # Find out-of-phase peak fc and trim frequency range to [fc/10, fc*10]
    Vout_abs = np.abs(Vcorrected_out)
    fc_idx = np.argmax(Vout_abs)
    fc = f[fc_idx]

    valid_mask = (f >= fc / 10.0) & (f <= fc * 10.0)
    f = f[valid_mask]
    Vcorrected_in = Vcorrected_in[valid_mask]
    Vcorrected_out = Vcorrected_out[valid_mask]
    Vcorrected_ratio = Vcorrected_ratio[valid_mask]

    # Calculate estimated steady-state heating
    T_ss_heat_est = 2.0 * np.pi * ss_heat(lambda_down, C_down, h_down, eta_down,
                                           lambda_up, C_up, h_up, eta_up, r_rms, A_dc)

    # Convert signal voltage to deflection angle (rad)
    det_factor = np.sqrt(8.0 / np.pi) * (focal_length / w_1_d)
    theta_exp_in = Vcorrected_in * np.sqrt(2) / V_SUM_avg / det_factor
    theta_exp_out = Vcorrected_out * np.sqrt(2) / V_SUM_avg / det_factor
    theta_exp_ratio = -theta_exp_in / theta_exp_out

    # ============================= Fitting ===================================
    t_start = time.perf_counter()

    if FDPBD_fitting1 == 1:
        Xguess = np.array([lambda_up, dndT])
        bounds = ([0.0, -100.0], [100.0, 100.0])

        max_theta_exp_in = np.max(np.abs(theta_exp_in))
        
        def residual_inout(X):
            lam_val, dndT_val = X[0], X[1]
            theta_model = theta_dndT_model(dndT_val, f, lambda_down, C_down, h_down, eta_down,
                                           lam_val, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
            m_out = np.imag(theta_model) / max_theta_exp_in
            m_in = np.real(theta_model) / (3.0 * max_theta_exp_in)
            
            e_out = theta_exp_out / max_theta_exp_in
            e_in = theta_exp_in / (3.0 * max_theta_exp_in)
            
            return np.concatenate([m_out - e_out, m_in - e_in])

        res = least_squares(residual_inout, Xguess, bounds=bounds, method='trf', ftol=1e-8, xtol=1e-8)
        Xsol = res.x
        lambda_up = Xsol[0]
        dndT = Xsol[1]

        # Calculate 95% Confidence Intervals
        J = res.jac
        residuals = res.fun
        dof = max(len(residuals) - len(Xsol), 1)
        resnorm = np.sum(residuals**2)
        cov = np.linalg.inv(J.T @ J) * (resnorm / dof)
        se = np.sqrt(np.diag(cov))
        t_crit = t.ppf(0.975, df=dof)
        ci95 = np.column_stack([Xsol - t_crit * se, Xsol + t_crit * se])

        print(f"Fitted values (Fitting 1):")
        print(f"  lambda_measure = {lambda_up:.6f} W/mK")
        print(f"  dndT_measure   = {dndT:.6e} 1/K")
        print(f"\n95% Confidence Intervals:")
        print(f"  lambda_up: [{ci95[0, 0]:.4f}, {ci95[0, 1]:.4f}] W/mK")
        print(f"  dndT     : [{ci95[1, 0]:.4e}, {ci95[1, 1]:.4e}] 1/K")

    if FDPBD_fitting2 == 1:
        Xguess = np.array([lambda_up])

        def residual_ratio(X):
            lam_val = X[0]
            theta_model = theta_dndT_model(dndT, f, lambda_down, C_down, h_down, eta_down,
                                           lam_val, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
            m_out = np.imag(theta_model)
            m_in = np.real(theta_model)
            m_ratio = -m_in / m_out
            return m_ratio - theta_exp_ratio

        res = least_squares(residual_ratio, Xguess, bounds=([0.0], [100.0]))
        lambda_up = res.x[0]
        print(f"Fitted value (Fitting 2):")
        print(f"  lambda_measure = {lambda_up:.6f} W/mK")

    t_end = time.perf_counter()
    print(f"Fitting completed in {(t_end - t_start):.3f} seconds.")

    # ============================= Results & Plotting ========================
    theta_model = theta_dndT_model(dndT, f, lambda_down, C_down, h_down, eta_down,
                                   lambda_up, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
    theta_model_out = np.imag(theta_model)
    theta_model_in = np.real(theta_model)
    theta_model_ratio = -theta_model_in / theta_model_out

    T_ss_heat = 2.0 * np.pi * ss_heat(lambda_down, C_down, h_down, eta_down,
                                       lambda_up, C_up, h_up, eta_up, r_rms, A_dc)
    print(f"Steady State Heating T_ss_heat = {T_ss_heat:.4f} K")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    ax1.semilogx(f, 1e6 * theta_exp_in, 'ko', label='Exp In-phase')
    ax1.semilogx(f, 1e6 * theta_exp_out, 'kx', label='Exp Out-of-phase')
    ax1.semilogx(f, 1e6 * theta_model_in, 'r-', label='Model In-phase')
    ax1.semilogx(f, 1e6 * theta_model_out, 'r--', label='Model Out-of-phase')
    ax1.set_xlabel('f (Hz)', fontsize=14)
    ax1.set_ylabel('In, Out-of-phase (μrad)', fontsize=14)
    ax1.legend()
    ax1.grid(True, which='both', ls=':')

    ax2.loglog(f, theta_exp_ratio, 'ko', label='Exp Ratio')
    ax2.loglog(f, theta_model_ratio, 'r-', label='Model Ratio')
    ax2.set_xlabel('f (Hz)', fontsize=14)
    ax2.set_ylabel('Ratio', fontsize=14)
    ax2.legend()
    ax2.grid(True, which='both', ls=':')

    plt.tight_layout()
    plt.savefig('fitting_result_5x.png', dpi=300)
    print("Plot saved to fitting_result_5x.png")

    if flag_save == 1:
        data_out = np.column_stack([f, V_SUM_data[:len(f)], theta_exp_in, theta_exp_out,
                                    theta_exp_ratio, theta_model_in, theta_model_out, theta_model_ratio])
        np.savetxt('test.dat', data_out, fmt='%12.3e')
        print("Data saved to test.dat")

if __name__ == '__main__':
    main()
