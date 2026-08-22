"""
Main code for data analysis for amplitude-based I-TOPS optimized for Python.
sample: bulk transparent medium / metal coating / material to measure
model: only consider dn/dT signal in the transparent medium
signal and fitted properties:
  amplitude --> thermal conductivity or thermal boundary conductance
"""

import sys
import os
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import root_scalar

# Add parent directory to sys.path to import itops_core
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from itops_core import (
    bifdtr_bo_temp, theta_dndT_model, ss_heat
)


def main():
    # ============================== Data ====================================
    V_in = 3.295679E-4
    V_out = -2.848647E-4
    f = 3.070290E+2                      # modulation frequency (Hz)
    V_SUM = 9.122016E-2 * 4.0            # SUM signal of detector (V)
    V_amp_data = np.sqrt(V_in**2 + V_out**2) # amplitude of lock-in signal
    F_eff = 1.0                          # calibration factor

    # ======================= Sample Parameters ===============================
    # Down parameters: metal coating / interface / bulk material to measure (Ni foil)
    lambda_down = np.array([91.0, 91.0, 91.0])
    eta_down = np.array([1.0, 1.0, 1.0])
    C_down = np.array([3.95, 3.95, 3.95]) * 1e6
    h_down = np.array([70.0, 1.0, 250.0]) * 1e-9

    # Up parameter: PDMS
    lambda_up = 0.23     # thermal conductivity (W/m-K) in surface normal direction
    eta_up = 1.0         # anisotropy of thermal conductivity (kx/ky)
    C_up = 1.7e6         # specific heat (J/m^3-K) of liquid
    n = 1.4              # approximate liquid refractive index
    dndT = -3.86e-4      # dn/dT (1/K) of liquid
    h_up = 0.8e-3        # thickness (m) of sample; set to large value

    # ======================== Experimental Parameters ========================
    obj = 5                     # objective lens magnification
    lens_transmittance = 0.75   # transmittance of lens for pump laser
    focal_length = 5.0 / obj * 40e-3 # focal length of objective lens

    # Laser spot size and beam offset
    r_rms = 5.0 / obj * 12.8e-6     # RMS focused pump/probe beam 1/e^2 radius (m)
    xoffset = 5.0 / obj * 13.5e-6   # Beam offset (m)
    C_probe = 0.65                  # Calibrated probe factor
    w_1_d = 0.9e-3                  # Probe beam 1/e^2 radius at detector

    # Set laser power
    incident_pump = 3e-3    # Average pump power before lens (W)
    incident_probe = 1.5e-3 # Laser power of CW probe before lens (W)

    # Absorbance laser power
    n_metal = 2.63
    k_metal = 3.59
    sample_reflectance = np.abs(n_metal - n + 1j * k_metal)**2 / np.abs(n_metal + n + 1j * k_metal)**2
    sample_absorbance = 1.0 - sample_reflectance

    air_trans = 0.97
    A_pump = incident_pump * lens_transmittance * air_trans * sample_absorbance * (4.0 / np.pi)
    A_dc = (incident_pump + incident_probe) * lens_transmittance * air_trans * sample_absorbance

    # ========================= Signal Processing =============================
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

    V_corrected_amp = V_amp_data / np.abs(complex_leaking)

    det_factor = np.sqrt(8.0 / np.pi) * (focal_length / w_1_d)
    theta_exp_amp = V_corrected_amp * np.sqrt(2) / V_SUM / det_factor

    T_ss_heat_est = 2.0 * np.pi * ss_heat(lambda_down, C_down, h_down, eta_down,
                                           lambda_up, C_up, h_up, eta_up, r_rms, A_dc)

    # ========================= Fitting ==============================
    t_start = time.perf_counter()

    # Highly optimized root-finding method for target lambda_down[2]
    # Replaces 9,500 grid-point loop with Brent's method (~6-10 evaluations)
    def target_func(lam_val):
        lam_down_copy = lambda_down.copy()
        lam_down_copy[2] = lam_val
        theta_m = theta_dndT_model(dndT, f, lam_down_copy, C_down, h_down, eta_down,
                                   lambda_up, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
        return F_eff * np.abs(theta_m) - theta_exp_amp

    low_bound = lambda_down[2] * 0.05
    high_bound = lambda_down[2] * 50.0

    sol = root_scalar(target_func, bracket=[low_bound, high_bound], method='brentq', xtol=1e-6)
    lambda_measure = sol.root

    t_end = time.perf_counter()

    print(f"Fitting complete in {(t_end - t_start)*1000:.2f} ms using root_scalar Brent's method ({sol.iterations} iterations).")
    print(f"Fitted property (lambda_down[3]): {lambda_measure:.6f} W/mK")
    print(f"Estimated steady state heating: {T_ss_heat_est:.4f} K")

    # Optional plot showing theta vs lambda_down(3) curve around the solution
    lam_grid = np.linspace(lambda_measure * 0.5, lambda_measure * 1.5, 40)
    theta_grid = []
    for l_val in lam_grid:
        ld = lambda_down.copy()
        ld[2] = l_val
        tm = theta_dndT_model(dndT, f, ld, C_down, h_down, eta_down,
                              lambda_up, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset)
        theta_grid.append(F_eff * np.abs(tm))

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(lam_grid, np.array(theta_grid) * 1e6, 'b-', label='Model Amplitude')
    ax.axhline(theta_exp_amp * 1e6, color='r', linestyle='--', label='Exp Amplitude')
    ax.axvline(lambda_measure, color='g', linestyle=':', label=f'Fitted λ = {lambda_measure:.3f}')
    ax.set_xlabel('Thermal Conductivity λ_down[3] (W/mK)', fontsize=12)
    ax.set_ylabel('Deflection Amplitude (μrad)', fontsize=12)
    ax.set_title('Amplitude Fitting for Target Thermal Conductivity', fontsize=14)
    ax.legend()
    ax.grid(True, ls=':')
    plt.tight_layout()
    plt.savefig('fitting_result_amp.png', dpi=300)
    print("Plot saved to fitting_result_amp.png")

if __name__ == '__main__':
    main()
