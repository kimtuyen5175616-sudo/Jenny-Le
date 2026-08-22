"""
ITOPS Core Physics and Signal Processing Library
Optimized Python implementation of BiFDTR thermal transport model,
beam deflection integrals, signal processing, and numerical fitting.
"""

import os
import numpy as np
import scipy.special
from scipy.integrate import quad
from scipy.optimize import least_squares, root_scalar
from scipy.stats import t


def bifdtr_bo_temp(kvect, freq, lambda_up, C_up, h_up, eta_up,
                   lambda_down, C_down, h_down, eta_down, r_pump, r_probe, A_pump):
    """
    Computes the spatial frequency integrand G(k)*S(k)*P(k) for a multi-layered
    sample under liquid/bulk transparent medium.

    Parameters:
    -----------
    kvect : array_like (1D)
        Spatial frequencies k (1/m).
    freq : array_like or scalar
        Modulation frequencies (Hz).
    lambda_up, C_up, h_up, eta_up : float
        Thermal parameters for upper transparent layer (PDMS/liquid).
    lambda_down, C_down, h_down, eta_down : array_like
        Thermal parameters for substrate layers (metal coating, interface, bulk).
    r_pump, r_probe : float
        RMS focused beam 1/e^2 radii (m).
    A_pump : float
        Absorbed pump laser amplitude.

    Returns:
    --------
    Integrand : ndarray of shape (N_freq, N_k)
        Complex 2D array of kernel values.
    """
    kvect = np.atleast_1d(np.asarray(kvect, dtype=np.float64))
    freq = np.atleast_1d(np.asarray(freq, dtype=np.float64))
    
    kvect_2d = kvect[None, :]  # Shape: (1, N_k)
    freq_2d = freq[:, None]    # Shape: (N_freq, 1)
    kvect2 = kvect_2d ** 2

    # --- Liquid/Upper Layer ---
    alpha_up = lambda_up / C_up
    omega = 2.0 * np.pi * freq_2d
    q2_up = 1j * omega / alpha_up

    un_up = np.sqrt(4.0 * np.pi**2 * eta_up * kvect2 + q2_up)
    gamman_up = lambda_up * un_up
    G_up = 1.0 / gamman_up

    # --- Substrate / Lower Layers ---
    lambda_down = np.atleast_1d(np.asarray(lambda_down, dtype=np.float64))
    C_down = np.atleast_1d(np.asarray(C_down, dtype=np.float64))
    h_down = np.atleast_1d(np.asarray(h_down, dtype=np.float64))
    eta_down = np.atleast_1d(np.asarray(eta_down, dtype=np.float64))

    Nlayers = len(lambda_down)
    alpha_down = lambda_down / C_down
    q2_last = 1j * omega / alpha_down[-1]

    un = np.sqrt(4.0 * np.pi**2 * eta_down[-1] * kvect2 + q2_last)
    gamman = lambda_down[-1] * un

    Bplus = np.zeros_like(un)
    Bminus = np.ones_like(un)

    if Nlayers > 1:
        for n in range(Nlayers - 1, 0, -1):
            q2_prev = 1j * omega / alpha_down[n - 1]
            unminus = np.sqrt(4.0 * np.pi**2 * eta_down[n - 1] * kvect2 + q2_prev)
            gammanminus = lambda_down[n - 1] * unminus

            AA = gammanminus + gamman
            BB = gammanminus - gamman

            temp1 = AA * Bplus + BB * Bminus
            temp2 = BB * Bplus + AA * Bminus

            expterm = np.exp(unminus * h_down[n - 1])
            Bplus = (0.5 / (gammanminus * expterm)) * temp1
            Bminus = (0.5 / gammanminus) * expterm * temp2

            # Fixed numerical stability for thick/resistive layers
            penetration_logic = (h_down[n - 1] * np.abs(unminus) > 100)
            Bplus[penetration_logic] = 0.0
            Bminus[penetration_logic] = 1.0

            un = unminus
            gamman = gammanminus

    G_down = (Bplus + Bminus) / (Bminus - Bplus) / gamman
    G = G_up * G_down / (G_up + G_down)

    S = np.exp(-np.pi**2 * (r_probe**2) / 2.0 * kvect2)
    P = A_pump * np.exp(-np.pi**2 * (r_pump**2) / 2.0 * kvect2)
    Kernel = S * P

    Integrand = G * Kernel
    return Integrand


def theta_dndT_model(dndT, freq, lambda_down, C_down, h_down, eta_down,
                     lambda_up, C_up, h_up, eta_up, r_rms, C_probe, A_pump, xoffset, n_pts=100):
    """
    Computes probe beam deflection angle theta (complex) as a function of frequency.

    Parameters:
    -----------
    dndT : float
        Thermo-optic coefficient of liquid/upper medium (1/K).
    freq : float or array_like
        Modulation frequencies (Hz).
    ... [thermal and optics parameters]
    n_pts : int, optional
        Number of Gauss-Legendre quadrature nodes for k-integration (default=100).

    Returns:
    --------
    theta : ndarray of complex (N_freq,)
        Complex deflection angle theta for each frequency.
    """
    r_pump = r_rms
    r_probe = r_rms
    kmax = 2.0 / np.sqrt(r_pump**2 + r_probe**2)

    freq_arr = np.atleast_1d(np.asarray(freq, dtype=np.float64))

    # Gauss-Legendre quadrature nodes and weights on [0, kmax]
    nodes, weights = np.polynomial.legendre.leggauss(n_pts)
    k_nodes = 0.5 * kmax * (nodes + 1.0)
    w_nodes = 0.5 * kmax * weights

    omega = 2.0 * np.pi * freq_arr[:, None]
    q2_up = 1j * omega * C_up / lambda_up

    k_2d = k_nodes[None, :]
    k2 = k_2d ** 2

    Integrand = bifdtr_bo_temp(k_nodes, freq_arr, lambda_up, C_up, h_up, eta_up,
                               lambda_down, C_down, h_down, eta_down, r_pump, r_probe, A_pump)

    bessel_term = scipy.special.jv(1, 2.0 * np.pi * k_2d * xoffset)
    dndt_factor = -dndT / np.sqrt(4.0 * np.pi**2 * eta_up * k2 + q2_up)

    integrand_theta = -C_probe * 8.0 * np.pi**2 * k2 * (-bessel_term) * dndt_factor * Integrand
    theta = np.dot(integrand_theta, w_nodes)

    if np.isscalar(freq) or len(freq_arr) == 1:
        return theta[0] if np.isscalar(freq) else theta
    return theta


def ss_heat(lambda_down, C_down, h_down, eta_down, lambda_up, C_up, h_up, eta_up, r_rms, A_pump, n_pts=100):
    """
    Computes steady state temperature rise at f=0 Hz.

    Returns:
    --------
    ss_heat_val : float
        Steady state heat integral value.
    """
    r_pump = r_rms
    r_probe = r_rms
    kmax = 2.0 / np.sqrt(r_pump**2 + r_probe**2)
    kmin = 1.0 / (10000.0 * max(r_pump, r_probe))

    nodes, weights = np.polynomial.legendre.leggauss(n_pts)
    k_nodes = 0.5 * (kmax - kmin) * nodes + 0.5 * (kmax + kmin)
    w_nodes = 0.5 * (kmax - kmin) * weights

    Integrand = bifdtr_bo_temp(k_nodes, 0.0, lambda_up, C_up, h_up, eta_up,
                               lambda_down, C_down, h_down, eta_down, r_pump, r_probe, A_pump)
    
    integrand_ss = k_nodes * Integrand[0, :]
    ss_heat_val = np.real(np.dot(integrand_ss, w_nodes))
    return float(ss_heat_val)


def datacorrection_complex_leaking(Vout_data, Vin_data, complex_leaking):
    """
    Applies complex leakage correction to measured signals.

    Returns:
    --------
    Vcorrected_in, Vcorrected_out, Vcorrected_ratio : ndarray
    """
    Vcomplex_data = np.asarray(Vin_data, dtype=np.float64) + 1j * np.asarray(Vout_data, dtype=np.float64)
    Vcorrected_complex = Vcomplex_data / complex_leaking
    Vcorrected_in = np.real(Vcorrected_complex)
    Vcorrected_out = np.imag(Vcorrected_complex)
    Vcorrected_ratio = -Vcorrected_in / Vcorrected_out
    return Vcorrected_in, Vcorrected_out, Vcorrected_ratio


def get_data_out_in_ratio_f_vsum(filename):
    """
    Loads experimental dataset (Vin, Vout, f, V_SUM) from file.
    Appends '.txt' if extension missing.
    """
    if not filename.endswith('.txt'):
        fname = f"{filename}.txt"
    else:
        fname = filename
        
    data = np.loadtxt(fname)
    if data.shape[1] == 4:
        Vin = data[:, 0]
        Vout = data[:, 1]
        f = data[:, 2]
        V_SUM = data[:, 3]
    elif data.shape[0] == 4:
        Vin = data[0, :]
        Vout = data[1, :]
        f = data[2, :]
        V_SUM = data[3, :]
    else:
        raise ValueError(f"Unexpected data dimensions in {fname}: {data.shape}")

    Vratio = -Vin / Vout
    return Vout, Vin, Vratio, V_SUM, f
