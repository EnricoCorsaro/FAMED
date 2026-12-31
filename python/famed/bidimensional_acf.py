# Functions to evaluate the bi-dimensional autocorrelation function on the power spectral density of the star.

import os
import numpy as np
import astropy.units as u
import warnings
import json
import itertools

from scipy.ndimage import median_filter
from numpy.lib.stride_tricks import sliding_window_view
from .utils import *
from scipy.optimize import curve_fit
from scipy.optimize import OptimizeWarning
from scipy.signal import correlate
from scipy import integrate
import matplotlib.pyplot as plt

def calculate_relative_power(frequency, power):
    """
    Subtract and normalize PSD by median filter (Viani+ 2019)

    Input:
        frequency :: list of frequencies in muHz
        power :: PSD
    """
    if np.max(frequency) > 300:
        ws = 100  # muHz
    else:
        ws = 10  # muHz

    df = np.median(np.diff(frequency))
    wp = int(ws / df)

    med_filter = median_filter(power, size=wp, mode="reflect")
    rel_power = (power - med_filter) / med_filter

    return rel_power, med_filter


def calculate_bidimensional_ACF(frequency, power, overlap_scales, width_factors, min_freq = 1.0, max_freq = None):
    """
    Calculate 2D autocorrelation function across binned frequency windows.

    Uses a sliding window where each window slides a distance equal to a fraction
    of a potential delta_nu at the center of the previous bin.
    
    Parameters:
        frequency : NDArray
            Array of frequencies in muHz.
        power : NDArray
            Power normalized to relative power.
        overlap_scales : list of float, optional
            Overlap scale factors (default is [10.0]).
        width_factors : list of float, optional
            Bin width scale factors (default is [1.0]).
        min_freq : float, optional
            Minimum frequency threshold in muHz (default is 1.0).
        max_freq : float, optional
            Maximum frequency threshold in muHz (default is None).

    Output:
        acf :: 2D AutoCorrelation Function
        freq_windows :: binned frequency list
            -> needed for plotting and collapsed ACF.
    """
    
    if overlap_scales is None:
        overlap_scales = [10.0]
    if width_factors is None:
        width_factors = [1.0]
   
    # Binning
    binned_data = log_numax_binning(
        frequency=frequency,
        power=power,
        overlap_scales=overlap_scales,
        width_factors=width_factors,
        min_freq=min_freq,
        max_freq=max_freq,
    )

    # Calculate acf for each segment
    two_dim_acf_results = {}
    for param_key, data in binned_data.items():
        acfs = abs_acf(data["power_windows"])

        two_dim_acf_results[param_key] = {
            "bin_centers": data["bin_centers"],
            "freq_windows": data["freq_windows"],
            "acfs": acfs,
        }

    return two_dim_acf_results


def log_numax_binning(frequency, power, overlap_scales = 6, width_factors = 1, min_freq = 1.0, max_freq = None): 
    """
        Perform sliding window as used for CoV method in Viani+ 2019.
        Basically, around each bin center the bin size will be defined as
        the width a potential delta_nu.

        Parameters:
            frequency       :   frequency array
            power           :   power array
            min_freq        :   minimum frequency (microHz) for the first bin center.
            min_freq        :   maximum frequency (microHz) for the last bin center.
            overlap_scales  :   control how much overlap there is between bins.
            width_factors   :   control width of bins
        
        Returns:
            binning_results :   Dictionary with entries corresponding to each combination of 
                                overlap_scale and width_factor.
                                Each entry has bin_centers and power within bins.   
    """
    # Standardize inputs to lists
    scales = [float(overlap_scales)] if isinstance(overlap_scales, (int, float)) else [float(s) for s in overlap_scales]
    factors = [float(width_factors)] if isinstance(width_factors, (int, float)) else [float(w) for w in width_factors]

    if max_freq is None:
        max_freq = frequency[-1]

    binning_results = {}

    # Loop of overlap scales and width factors
    for scale, factor in itertools.product(scales, factors):
        init_center = float(max(frequency[0], min_freq))
        bin_centers = [init_center]
        init_width = float(factor * 0.267 * (init_center ** 0.764))
        bin_widths = [init_width]

        # While loop generating bins
        while bin_centers[-1] < max_freq:
            step_size = (factor * 0.267 * (bin_centers[-1] ** 0.764)) / scale
            next_center = bin_centers[-1] + step_size

            if next_center > max_freq:
                break

            bin_centers.append(next_center)
            next_width = factor * 0.267 * next_center**0.764
            bin_widths.append(next_width)

        # Calculate mean power within each bin
        freqs = []
        powers = []

        # Calculate power in bin
        for center, width in zip(bin_centers, bin_widths):
            half_w = width / 2.0
            idx_start = np.searchsorted(frequency, center - half_w, side="left")
            idx_end = np.searchsorted(frequency, center + half_w, side="right")
            
            freqs.append(frequency[idx_start:idx_end])
            powers.append(power[idx_start:idx_end])

        binning_results[(scale, factor)] = {
            "bin_centers": np.array(bin_centers),
            "freq_windows": freqs,
            "power_windows": powers
        }

    return binning_results


def abs_acf(power_windows):
    """
    Autocorrelation by means of scipy correlate.
    Normalization tailored to log sliding windows.

    Input:
        power_windows :: PSD values

    Output:
        np.abs(corr) * scaling :: normalized absolute autocorrelation
    """
    def _compute_single_acf(x):
        if len(x) == 0:
            return np.array([], dtype=float)
        
        # Center data
        x_centered = x - np.mean(x)

        # Perform autocorrelation by means of FFT
        corr = correlate(x_centered, x_centered, mode='full', method='fft')

        # Grab positive lags only
        corr = corr[corr.size // 2 :] 

        # Scale with 1/sqrt(N)
        scaling = 1 / np.sqrt(len(x))

        # Return abs(corr) times scaling
        return np.abs(corr) * scaling

    return [_compute_single_acf(w) for w in power_windows]


def collapse_segment(seg):
    """Collapse segment of total ACF and return mean."""
    # Ignore first index which always has ACF = 1
    seg = seg[1:]

    # Check length of segment
    if len(seg) < 1:
        return np.nan
    
    # Check std
    std = np.nanstd(seg, ddof=1)
    if std == 0:
        return np.nan
    
    # Return collapsed acf
    mean = np.nanmean(seg)
    return mean


def smoothing_func(bin_centers, collapsed_acf, smoothing_factors = 5.0):
    """Smooth CACF values with FWHM of potential oscillation envelope"""

    bin_centers = np.asarray(bin_centers)
    collapsed_acf = np.asarray(collapsed_acf)

    # Check how many smoothing factors we want to investigate
    factors = (
        [float(smoothing_factors)]
        if isinstance(smoothing_factors, (int, float))
        else [float(s) for s in smoothing_factors]
    )

    # Empty list
    smoothed_results = {}

    # Smooth
    bin_widths = 0.66 * (bin_centers**0.88)

    for factor in factors:

        smoothed = np.empty_like(collapsed_acf)

        half_widths = factor * bin_widths / 2

        lowers = bin_centers - half_widths
        uppers = bin_centers + half_widths

        idx_starts = np.searchsorted(bin_centers, lowers, side="left")
        idx_ends = np.searchsorted(bin_centers, uppers, side="right")

        for i, (start, end) in enumerate(zip(idx_starts, idx_ends)):
            if start < end:
                smoothed[i] = np.nanmean(collapsed_acf[start:end])
            else:
                smoothed[i] = np.nan

        smoothed_results[factor] = smoothed
        
    return smoothed_results


def collapse_ACF(two_dim_acf_results, smoothing_factors):

    results = {}

    for (overlap_scale, width_factor), data in two_dim_acf_results.items():
        bcs = data['bin_centers']
        acfs = data['acfs']

        cacf_unsmoothed = np.array([collapse_segment(seg) for seg in acfs])

        cacfs_smoothed = smoothing_func(
            bin_centers=bcs,
            collapsed_acf=cacf_unsmoothed,
            smoothing_factors=smoothing_factors
        )
    
        for smooth_factor, cacf_smoothed in cacfs_smoothed.items():
            full_key = (overlap_scale, width_factor, smooth_factor)
            results[full_key] = {
                "bin_centers": bcs,
                "cacf_raw": cacf_unsmoothed,
                "cacf_smoothed": cacf_smoothed,
            }

    return results


def evaluate_FAPs(cacf_results, lc_length, filepath = "data/ACF_FAP_fit_coefficients_99perc.txt"):
    """
    Evaluates the FAP curve y(x) = a / (1 + exp(b * x) + d
    by reading fitted surface parameters from a JSON/text file, and updates 
    each sub-dictionary in cacf_results with a 'fap' entry.

    Parameters:
    -----------
    cacf_results : dict
        Dictionary keyed by (overlap_scale, width_factor, smoothing_factor)
    lc_length : float
        Timeseries length in days.
    filepath : str
        Path to the saved surface fit text/JSON file.

    Returns:
    --------
        The updated cacf_results dictionary containing the 'fap' curve in each entry.
    """
    # Read polynomial coefficients
    with open(filepath, "r") as f:
        model_data = json.load(f)
    degrees = model_data["degrees"]
    coeffs = model_data["coefficients"]

    # Convert timeseries length (days) to log10
    logL = float(np.log10(lc_length))

    # Cache calculated (a, b, d) parameters per width_factor to avoid duplicate matrix ops
    param_cache = {}

    for key, data in cacf_results.items():
        # Extract width_factor from key tuple: (overlap_scale, width_factor, [smoothing_factor])
        width_factor = float(key[1])

        # Evaluate 2D surface polynomial for this width_factor if not already in cache
        if width_factor not in param_cache:
            params = {}
            for p in ["a", "b", "d"]:
                deg = degrees[p]
                c_vec = np.array(coeffs[p])
                A = _build_poly2d_features(logL, width_factor, deg)
                params[p] = float((A @ c_vec)[0])
            param_cache[width_factor] = params
        else:
            params = param_cache[width_factor]

        # Prepare x evaluation points (log10 of bin centers)
        bin_centers = np.asarray(data["bin_centers"])
        x_arr = np.log10(bin_centers)

        # Evaluate logistic FAP curve
        a, b, d = params["a"], params["b"], params["d"]
        fap = a / (1.0 + np.exp(b * x_arr)) + d

        # Update dictionary entry in-place
        data["fap"] = fap

    return cacf_results


def _build_poly2d_features(x, y, degree):
    """Builds 2D polynomial features for logL (x) and W (y)."""
    x_arr = np.atleast_1d(x)
    y_arr = np.atleast_1d(y)

    terms = []
    for d in range(degree + 1):
        for i in range(d + 1):
            j = d - i
            terms.append((x_arr**i) * (y_arr**j))
    return np.column_stack(terms)


def numax_estimate_ACF(cacf_results, initial_numax = None, max_acf_fit_iterations = 2, n_sigma_numax_acf = 2, inplace = True):
    """
    Extrat the global numax estimate and its uncertainty from the multiple Gaussian fits to the smoothed collapsed ACFs.

    Input:
        cacf_results :: Dictionary containing 'bin_centers', 'fap', and smoothed CACF arrays.
        initial_numax :: an initial numax estimate to guide the actual Gaussian fit
        max_acf_fit_iterations :: the number of iterations to search for an ACF local maximum
        n_sigma_numax_acf :: the number of numax standard deviations around numax to evaluate the integral under the ACF curve
        inplace :: If True, updates input dictionary directly. If False, updates a copy.
    Output:
        The estimate for the averaged nuMax and its correspoding uncertainty and the updated dictionary 
        where each entry contains
        - "fit_numax": ufloat object representing the fitted/estimated numax and error
        - "fit_params": Dict with 'amp', 'numax', 'sigma', 'offset', 'numax_sig'
    """
    results = cacf_results if inplace else copy.deepcopy(cacf_results)

    for param_key, data in results.items():
        bcs = np.asarray(data["bin_centers"])
        scacf = np.asarray(data["cacf_smoothed"])
        fap = np.asarray(data["fap"])

        # Perform Gaussian fit on current parameter combination
        numax, numax_sig, popt = fit_gauss_to_collapsed_ACF(
            smoothed_acf=scacf,
            freq_centers=bcs,
            FAP=fap,
            initial_numax=initial_numax,
            max_acf_fit_iterations=max_acf_fit_iterations,
            n_sigma_numax_acf=n_sigma_numax_acf
        )

        fit_params = {
            "amp": popt[0],
            "numax": popt[1],
            "sigma": popt[2],
            "offset": popt[3],
        }

        # Update sub-dictionary in-place
        data["fit_numax"] = numax
        data["fit_numax_sig"] = numax_sig
        data["fit_params"] = fit_params

    numax_estimates_ACF = [
        data["fit_numax"] 
        for data in results.values() 
        if "fit_numax" in data
    ]

    numax_sig_estimates_ACF = [
        data["fit_numax_sig"] 
        for data in results.values() 
        if "fit_numax_sig" in data
    ]

    numax_ACF_sig = np.average(numax_sig_estimates_ACF)
    tmp_zero = np.where(np.asarray(numax_sig_estimates_ACF) == 0.)[0]
    numax_sig_estimates_ACF = np.asarray(numax_sig_estimates_ACF)
    
    if len(tmp_zero) > 0:
        numax_sig_estimates_ACF[tmp_zero] = numax_ACF_sig
    
    weights = 1.0/(np.array(numax_sig_estimates_ACF)**2)
    numax_ACF = np.average(numax_estimates_ACF,weights=weights)
    numax_ACF_sig = np.min(numax_sig_estimates_ACF)

    return numax_ACF, numax_ACF_sig, results


def fit_gauss_to_collapsed_ACF(smoothed_acf, freq_centers, FAP, initial_numax, max_acf_fit_iterations = 2, n_sigma_numax_acf = 2):
    """
    Fit Gaussian to collapsed ACF:

    Input:
        smoothed_acf :: collapsed and smoothed 1D ACF
        freq_centers :: medians of freq_windows for plotting and fitting

    Output:
        numax :: numax estimate (central value of Gauss) in muHz
    """
    if initial_numax:
        idx = np.argmin(np.abs(freq_centers-initial_numax))
        numax0 = freq_centers[idx]
    else:
        mask = (freq_centers >= 1)
        idx_max = np.argmax(smoothed_acf[mask])
        numax0 = freq_centers[idx_max]

    # Data
    x = freq_centers
    y = smoothed_acf
    
    # Safety check
    valid = np.isfinite(x) & np.isfinite(y)
    x = x[valid]
    y = y[valid]

    FAP_indexes = y >= FAP[valid]
    significant_y = y[FAP_indexes]
    significant_x = x[FAP_indexes]

    if len(FAP_indexes) < 1:
        print(' No CACF values exceeding FAP limits were found.')
        return -1, 1, [0, 0, 1, 0]
    
    # Iteratively maximize integral under identified envelope
    # Can help if program misidentifies numax in first iterations
    # Implemented by Enrico Corsaro, 2026, INAF - Catania
    x_res = x
    y_res = y

    numax_array = np.zeros(max_acf_fit_iterations)
    numax_sig_array = np.zeros(max_acf_fit_iterations)
    numax_err_array = np.zeros(max_acf_fit_iterations)
    integral_acf_array = np.zeros(max_acf_fit_iterations)
    popt_array = np.zeros((max_acf_fit_iterations, 4))

    acf_fit_iteration = 0

    while acf_fit_iteration < max_acf_fit_iterations:
    # We do a "try" here in case fits fails or is underresolved
        try:
        # Initial guesses
            amp0 = 0.8 * np.max(significant_x)
            w0 = (2/3) * numax0 ** (22/25)
            p0s = [amp0, numax0, w0, np.median(y_res)]
            # Bounds
            lower_bounds = [0, np.min(x_res), 0, np.min(y_res)]
            upper_bounds = [amp0*1.5, np.max(x_res), 2*w0, np.max(y_res)]
            popt, pcov = curve_fit(
                gaussian_func_flat,
                x_res,
                y_res,
                p0=p0s,
                bounds=(
                    lower_bounds,
                    upper_bounds
                )
            )
            numax = popt[1]
            numax_sig = np.abs(popt[2])

            # Evaluate a proper interval around numax to compute the integral of the ACF curve
            fit_tmp = np.where((x_res >= numax-n_sigma_numax_acf*numax_sig) & (x_res <= numax+n_sigma_numax_acf*numax_sig))[0]
            if len(fit_tmp) > 0:
                x_fit = x_res[fit_tmp]
                y_fit = y_res[fit_tmp]
            else:
                x_fit = x_res
                y_fit = y_res

            y_int = integrate.trapezoid(y_fit, x_fit)

            numax_array[acf_fit_iteration] = numax
            numax_sig_array[acf_fit_iteration] = numax_sig
            integral_acf_array[acf_fit_iteration] = y_int
            for i, val in enumerate(popt):
                popt_array[acf_fit_iteration, i] = popt[i]

            res_tmp = np.where((x_res < numax-n_sigma_numax_acf*numax_sig) | (x_res > numax+n_sigma_numax_acf*numax_sig))[0]
            x_res = x_res[res_tmp]
            y_res = y_res[res_tmp]

            # Update the value of numax for the next iteration, in case it is present
            numax0_index = np.argmax(y_res)
            numax0 = x_res[numax0_index]

        except (RuntimeError, OptimizeWarning, ValueError) as e:
            print(f'Iteration {acf_fit_iteration} failed due to {type(e).__name__}')
            break

        acf_fit_iteration += 1
    
    # Find the most optimal peak, i.e. the one that maximizes the integral
    if len(integral_acf_array) > 0:
        numax_index = np.argmax(integral_acf_array)
        numax_final = numax_array[numax_index]
        numax_sig_final = numax_sig_array[numax_index]
        popt_final = popt_array[numax_index, :]

        # Check if numax estimate exceeds FAP 
        # -> hard cut, might be too strict
        # if np.any((FAP - popt_final[0]) <= 0):
        #     
        # else:
        #     print('Numax below ACF FAP threshold.')
        #     return ufloat(np.nan, np.nan), [np.nan, np.nan, np.nan, np.nan]
        return numax_final, numax_sig_final, popt_final
    else:
        return -1, 1, [0.0, 0, 1, 0]