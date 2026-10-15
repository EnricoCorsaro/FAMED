# Functions for binning spectrum and calculating CoV values
# Also smoothing the CoV values
# Finally also calcuing weighted mean for numax estimate (Viani et al. 2018)

import numpy as np
import warnings
import json
import itertools
from .utils import *
from scipy.optimize import curve_fit
from scipy.optimize import OptimizeWarning
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt


def log_numax_binning(frequency, power, min_freq = 100, max_freq = None, overlap_scales = 6, width_factors = 1):
    """
        Perform sliding window as used for CoV method in Viani+ 2019.
        Basically, around each bin center the bin size will be defined as
        the width a potential delta_nu.

        Parameters:
            frequency       :   frequency array
            power           :   power array
            min_num_points  :   minimum number of points in a bin.
            min_freq        :   minimum frequency (microHz) for first bin center.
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


def calculate_CoVs(frequency, power, overlap_scales = 6, width_factors = 1, min_freq = 100, max_freq = None, inplace = False):
    """
    Calculate Coefficient of Variation (CoV) for each frequency bin window across 
    all parameter combinations in binning_results.

    Parameters:
    -----------
    binning_results : 
        Dictionary keyed by (overlap_scale, width_factor) containing - obtained from "log_numax_binning":
        - "bin_centers": 1D array of bin center frequencies
        - "freq_windows": List of 1D frequency arrays per bin
        - "power_windows": List of 1D power arrays per bin
    inplace : bool
        If True, updates input dictionary directly. If False, returns a new dict.

    Returns:
    --------
        Dictionary where each entry contains:
        - "bin_centers": 1D array of frequency bin centers
        - "power_windows": Original power windows
        - "cov": 1D array of CoV values corresponding to each bin center
    """

    binning_results = log_numax_binning(
        frequency       = frequency, 
        power           = power,
        min_freq        = min_freq,
        max_freq        = max_freq,
        overlap_scales  = overlap_scales,
        width_factors   = width_factors
    )

    results = binning_results if inplace else {k: v.copy() for k, v in binning_results.items()}

    for param_key, data in results.items():
        power_windows = data["power_windows"]
        
        # Calculate CoV scalar for each power window
        cov_values = np.array([calculate_CoV(pw) for pw in power_windows])

        # Store CoV array in the dictionary
        data["cov"] = cov_values
    return results


def calculate_CoV(power_window):
    """
    Calculate CoV per bin as standard deviation / mean.
    Bin defined by center and width with closed left ends and open right ends.

    Parameters:
        power_window : the PSD falling within a bin

    Return:
        CoV : Coefficient of Variation in bin
    """
   
    # -----------------------
    # Fail safes
    # -----------------------

    # Is bin length zero?
    if len(power_window) == 0:
        CoV = 1.
        return CoV

    # Is bin power atleast length 1?
    if len(power_window) <= 1:
        CoV = 1.
        return CoV

    # Compute mean
    mean = np.mean(power_window)

    # Is mean finite and non-zero?
    if not np.isfinite(mean) or mean == 0:
        CoV = 1.
        return CoV

    # Compute SD
    std = np.std(power_window, ddof=1)

    # is SD finite?
    if not np.isfinite(std):
        CoV = 1.
        return CoV

    # Then we calculate CoV
    CoV = std / mean

    return CoV


def smoothing_func(bin_centers, CoVs, smoothing_factors = 5.0):
    """
    Smooth CoV values with FWHM of potential oscillation envelope.
    
    Parameters:
        bin_centers         :   1D array with centers of bins
        CoVs                :   1D array of CoV values
        smoothing_factors   :   list of smoothing factors; multiplicative factor to FWHM.

    Returns:
        Dict mapping each smoothing_factor float -> 1D smoothed CoV array.
    """
    bin_centers = np.asarray(bin_centers)
    CoVs = np.asarray(CoVs)

    factors = (
        [float(smoothing_factors)]
        if isinstance(smoothing_factors, (int, float))
        else [float(s) for s in smoothing_factors]
    )

    bin_widths = 0.66 * (bin_centers ** 0.88)
    smoothed_results = {}

    for factor in factors:
        smoothed = np.empty_like(CoVs)
        
        # Total window width = factor * bin_widths -> half_width = (factor * bin_widths) / 2.0
        half_widths = (factor * bin_widths) / 2.0

        lowers = bin_centers - half_widths
        uppers = bin_centers + half_widths

        # Binary search window bounds
        idx_starts = np.searchsorted(bin_centers, lowers, side="left")
        idx_ends = np.searchsorted(bin_centers, uppers, side="right")

        for i, (start, end) in enumerate(zip(idx_starts, idx_ends)):
            if start < end:
                smoothed[i] = np.nanmean(CoVs[start:end])
            else:
                smoothed[i] = np.nan

        smoothed_results[factor] = smoothed

    return smoothed_results


def smooth_CoVs(cov_results, smoothing_factors):
    """
    Applies frequency-dependent smoothing to CoV curves across all smoothing factors.

    Parameters:
    -----------
    cov_results : 
        Dictionary keyed by (overlap_scale, width_factor) containing 'bin_centers' and 'cov'.
    smoothing_factors : list
        List of smoothing factors to explore.

    Returns:
    --------
        Dictionary keyed by (overlap_scale, width_factor, smoothing_factor) containing:
        - "bin_centers": 1D array of frequency bin centers
        - "cov": Raw 1D CoV array
        - "cov_smoothed": Smoothed 1D CoV array
        - "cov_norm_smoothed": Min-max normalized smoothed CoV array [0, 1]
    """
    results = {}

    for (scale, width_factor), data in cov_results.items():
        bin_centers = np.asarray(data["bin_centers"])
        cov_raw = np.asarray(data["cov"])

        # Replace bad CoV values, exceeding upper limit for solar-like oscillation amplitudes, with a flat level not affecting the smoothing.
        upper_CoV_limit = 2.69*bin_centers**0.154
        tmp_bad_cov = np.where(cov_raw >= upper_CoV_limit)[0]
        if len(tmp_bad_cov) > 0:
            cov_raw[tmp_bad_cov] = 1.0

        # Compute smoothed CoVs for all requested smoothing factors
        smoothed_by_factor = smoothing_func(
            bin_centers=bin_centers,
            CoVs=cov_raw,
            smoothing_factors=smoothing_factors
        )

        # Store entries indexed by the full 3-parameter key
        for smooth_factor, cov_smoothed in smoothed_by_factor.items():
            full_key = (scale, width_factor, smooth_factor)
            results[full_key] = {
                "bin_centers": bin_centers,
                "cov": cov_raw,
                "cov_smoothed": cov_smoothed
            }

    return results


def evaluate_FAPs(CoV_results, lc_length, filepath = "data/COV_FAP_fit_coefficients_99perc.txt"):
    """
    Evaluates the FAP curve y(x) = - (a/np.pi) * np.arctan(b * (x - c)) + d + a / 2
    by reading fitted surface parameters from a JSON/text file, and updates 
    each sub-dictionary in CoV_results with a 'fap' entry.

    Parameters:
    -----------
    CoV_results : dict
        Dictionary keyed by (overlap_scale, width_factor, smoothing_factor) 
        or (overlap_scale, width_factor), where each entry contains 'bin_centers'.
    lc_lenngth : float
        Timeseries length in days.
    filepath : str
        Path to the saved surface fit text/JSON file.

    Returns:
    --------
    Dict[Tuple[float, ...], dict]
        The updated CoV_results dictionary containing the 'fap' curve in each entry.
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

    for key, data in CoV_results.items():
        # Extract width_factor from key tuple: (overlap_scale, width_factor, [smoothing_factor])
        width_factor = float(key[1])

        # Evaluate 2D surface polynomial for this width_factor if not already in cache
        if width_factor not in param_cache:
            params = {}
            for p in ["a", "b", "c", "d"]:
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
        a, b, c, d = params["a"], params["b"], params["c"], params["d"]
        fap = - (a/np.pi) * np.arctan(b * (x_arr - c)) + d + a / 2

        # Update dictionary entry in-place
        data["fap"] = fap

    return CoV_results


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


def numax_estimate_CoV(CoV_results, initial_numax = None, inplace = True):
    """
    Fit for numax estimates across all parameter combinations in cov_results.

    Parameters:
    -----------
    CoV_results : 
        Dictionary keyed by (overlap_scale, width_factor, smoothing_factor) 
        containing 'bin_centers' and 'cov_smoothed'.
    initial_numax : float, optional
        Initial estimate for numax. If None, computes initial estimates using 
        get_initial_numax(cov_results).
    inplace : bool
        If True, updates input dictionary directly. If False, operates on a copy.

    Returns:
    --------
        The estimate for the averaged nuMax and its correspoding uncertainty and the updated dictionary 
        where each entry contains:
        - "fit_numax": ufloat object representing the fitted/estimated numax and error
        - "fit_params": Dict with 'amp', 'sigma', 'numax', 'numax_err'
    """
    results = CoV_results if inplace else copy.deepcopy(CoV_results)

    # Determine initial guesses for each entry
    if initial_numax is None:
        numax_inits = get_initial_numax(results)
    else:
        numax_inits = initial_numax

    for param_key, data in results.items():
        bcs = np.asarray(data["bin_centers"])
        scov = np.asarray(data["cov_smoothed"])

        # Retrieve initial guess for this specific parameter key
        numax_init = numax_inits.get(param_key, np.nan) if isinstance(numax_inits, dict) else numax_inits

        # Handle NaN initial guess
        if np.isnan(numax_init) or numax_init is None:
            data["fit_numax"] = -1
            data["fit_numax_sig"] = 1
            data["fit_params"] = {
                "amp": 0,
                "numax": 0,
                "sigma": 1,
                "offset": 0
            }
            continue

        # Define frequency window around initial numax
        width = 0.66 * (numax_init ** 0.88)
        lower = numax_init - width
        upper = numax_init + width
        indices = np.where((bcs >= lower) & (bcs <= upper))[0]

        # Check if window contains valid data
        if len(indices) == 0:
            data["fit_numax"] = -1
            data["fit_numax_sig"] = 1
            data["fit_params"] = {
                "amp": 0,
                "numax": 0,
                "sigma": 1,
                "offset": 0
            }
            continue

        # Attempt fit
        numax, numax_sig, popt, successful_fit = fit_gauss_to_CoV(
            bcs[indices],
            scov[indices],
            numax_init
        )

        if successful_fit and popt is not None:
            data["fit_numax"] = numax
            data["fit_numax_sig"] = numax_sig
            data["fit_params"] = {
                "amp": popt[0],
                "numax": popt[1],
                "sigma": popt[2],
                "offset": popt[3]
            }

        # Fallback method (Viani+ 2019): Weighted sum of powers
        else:
            numerator = np.nansum(bcs[indices] * scov[indices])
            denominator = np.nansum(scov[indices])

            if denominator == 0 or np.isnan(denominator) or denominator is None:
                data["fit_numax"] = -1
                data["fit_numax_sig"] = 1
            else:
                numax_estimate = numerator / denominator
                numax_sig_estimate = np.abs(np.nanstd(bcs[indices], ddof=1))
                data["fit_numax"] = numax_estimate
                data["fit_numax_sig"] = numax_sig_estimate

            data["fit_params"] = {
                "amp": 0,
                "numax": 0,
                "sigma": 1,
                "offset": 0
            }

    numax_estimates_CoV = [
        data["fit_numax"] 
        for data in results.values() 
        if "fit_numax" in data
    ]

    numax_sig_estimates_CoV = [
        data["fit_numax_sig"] 
        for data in results.values() 
        if "fit_numax_sig" in data
    ]

    weights = 1.0/(np.array(numax_sig_estimates_CoV)**2)
    numax_CoV = np.average(numax_estimates_CoV,weights=weights)
    #numax_CoV_sig = np.average(numax_sig_estimates_CoV)
    #numax_CoV_sig = np.sqrt(np.sum(np.asarray(numax_sig_estimates_CoV)**2))/np.sqrt(len(numax_sig_estimates_CoV))
    numax_CoV_sig = np.min(numax_sig_estimates_CoV)

    return numax_CoV, numax_CoV_sig, results


def get_initial_numax(CoV_results):
    """
    Determine which bin center should serve as initial numax guess for each 
    parameter combination in CoV_results.

    Parameters:
    -----------
    CoV_results : 
        Dictionary keyed by parameter tuples containing 'bin_centers', 'cov',
        'cov_smoothed', and 'fap'.

    Returns:
    --------
        Dictionary mapping each parameter key to its initial numax estimate (in microHz).
    """
    numax_inits = {}

    for param_key, data in CoV_results.items():
        bcs = np.asarray(data["bin_centers"])
        cov = np.asarray(data["cov"])
        scov = np.asarray(data["cov_smoothed"])

        # Check if FAP exists in dictionary entry
        if "fap" in data and data["fap"] is not None:
            fap = np.asarray(data["fap"])
            fap_mask = cov > fap
        else:
            # Fallback if no FAP filter applied: treat all bins as valid candidates
            fap_mask = np.ones_like(cov, dtype=bool)

        # In case no points exceed the FAP threshold
        if not np.any(fap_mask):
            numax_inits[param_key] = np.nan
            continue

        # Upper detection threshold to avoid spurious peaks
        upper_limit = 2.69 * (bcs ** 0.154)
        spurious_mask = fap_mask & (cov < upper_limit)

        # Define final mask
        final_mask = spurious_mask if np.any(spurious_mask) else fap_mask
        final_bcs = bcs[final_mask]
        valid_scov = scov[final_mask]

        # Find frequency corresponding to max smoothed CoV within valid range
        if len(valid_scov) > 0:
            best_idx = np.argmax(valid_scov)
            numax_inits[param_key] = float(final_bcs[best_idx])
        else:
            numax_inits[param_key] = np.nan

    return numax_inits


def fit_gauss_to_CoV(x, y, numax_init, window=500):
    """
        Fit Gaussian to CoV spectrum if initial guess is specified

        Inputs:
            x           : x values (frequencies)
            y           : y values (CoV)
            numax_init  : initial numax guess
            window      : in case fits fails we take numax as most significant 
                            peak in window around numax_init
        
        Outputs:
            numax           : numax estimate from fitting
            popt            : fit values
            successful_fit  : flag indicating if fit was successful
    """

    successful_fit = False # Flag to check if fit was good
    # We do a "try" here in case fits fails or is underresolved
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", OptimizeWarning)

        # Safety check
        valid = np.isfinite(x) & np.isfinite(y)
        x = x[valid]
        y = y[valid]

        # Initial guesses
        amp0 = np.max(y)
        w0 = 0.66*numax_init**0.88 
        p0s = [amp0, numax_init, w0, 1.0]

        # Bounds
        lower_bounds = [0, numax_init*0.8, w0*0.2, 0.5]
        upper_bounds = [max(y)*1.05, numax_init*1.2, w0*1.8, 1.5]

        # Fit
        popt, pcov = curve_fit(
            gaussian_func_flat,
            x,
            y,
            p0=p0s,
            bounds=(lower_bounds, upper_bounds),
        )

        successful_fit = True
        numax_final = popt[1]
        numax_sig_final = np.abs(popt[2])

        return numax_final, numax_sig_final, popt, successful_fit

    except (RuntimeError, OptimizeWarning, ValueError) as e:
        # If fit fails return numax as location of highest peak in a region around numax_init
        print(f'Gaussian fit for CoV method failed because of {e}, falling back to location of maximum CoV.')
        w0 = 0.66 * numax_init ** 0.88
        window = 4 * w0
        mask = (x >= numax_init - window) & (x <= numax_init + window)
        return x[mask][np.argmax(y[mask])], 0.0, [0.0, 0, 1, 0], successful_fit


