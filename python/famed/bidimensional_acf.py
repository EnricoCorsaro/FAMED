# Functions to evaluate the bi-dimensional autocorrelation function on the power spectral density of the star.

import os
import numpy as np
import lightkurve.periodogram as pg
import astropy.units as u
import time as t
import warnings

from scipy.ndimage import median_filter
from numpy.lib.stride_tricks import sliding_window_view
from utils import *
from scipy.optimize import curve_fit
from scipy.optimize import OptimizeWarning
from scipy import integrate
import matplotlib.pyplot as plt

def calculate_relative_power(frequency, power, window_size=100):
    """
    Subtract and normalize PSD by median filter (Viani+ 2019)

    Input:
        frequency :: list of frequencies in muHz
        power :: PSD
    """
    df = np.median(np.diff(frequency))
    wp = int(window_size/df)

    med_filter = median_filter(power, size=wp, mode="reflect")
    rel_power = (power - med_filter)/med_filter

    normalized_pg = pg.Periodogram(
        frequency=frequency * u.uHz, power=rel_power * (1 / u.uHz)
    )

    return normalized_pg, med_filter


def calculate_bidimensional_ACF(frequency, power, acf_params, sliding_window_flag='log_numax'):
    """
    Calculate 2D autocorrelation function:
        Three options are provided:
        1. Linear sliding window (Huber+ 2009, Viania+ 2019):
            This method works ok, but fails at lower frequencies
        2. Logarithmic sliding window (this work):
            This method can give OK results, but is very dependent on tuning bin sizes and width, 
            which complicates things
        3. Other method (Viani+ 2019):
            Use a sliding window where each window slides a distance equal to some fraction of a 
            potential delta_nu at the center of the previous bin.
            Each bin is sized as if a potential delta_nu could fit in it.
        
        ===> For now, method 3 seems to work best.

    Input:
        frequency :: list of frequencies in muHz
        power :: power normalized to relative power

    Output:
        acf :: 2D AutoCorrelation Function
        freq_windows :: binned frequency list
            -> needed for plotting and collapsed ACF.
    """
    
    
    start = t.time()
    # Check flags
    if sliding_window_flag == 'linear':
        # Linear sliding window
        freq_windows, power_windows = linear_sliding_window(
            frequency=frequency,
            power=power
        )
        # Calculate acf for each segment
        if np.max(frequency) > 300:
            # Long cadence data
            acf = batch_fft_acf(power_windows)
        else:
            # Short cadence data
            acf = np.array([abs_acf_linear(seg) for seg in power_windows])
    elif sliding_window_flag == 'log':
        # Log sliding window
        freq_windows, power_windows = log_sliding_window(
            frequency=frequency,
            power=power
        )
        # Calculate acf for each segment
        acf = [abs_acf(seg) for seg in power_windows]
    elif sliding_window_flag == 'log_numax':
        # Special sliding window (Viani et al. 2019)
        # Check if we defined some of the sliding window parameters our selves:
        overlap_scale = acf_params['overlap_scale'] 
        min_num_points = acf_params['min_num_points']
        min_freq = acf_params['min_freq']
        width_factor = acf_params['width_factor']

        # Grab the remaining with binning_parameters function
        freq_windows, power_windows = other_binning(
            frequency=frequency,
            power=power,
            overlap_scale=overlap_scale,
            min_num_points=min_num_points,
            min_freq=min_freq,
            max_freq=None,
            width_factor=width_factor
        )
        # Calculate acf for each segment
        acf = [abs_acf(seg) for seg in power_windows]

    end = t.time()
    print(f' 2D ACF calculation time: {np.round(end-start, 2)} seconds')

    return acf, freq_windows


def get_bins(frequency, min_points=20):
    """Use frequency array to get the optimal geometric windows"""
    f = frequency # frequency array
    df = np.mean(np.diff(frequency)) # Resolution
    # min_points = 20 # minimum number of data points in first bin

     # Define bin centers
    bin_centers = np.geomspace(f[10], f[-10], 1000)

    # Define bin widths
    start_w = min_points * df
    end_w  = (f[-1]-f[0])*0.1
    bin_widths = np.geomspace(start_w, end_w, len(bin_centers))

    return bin_centers, bin_widths


def other_binning_freqs_power(center, width, frequency, power):
    """
    Grab frequency and power values in bins defined with other_binning function.

    Input:
        center :: center of frequency bin
        width :: width of frequency bin
        frequency :: list of frequencies in muHz
        power :: PSD

    Return:
        CoV :: Coefficient of Variation in bin
    """
    lower = center - width / 2
    upper = center + width / 2
    index_bin = np.where((frequency >= lower) & (frequency <= upper))[0]

    # Is bin length zero?
    if len(index_bin) == 0:
        return np.nan

    return frequency[index_bin], power[index_bin]


def other_binning(frequency, power, overlap_scale=2, min_num_points=200, min_freq=100, max_freq=None, width_factor=1):
    """
        Perform sliding window as used for CoV method in Viani+ 2019.
        Basically, around each bin center the bin size will be defined as
        the width of a potential delta_nu.

        Inputs:
            frequency       : frequency array
            power           : power array
            overlap_scale   : control how much overlap there is between bins
                                and therebby the number of bins.
            min_num_points  : minimum number of points in a bin.
            min_freq        : minimum frequency (microHz) for first bin center.

        The function "binning_parameters" returns overlap_scale, min_num_points, min_freq.
    """
    # Define fail-safe width
    df = np.mean(np.diff(frequency))
    width_floor = min_num_points * df

    # Define initial bin center and initial width
    init_bin_center = np.max([frequency[0], min_freq])
    bin_centers = [init_bin_center]
    init_width = np.max([width_factor * 0.267 * bin_centers[0] ** 0.764, width_floor])
    bin_widths = [init_width]

    # While loop generating bins
    if max_freq is None:
        max_freq = frequency[-1]

    while (bin_centers[-1] < max_freq):
        # Define next bin center and append
        next_center = bin_centers[-1] + (width_factor * 0.267 * bin_centers[-1] ** 0.764) / overlap_scale
        bin_centers.append(next_center)

        # Define next bin width and append
        width = np.max([width_factor * 0.267 * next_center**0.764, width_floor])
        bin_widths.append(width)

    # Appending frequency and power values of each bin
    fs = []
    ps = []
    for center, width in zip(bin_centers, bin_widths):
        f, p = other_binning_freqs_power(center, width, frequency, power)
        fs.append(f)
        ps.append(p)

    return fs, ps


def linear_sliding_window(frequency, power):
    """Linear sliding window (Viani+ 2019)"""
    df = np.mean(np.diff(frequency))

    if np.max(frequency) > 300:
        window_size_muHz = 250  # window width
        overlap_muHz = 249  # overlap
    else:
        window_size_muHz = 50  # window width
        overlap_muHz = 40  # overlap

    window_size = int(window_size_muHz / df)
    step = int((window_size_muHz - overlap_muHz) / df)
    if step <= 0:
        step = 10  # failsafe
    freq_windows = sliding_window_view(frequency, window_shape=window_size)[::step]
    power_windows = sliding_window_view(power, window_shape=window_size)[::step].copy()
    return freq_windows, power_windows


def log_sliding_window(frequency, power, overlap_scale=2):
    '''Log sliding window - testing has revealed that log_numax generally performs better'''
    # Define bin centers in log space
    bin_centers, bin_widths = get_bins(frequency=frequency)
    # Lists we append results too
    freq_windows = []
    power_windows = []
    for bin_center, bin_width in zip(bin_centers, bin_widths):
        # Overlap controlled by overlap_scale, here we define mask
        mask = (frequency >= bin_center - bin_width / overlap_scale) & \
                (frequency <= bin_center + bin_width / overlap_scale)
        frequency_window = frequency[mask]
        power_window = power[mask]
        if len(power_window) > 1:
            freq_windows.append(frequency_window)
            power_windows.append(power_window)
    return freq_windows, power_windows


def collapsed_ACF(acf=None, freq_windows=None, sliding_window_flag='log_numax'):
    """
    Collapse 2D ACF into 1D ACF

    Input:
        acf :: 2D ACF
        freq_windows :: binned frequency list

    Output:
        collapsed_acf_numax :: collapsed 1D acf
        freq_centers :: medians of freq_windows for plotting and fitting
    """
    # Collapse acf with mean of each segment
    collapsed_acf = np.array([collapse_segment(seg) for seg in acf])

    # Regularize and take absolute value
    collapsed_acf = collapsed_acf - np.median(collapsed_acf)
    acfs = np.abs(collapsed_acf)
    acfs /= np.max(acfs)

    # Grab frequency as median of each segment
    frequency = np.array([np.median(seg) for seg in freq_windows])
    
    # Smooth ACF (Viani+ 2019)
    unsmoothed_acf = acfs
    if sliding_window_flag == 'linear':
        smoothed_acf = unsmoothed_acf
    else:
        smoothed_acf = [
            smoothing_func(center, frequency, unsmoothed_acf) for center in frequency
        ]
    
    # Regularize smoothed ACF
    smoothed_acf = normalize_0_1(smoothed_acf)
    
    return smoothed_acf, unsmoothed_acf, frequency


def collapse_segment(seg):
    """Collapse segment of total ACF"""
    # Ignore first index which always has ACF = 1
    seg = seg[1:]

    # Check length of segment
    if len(seg) < 1:
        return np.nan
    
    # Normalize by standard deviation in the case of logarithmically spaced bins
    std = np.nanstd(seg, ddof=1)
    if std == 0:
        return np.nan
    
    # Return collapsed acf
    mean = np.nanmean(seg)
    return mean


def numax_estimate_ACF(smoothed_acf=None, freq_centers=None, initial_numax=None, max_acf_fit_iteration=2, n_sigma_numax_acf=2):
    """
    Fit Gaussian to collapsed ACF:

    Input:
        smoothed_acf :: collapsed 1D acf
        freq_centers :: medians of freq_windows for plotting and fitting
        initial_numax :: an initial numax estimate to guide the actual Gaussian fit
        max_acf_fit_iteration :: the number of iterations to search for an ACF local maximum
        n_sigma_numax_acf :: the number of numax standard deviations around numax to evaluate the integral under the ACF curve

    Output:
        numax :: numax estimate (central value of Gaussian) and its corresponding uncertainity in muHz
    """

    if initial_numax:
        # If an initial numax guess is given, do not iterate over multiple local maxima
        idx = np.argmin(np.abs(freq_centers-initial_numax))
        numax0 = freq_centers[idx]
        max_acf_fit_iteration = 1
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

    # We do a "try" here in case fits fails or is underresolved
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", OptimizeWarning)

            x_res = x
            y_res = y

            numax_array = np.zeros(max_acf_fit_iteration)
            numax_sig_array = np.zeros(max_acf_fit_iteration)
            integral_acf_array = np.zeros(max_acf_fit_iteration)

            acf_fit_iteration = 0

            while acf_fit_iteration < max_acf_fit_iteration:
                # Initial guesses
                amp0 = 0.8 * np.max(y_res)
                w0 = (2/3) * numax0 ** (22/25)
                p0s = [amp0, numax0, w0]
                # Bounds
                lower_bounds = [0, np.min(x_res), 0]
                upper_bounds = [amp0*1.5, np.max(x_res), 2*w0]
                popt, pcov = curve_fit(
                    gaussian_func_simple,
                    x_res,
                    y_res,
                    p0=p0s,
                    bounds=(
                        lower_bounds,
                        upper_bounds
                    )
                )

                numax = popt[1]
                numax_sig = popt[2]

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

                res_tmp = np.where((x_res < numax-n_sigma_numax_acf*numax_sig) | (x_res > numax+n_sigma_numax_acf*numax_sig))[0]
                x_res = x_res[res_tmp]
                y_res = y_res[res_tmp]

                # Update the value of numax for the next iteration, in case it is present
                numax0_index = np.argmax(y_res)
                numax0 = x_res[numax0_index]

                acf_fit_iteration += 1

            # Find the most optimal peak, i.e. the one that maximizes the integral
            numax_index = np.argmax(integral_acf_array)
            numax_final = numax_array[numax_index]
            numax_sig_final = numax_sig_array[numax_index]

            return numax_final, numax_sig_final

    except (RuntimeError, OptimizeWarning, ValueError):
        return -1, -1