import numpy as np
import os


def gaussian_func(x, a, x0, sigma, c1, c2, c3):
    """
    Compute Gaussian function with up to quadratic background terms.

    Parameters
    ----------
    x : array
        Array of values at which to evaluate the function.
    a : float
        Height of the Gaussian function.
    x0 : float
        Location of Gaussian function.
    sigma : float
        Width of Gaussian function.
    c1 : float
        Zeroth-order background coefficient.
    c2 : float
        First-order background coefficient.
    c3 : float
        Second-order background coefficient.
    
    Returns
    -------
    array
        Gaussian function
    """
    return a*np.exp(-(x-x0)**2/(2*sigma**2)) + c1 + c2*x + c3*x**2


def gaussian_func_flat(x, a, x0, sigma, c):
    """
    Compute Gaussian function with a flat component included.

    Parameters
    ----------
    x : array
        Array of values at which to evaluate the function.
    a : float
        Height of the Gaussian function.
    x0 : float
        Location of Gaussian function.
    sigma : float
        Width of Gaussian function.
    c1 : float
        Flat constant level.
    
    Returns
    -------
    array
        Gaussian function
    """
    return a*np.exp(-(x-x0)**2/(2*sigma**2)) + c


def gaussian_func_simple(x, a, x0, sigma):
    """
    Compute Gaussian function without any bakground terms.

    Parameters
    ----------
    x : array
        Array of values at which to evaluate the function.
    a : float
        Height of the Gaussian function.
    x0 : float
        Location of Gaussian function.
    sigma : float
        Width of Gaussian function.
    
    Returns
    -------
    array
        Gaussian function
    """
    return a*np.exp(-(x-x0)**2/(2*sigma**2))


def lorentzian_profile(frequency_array,centroid,amplitude,linewidth):
    """
    Evaluates the super-Lorentzian profile for the modeling of an oscillation mode with some given lifetime.
    The function implemented is presented in Corsaro & De Ridder (2014), Eq. (29). 

    Parameters
    ----------
    frequency_array : float array
        The covariates for which the profile has to be evaluated (in uHz)
    centroid : float
        The central frequency representing the asteroseismic mode frequency (in uHz)
    amplitude : float
        Amplitude of the oscillation mode (in ppm)
    linewdith : float
        Linewidth of the oscillation mode (in uHz)
    """

    profile = amplitude*amplitude/(np.pi * linewidth)/(1.0 + (4.0*np.square(frequency_array-centroid)/(linewidth*linewidth)))
     
    return profile


def smooth(x, window_len=11, window='hanning'):
    """
    Smooth the data using a window with requested size.
    
    This method is based on the convolution of a scaled window with the signal.
    The signal is prepared by introducing reflected copies of the signal 
    (with the window size) at both ends so that transient parts are minimized
    in the begining and end part of the output signal.

    Parameters
    ----------
    x : array
        The input signal 
    window_len : int
        The dimension of the smoothing window; should be an odd integer
    window : str
        The type of window from 'flat', 'hanning', 'hamming', 'bartlett', 
        'blackman'. Flat window will produce a moving average smoothing.

    Returns
    -------
    array
        The smoothed signal  
    """
    if x.ndim != 1:
        raise ValueError("smooth only accepts 1 dimension arrays.")
    if x.size < window_len:
        raise ValueError("Input vector needs to be bigger than window size.")
    if window_len<3:
        return x
    if not window in ['flat', 'hanning', 'hamming', 'bartlett', 'blackman']:
        raise ValueError("Window is one of 'flat', 'hanning', 'hamming', 'bartlett', 'blackman'")
    
    s=np.r_[x[window_len-1:0:-1],x,x[-2:-window_len-1:-1]]
    
    if window == 'flat': #moving average
        w=np.ones(window_len,'d')
    else:
        w=eval('np.'+window+'(window_len)')

    y=np.convolve(w/w.sum(),s,mode='valid')
    
    return y[window_len//2:-window_len//2+1]


def closest(val,arr,index=False):
    """
    Find either the closest value or index of closest value in an array.

    Parameters
    ----------
    arr : array
        Array to find the closest value in.
    val : float or int
        Input value to find the closest array value to.
    index : bool, default: False
        If True, return the index of the closest value instead of the value.

    Returns
    -------
    float or int
        If `index=False`, this is the closest value
    int
        If `index=True`, returns the index of the closest value isntead,
    """
    idx = np.argmin(np.abs(arr-val))
    if index:
        return idx
    else:
        return arr[idx]


def batch_fft_acf(power_windows):
    """
    Autocorrelation by means of FFT.
    Suitable for SC data if sliding_window is linear.

    Input:
        power_windows :: list of binned windows (sliding)

    Output:
        abs(acf) :: absolute 2D autocorrelation function
    """

    _, n_points = power_windows.shape
    nfft = 1 << (2 * n_points - 1).bit_length()
    power_windows -= np.mean(power_windows, axis=1, keepdims=True)

    fft = np.fft.rfft(power_windows, n=nfft, axis=1)
    psd = np.abs(fft) ** 2
    acf = np.fft.irfft(psd, n=nfft, axis=1)
    acf = acf[:, :n_points]
    acf /= np.max(acf, axis=1, keepdims=True)

    return abs(acf)


def abs_acf(x):
    """
    Autocorrelation by means of np.correlate(x,x).
    Normalization tailored to log sliding windows

    Input:
        x :: PSD values

    Output:
        np.abs(corr) * scaling :: normalized absolute autocorrelation
    """

    # Subtract mean
    x -= np.mean(x)  

    # Perform ACF on segment (x)
    corr = np.correlate(x, x, mode="full")
    corr = corr[corr.size // 2 :]  # grab only the positive lags
    
    scaling = np.var(x) / np.sqrt(len(x))

    return np.abs(corr) * scaling


def abs_acf_linear(x):
    """
    Autocorrelation by means of np.correlate(x,x).
    Normalization is different when we are using a linear sliding window.

    Input:
        x :: PSD values

    Output:
        np.abs(corr / np.max(corr)) :: normalized absolute autocorrelation
    """

    # Subtract mean
    x -= np.mean(x)  

    # Perform ACF on segment (x)
    corr = np.correlate(x, x, mode="full")
    corr = corr[corr.size // 2 :]  # grab only the positive lags

    return np.abs(corr / np.max(corr))


def smoothing_func(center, bin_centers, ordinate, range_scaling=5):
    """
    Smoothing function as described in Viani et al. (2018).
    Spectrum is smoothed as medium of bins with 
    size equal to width of potential numax envelope.

    Inputs:
        center          : center of bin in muHz
        bin_centers     : list of our bin centers
        ordinate        : Dependent variable array for which the smoothing is required
        
    Output:
        smoothed_val    : smoothed val in bin
    """

    width = 0.66 * center**0.88 # Smooth with FWHM of oscillation envelope
    # width = 0.267 * center**0.764
    lower = center - width / range_scaling
    upper = center + width / range_scaling
    indices = np.where((bin_centers >= lower) & (bin_centers <= upper))[0]

    if len(indices) > 0 and np.sum(~np.isnan(ordinate[indices])) > 0:
        smoothed_val = np.nanmean(ordinate[indices])
    else:
        smoothed_val = np.nan
    return smoothed_val


def normalize_0_1(x):
    x = np.asarray(x)
    xmin = np.nanmin(x)
    xmax = np.nanmax(x)
    return (x - xmin) / (xmax - xmin)