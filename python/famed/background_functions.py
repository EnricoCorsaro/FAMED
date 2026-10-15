 # Python suite for execution and output handling of the Background code extension of DIAMONDS.
import numpy as np, matplotlib.pyplot as plt, glob, os
import subprocess
import pathlib
import matplotlib as mpl
from colorama import init as colorama_init
from colorama import Fore
from colorama import Style

from scipy.interpolate import interp1d
from scipy.optimize import curve_fit
from scipy.ndimage import gaussian_filter
from matplotlib.backends.backend_pdf import PdfPages
from astropy.timeseries import LombScargle
from astropy.io import fits

from . import asteroseismic_functions as astero
from .utils import *

pi=np.pi
prefix = 'background_'

__all__ = ['read_light_curve',
           'compute_lomb_scargle',
           'compute_mean_lomb_scargle',
           'compute_dnu_acf',
           'compute_amax',
           'get_working_paths',
           'get_prior_parameters',
           'get_background_data',
           'get_background_name',
           'get_background_params',
           'prepare_background_data',
           'prepare_prior_distribution',
           'print_background_params',
           'background_function',
           'background_plot',
           'background_mpd',
           'single_parameter_evolution',
           'parameter_evolution',
           'set_background_priors',
           'improve_priors',
           'extract_priors_nogaussian']


def read_light_curve(catalog_id, star_id, light_curve_dir = None, print_on_screen = True):
    """
    Routine to read an input light curve data file. The input file can be in one of the formats:
    csv, fits, txt

    """
    if light_curve_dir == None:
        root_dir = '../..'
        local_path = str(np.loadtxt(root_path + '/build/localPath.txt',dtype='str'))
        light_curve_dir = local_path + '/data/lightcurves/'

    all_files = os.listdir(light_curve_dir)
    filtered_files = list(filter(lambda x : star_id in x, all_files))
    flag_lightcurve = False

    length = -99.0

    if len(filtered_files) > 0:
        flag_lightcurve = True
        light_curve_filename = filtered_files[0]

        file_extension = pathlib.Path(light_curve_filename).suffix

        accepted_file_extension = ['.txt','.csv','.fits']
        
        if file_extension not in accepted_file_extension:
            raise Exception (f" {Fore.LIGHTRED_EX}Invalid file format, choose one in {', '.join(accepted_file_extension)}{Style.RESET_ALL}")

        if (file_extension == '.txt'):
            time, flux = np.loadtxt(light_curve_dir + '/' + light_curve_filename,unpack=True)

        if (file_extension == '.csv'):
            time, flux = np.loadtxt(light_curve_dir + '/' + light_curve_filename,delimiter=',',usecols=(0,1),unpack=True)

        if (file_extension == '.fits'):
            # Assume Light curves were preparated with KADACS (two-column format with time in days and flux in ppm)
            data = fits.open(light_curve_dir + '/' + light_curve_filename)[0].data.T
            time = data[0]
            flux = data[1]

        # Force a specific time length
        #tmp = np.where(time-time[0] <= 365.)[0]
        #tmp = np.where(time-time[0] <= 90.)[0]
        #tmp = np.where(time-time[0] <= 30.)[0]
        #time = time[tmp]
        #flux = flux[tmp]
        length = time[len(time)-1]-time[0]

        if print_on_screen:
            print(f" The lightcurve spans a total of {Fore.LIGHTCYAN_EX}{length:.1f}{Style.RESET_ALL} days.\n")

        # MAST lightcurve format
#        with light_curve_filename as f :
#            hdul = fits.open (f)
#            hdu = hdul[1]
#            time = np.array (hdu.data['TIME'])
#            flux = np.array (hdu.data['PDCSAP_FLUX'])
#            mask = ~(np.isnan (time) | np.isnan (flux))
#            time = time[mask]
#            flux = flux[mask]
#            hdul.close ()
#            flux = flux - np.mean (flux)
#            flux[np.isnan (flux)] = 0
    else:
        print(f"{Fore.LIGHTRED_EX} There seems to be no lightcurve file for the requested star.{Style.RESET_ALL}")
        time = []
        flux = []
    
    return time, flux, flag_lightcurve, length


def compute_lomb_scargle(t, s, freq=None, renormalise=False, normalisation='psd', return_frequency_vector=False, method="fast"): 
    """
    Adapted from star-privateer by Sylvain Breton.
    Computes a Lomb Scargle power spectrum for a given timeseries.
    Default normalisation follows the "standard" normalisation described in astropy documentation.

    :param t: ndarray
    Timestamp array, in days.

    :param s: ndarray
    Flux variations of the light curve

    :param freq: ndarray
    Frequency array on which to compute the power vector. If not provided,
    the function will compute the frequency array assuming a uniform sampling
    through "numpy.fft.rfftfreq".

    :param normalisation: str
    Normalisation choice, `standard`, `psd` correspond
    to the `astropy` implementation. `snr` corresponds
    to the `psd` normalisation divided by a mean spectrum
    value computed as the spectrum median value divided by 
    `(8/9)**3`. Optional, default `snr`. 

    :param return_frequency_vector: bool 
    If set to ``True``, the frequency vector (in Hz) will
    be returned instead of the period vector. Optional, default
    ``False``.

    :param method: str
    Method to compute Lomb-Scargle. See astropy.timeseries.LombScargle.
    Optional, default ``"fast"``.

    Returns
    -------
    tuple
    Tuple of array with periods (in days) or frequency (in microHz) and Lomb-Scargle
    power density spectrum (in ppm^2/microHz). 
    """
    accepted_normalisation  = ["standard", "psd", "snr_flat"]
    if normalisation not in accepted_normalisation :
        raise Exception ("Unknown requested normalisation, choose one in {}".format (accepted_normalisation))
    
    ps = LombScargle(t*86400, s, center_data=False, fit_mean=True)

    if freq is None :
        dt = np.median (np.diff (t))*86400
        freq = np.fft.rfftfreq (t.size, dt)
    
    periods = 1 / (86400 * freq[freq!=0])
    
    # Removing the zero-frequency point
    # which seems problematic for "fast" method.
    
    freq = freq[freq!=0]
    if return_frequency_vector:
        x = freq
    else:
        x = periods

    if normalisation=="standard":
        ls = ps.power(freq, normalization='standard', method=method)
    else:
        ls = ps.power(freq, normalization='psd', method=method)
    
    # Complementary normalisation to have an actual
    # power spectral density.
    # With this formulation, integrating the PSD
    # over the frequency should give a value equal
    # to the variance of the time series.
    ls = ls * 2 * (t[-1]-t[0])*86400 / (1e6*t.size)
    
    if normalisation=="snr_flat" :
        ls = ls*(8/9)**3 / np.median (ls)
    if renormalise :
        ls = ls / np.amax (ls)
    return x*1.e6, ls


def compute_mean_lomb_scargle(time, flux, lc_chunk_length=90.):
    """
    Author: Sylvain Breton
    email: sylvain.breton@inaf.it
    Created: 22 Nov 2024
    INAF-OACT

    Compute mean PSD of a light curve, by subdividing it
    into chunks of equal length. The light curve sampling
    is assumed to be regular.
   
    Parameters
    ----------
    param time: ndarray
    Input time vector in days
   
    param flux: ndarray
    Input flux of the light curve in ppm
     
    param lc_chunk_length: float
    Length of the chunks in days.
    Optional, default 90
     
    Returns
    -------
    tuple of arrays
    A tuple with frequency and power spectral density
    vectors.
    """
    dt = np.median (np.diff(time))
    size_chunk = int(lc_chunk_length / dt)
    n_chunk = time.size // size_chunk
   
    # Removing the final points of the time series
    # to have the length being a multiple of n_chunk
    # and reshaping
    time = time[:size_chunk*n_chunk].reshape((n_chunk, size_chunk))
    flux = flux[:size_chunk*n_chunk].reshape((n_chunk, size_chunk))
   
    # Initialising with first chunk
    freq, psd = compute_lomb_scargle (time[0], flux[0],
                                         return_frequency_vector=True,
                                         normalisation="psd")
    for t_chunk, f_chunk in zip (time, flux) :
        _, aux = compute_lomb_scargle (t_chunk, f_chunk,
                                          return_frequency_vector=True,
                                          normalisation="psd")
        psd += aux
    psd /= n_chunk
    return freq, psd, n_chunk*1.0


def compute_dnu_acf(freq,psd,numax,sigma_envelope,psd_range_width,upper_dnu_range_fraction=1.3,
                    lower_dnu_range_fraction=0.7,dnu_fraction_psd_smoothing_acf=10.0):
    """
    This function computes the ACF**2 of the power spectral density (PSD) of the star around the region
    containing the solar-like oscillation envelope. The function returns an estimate of the large
    frequency separation and its uncertainty as obtained from a Gaussian fit to the ACF**2 of the 
    smoothed PSD.

    Parameters
    ----------
    numax : float
        The input frequency of maximum oscillation power used to evaluate an estimate of the large frequency separation
    sigma_envelope : float
        The standard deviation of the Gaussian envelope used to fit the region of the solar-like oscillations
    psd_range_width : float
        The extension of the region centered around numax (in frequency units) where the ACF has to be applied
    upper_dnu_range_fraction : float
        A multiplication factor (>1) for Dnu to set the upper limit of the Dnu search range
    lower_dnu_range_fraction : float
        A multiplication factor (<1) for Dnu to set the lower limit of the Dnu search range
    dnu_fraction_psd_smoothing_acf : float
        A number Dnu has to be divided for to evaluate the smoothing of the PSD. 

    Returns
    -------
    coeff : array
        The array containing the parameter estimates of the Gaussian fit performed on the ACF**2
    err : array
        The corresponding uncertainties estimated for the parameters in coeff
    best_dnu : float
        The value of Dnu estimated from the maximum of the ACF**2
    interpolated_dnu : array
        Interpolated array of the large frequency separation values. Used primarily for plotting.
    interpolated_acf : array
        Interpolated array of the ACF**2 of the smoothed PSD. Used primarily for plottoing.
    """
    
    dnu_guess = astero.compute_dnu_scaling(numax)

    lower_bound = numax-psd_range_width 
    upper_bound = numax+psd_range_width 

    tmp_osc = np.where((freq > lower_bound) & (freq < upper_bound))[0]
    psd_osc = psd[tmp_osc]
    freq_osc = freq[tmp_osc]

    max_dnu = dnu_guess*upper_dnu_range_fraction
    min_dnu = dnu_guess*lower_dnu_range_fraction

    freqbin = np.median(np.diff(freq))
    dnu_range_bins = np.round((max_dnu-min_dnu)/freqbin) + 1
    bottom_dnu_bins = np.round(min_dnu/freqbin)
    lag = np.arange(dnu_range_bins, dtype='int') + bottom_dnu_bins
    lag = lag.astype(int)
    
    if np.ceil(np.max(lag)) > len(psd_osc):
        tmp_lag = np.where(lag < len(psd_osc))[0]
        lag = lag[tmp_lag]

    width = int(np.round((dnu_guess/dnu_fraction_psd_smoothing_acf)/freqbin))
    if width % 2 == 0: width += 1
    psd_smth = smooth(psd,window_len=width,window='flat')
    psd_osc_smth = psd_smth[tmp_osc]
    temp = psd_osc_smth-np.mean(psd_osc_smth)
    norm = np.sum(temp**2)

    result = np.correlate(psd_osc_smth,psd_osc_smth, mode='full')/norm
    result = result[len(result)//2:][lag]
    result = result - np.min(result)

    n_interpol = 1001
    interpolated_dnu = np.arange(n_interpol)/(n_interpol-1)*(max_dnu - min_dnu) + min_dnu
    interpolated_acf = interp1d(lag*freqbin,result,'cubic',fill_value='extrapolate',bounds_error=False)(interpolated_dnu)
 
    x = interpolated_dnu
    y = interpolated_acf**2

    best_acf = np.max(y)
    max_index = np.argmax(y)
    best_dnu = interpolated_dnu[max_index]

    # Bounds
    lower_bounds = [0, best_dnu*0.8, dnu_guess*0.001, -np.inf, -np.inf, -np.inf]
    upper_bounds = [max(y)*1.05, best_dnu*1.2, dnu_guess*0.3, np.inf, np.inf, np.inf]
    
    coeff,cov = curve_fit(gaussian_func, x, y, p0=[max(y), best_dnu, dnu_guess/10, 0, 0, 0], bounds=(lower_bounds, upper_bounds))
    err = np.sqrt(np.diag(cov))

    return coeff, err, best_dnu, interpolated_dnu, interpolated_acf


def compute_amax(catalog_id,star_id,freq,psd,numax,dnu,sdv,nyquist,subdir, c=3.04, root_path=None):
    """
    Evaluate the amplitude of oscillation in the position of the maximum oscillation power (nu_max) using the
    recipie adopted in Kjeldsen et al. 2005, 2008. 
    """
    data_dir,_,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    model_name = get_background_name(catalog_id,star_id,results_dir)
    params, _, _ = get_background_params(catalog_id,star_id,results_dir)
    bg, _, _, _, _, _, _, _, _, _ = background_function(params,freq,nyquist,model_name)

    # Coefficient for the number of modes per radial mode. 
    #c = 3.04 for Kepler observations
    # c = 4.09 for RV observations
    tmp_range = np.where((freq < numax+(dnu*5)) & (freq > numax-(dnu*5)))[0]

    freq = freq[tmp_range]
    psd = psd[tmp_range]
    bg = bg[tmp_range]
 
    psd_nobkg = psd/bg
    freqbin = np.median(np.diff(freq))
    sigma = (dnu*4/(2*np.sqrt(2*np.log(2))))/freqbin
    psd_smooth = gaussian_filter(psd_nobkg,sigma,mode='nearest')

    psd_smooth = psd_smooth*bg - bg
    tmp_zero = np.where(psd_smooth < 0.0)[0]
 
    if len(tmp_zero) >= 1:
        psd_smooth[tmp_zero] = 0.0

    amp_final = np.sqrt(psd_smooth * dnu/c)

    tmp = np.where((freq >= (numax - sdv)) & (freq <= (numax + sdv)))[0]
    tmp_numax = np.where(freq >= numax)[0]
    amp_max = amp_final[np.min(tmp_numax)]

    freq_amp_min_sig = freq[np.min(tmp)]
    freq_amp_max_sig = freq[np.max(tmp)]
    amp_max_low = amp_final[np.min(tmp)]
    amp_max_high = amp_final[np.max(tmp)]
    amp_max_diff1 = np.abs(amp_max - amp_max_low)
    amp_max_diff2 = np.abs(amp_max - amp_max_high)
    amp_max_sig = max([amp_max_diff1,amp_max_diff2])

    return amp_max, amp_max_sig, freq, amp_final, freq_amp_min_sig, freq_amp_max_sig

def get_working_paths(catalog_id,star_id,subdir,root_path=None):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 1 June 2021
    INAF-OACT

    This method sets the working directories to locate the input data files and output files from the fit
    with DIAMONDS.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param root_path: optional root path where the actual results are located, in case this is different
    than the default location of the python script (under Background/results/python/)
    :type root_path: str

    :param subdir: the output sub-directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    """

    if root_path == None:
        root_path = '../..'
        local_path = str(np.loadtxt(root_path + '/build/localPath.txt',dtype='str'))
    else:
        local_path = str(root_path) + '/Background/'

    data_dir = local_path + 'data/' 
    star_dir = local_path + 'results/' + catalog_id + star_id + '/'
    results_dir = star_dir + subdir + '/'

    if not os.path.isdir(star_dir):
        os.mkdir(star_dir)

    if not os.path.isdir(results_dir):
        os.mkdir(results_dir)

    return data_dir,star_dir,results_dir,local_path


def get_prior_parameters(results_dir):
    """
    Author: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 5 Aug 2024
    INAF-OACT

    This method reads the file containing the prior hyper parameters and provides as output
    arrays containing the hyper parameters for each free parameter, the corresponding prior type,
    and the resulting density (in log) of the prior distribution.

    :param results_dir: the full path of the folder where the file of the prior hyper-parameters is stored
    :type parameters: string

    Note: the prior type can be 0 = Uniform, 1 = Normal, 2 = Super Gaussian, 3 = Grid Uniform. This is set to 0 by default.
    """
    
    if not os.path.isfile(results_dir + prefix + 'hyperParameters.txt'):
        hyperpar1, hyperpar2 = np.loadtxt(results_dir + prefix + 'hyperParametersUniform.txt',unpack=True,comments='#',usecols=(0,1))
        n_param = hyperpar1.size
        hyperpar3 = np.zeros(hyperpar1.size)
        hyperpar4 = np.zeros(hyperpar1.size)
        prior_type = np.zeros(n_param)
    else:
        hyperpar1, hyperpar2, hyperpar3, hyperpar4, prior_type = np.loadtxt(results_dir + prefix + 'hyperParameters.txt',
            unpack=True, comments='#',usecols=(0,1,2,3,4))
        n_param = hyperpar1.size

    log_density = np.zeros(n_param)

    for par in range(0,n_param):
        if prior_type[par] == 0:
            log_density[par] = (-1.0) * np.log(np.absolute(hyperpar2[par] - hyperpar1[par]))
        if prior_type[par] == 1:
            log_density[par] = (-0.5) * np.log(2.0*pi) - np.log(hyperpar2[par])
        if prior_type[par] == 2:
            log_density[par] = (-1.0) * np.log(hyperpar3[par] + np.sqrt(2.*pi)*hyperpar2[par])
        if prior_type[par] == 3:
            interval = hyperpar2[par] - hyperpar1[par]
            separation = interval/(hyperpar3[par]-1.0)
            log_density[par] = (-1.0) * np.log(hyperpar3[par]*separation*hyperpar4[par]) 

    return hyperpar1,hyperpar2,hyperpar3,hyperpar4,prior_type,log_density


def get_background_data(catalog_id,star_id,data_dir):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 1 June 2021
    INAF-OACT

    This method reads the PSD of the star

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param data_dir: the directory where the data file of the star is stored
    :type data_dir: str

    """

    freq,psd = np.loadtxt(data_dir + catalog_id + star_id +'.txt',unpack=True)
    return freq,psd


def get_background_name(catalog_id,star_id,results_dir):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 1 June 2021
    INAF-OACT

    This method obtains the model name of the background used for the fit with Background+DIAMONDS codes

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param results_dir: the output directory where the ASCII files generated by DIAMONDS are stored
    :type results_dir: str

    """

    config = np.loadtxt(results_dir + prefix + 'computationParameters.txt',unpack=True,dtype=str)
    bg_name = config[-2]

    # print(' ----------------------------------------------------------------- ')
    # print(' The background model adopted for ' + catalog_id + star_id + ' is ' + bg_name)
    # print(' ----------------------------------------------------------------- ')
    return bg_name


def get_background_params(catalog_id,star_id,results_dir):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 16 Feb 2024
    INAF-OACT

    This method reads the Background parameter summary file from DIAMONDS. This file contains the final 
    estimates for each free parameter of the model. The method works even if the summary file
    is not available, by computing weighted mean parameters through the sampling evolution and posterior
    values. Errors on the free parameters are also provided as output.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param results_dir: the output directory where the ASCII files generated by DIAMONDS are stored
    :type results_dir: str

    """

    if not isinstance(results_dir,str):
        results_dir = str(results_dir)

    if not os.path.isfile(results_dir + prefix + 'parameterSummary.txt'):
        # print(' Background fit did not produce Summary file.\n Using sampling evolution and posterior values to compute results.\n')
        filename_summary = np.sort(glob.glob(results_dir + prefix + 'parameter0*.txt'))
        n_param = filename_summary.size
        params = np.zeros(n_param)
        lower_error = np.zeros(n_param)
        posterior = np.loadtxt(results_dir + prefix + 'posteriorDistribution.txt')
        posterior /= posterior.max()

        for par in range(0,n_param):
            if par < 10:
                parstr = '0' + str(par)
            else:
                parstr = str(par)

            par_sampling = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt')
            params[par] = ((posterior*par_sampling).sum())/posterior.sum()
            lower_error[par] = np.sqrt(((np.square(par_sampling - params[par])*posterior).sum())/posterior.sum())
    
        upper_error = lower_error

    else:
        params,lowerpar,upperpar = np.loadtxt(results_dir + prefix + 'parameterSummary.txt',unpack=True,usecols=(1,4,5))   # Median value of the free parameter
        lower_error = np.abs(params - lowerpar)
        upper_error = np.abs(upperpar - params)

    return params,lower_error,upper_error


def prepare_background_data(catalog_id,star_id,root_path=None,subdir=None,lc_chunk_length=0.,print_on_screen=True):
    """
    Routine to prepare a full PSD and an averaged PSD (if required) from an input light curve in flux.

    """
    n_lc_chunks = 1

    if root_path == None:
        root_path = '../..'
        local_path = str(np.loadtxt(root_path + '/build/localPath.txt',dtype='str'))
    else:
        local_path = str(root_path) + '/Background/'

    data_dir = local_path + 'data/'

    if subdir == None:
        lc_dir = data_dir + 'lightcurves/'
    else:
        lc_dir = data_dir + subdir

    psd_filename_full = data_dir + catalog_id + star_id + '.txt'
    psd_filename_avg = data_dir + catalog_id + star_id + '_avg.txt'
   
    time, flux, lightcurve_flag, length = read_light_curve(catalog_id,star_id,lc_dir,print_on_screen=print_on_screen)

    if lightcurve_flag:
        if not os.path.isfile(psd_filename_full): 
            freq, psd = compute_lomb_scargle(time, flux,
                                             return_frequency_vector=True,
                                             normalisation="psd")
            np.savetxt(psd_filename_full, np.c_[freq,psd],fmt='%.8e')
    

        # Compute an averaged PSD only if at least 2 chunks are available
        
        max_timespan = time[len(time)-1]-time[0]   # in days

        if (lc_chunk_length > 0) & (max_timespan >= 2*lc_chunk_length):
            freq_avg, psd_avg, n_lc_chunks = compute_mean_lomb_scargle(time, flux, lc_chunk_length)
            
            np.savetxt(psd_filename_avg, np.c_[freq_avg,psd_avg],fmt='%.8e')
    else:
        if not os.path.isfile(psd_filename_full): 
            raise ValueError(f"{Fore.LIGHTRED_EX}No input dataset available for this star. Quitting program.{Style.RESET_ALL}")
    
    return n_lc_chunks, length


def prepare_prior_distribution(hyperpars, prior_type, prior_par, amplitude):
    """
    Author: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 5 Aug 2024
    INAF-OACT

    This method prepares the array for plotting the prior distribution according to the prior type of
    a given parameter.

    :param hyperpars: the hyper parameters defining the prior
    :type hyperpar: array of floats

    :param prior_type: the type of prior for which the distribution is defined
    :type prior_type: float

    :param prior_par: the axis with the values of the sampled free parameters
    :type prior_par: array of floats

    :param amplitude: the maximum value desired for plotting the prior distribution
    :type amplitude: float

    Note: the prior type can be 0 = Uniform, 1 = Normal, 2 = Super Gaussian, 3 = Grid Uniform. This is set to 0 by default.
    """
            
    prior_pdf = np.zeros(prior_par.size)
    if prior_type == 0:
        prior_range = np.where((prior_par >= hyperpars[0]) & (prior_par <= hyperpars[1]))[0]
        #prior_pdf[prior_range] = np.exp(log_density)
        prior_pdf[prior_range] = amplitude

    if prior_type == 1:
        prior_pdf = np.exp(-0.5*((prior_par - hyperpars[0])**2)/hyperpars[1]**2)
        prior_pdf *= amplitude
        
    if prior_type == 2:
        plateau_range = np.where((prior_par >= hyperpars[0] - hyperpars[2]/2.0) & (prior_par <= hyperpars[0] + hyperpars[2]/2.0))[0]
        gaussian_range = np.where(np.absolute(prior_par - hyperpars[0]) > hyperpars[2]/2.0)[0]
        prior_pdf[plateau_range] = amplitude
        prior_pdf[gaussian_range] = amplitude*np.exp(-0.5*((np.absolute(prior_par[gaussian_range] - hyperpars[0]) - hyperpars[2]/2.0)**2)/hyperpars[1]**2)

    if prior_type == 3:
        interval = hyperpars[1] - hyperpars[0]
        separation = interval/(hyperpars[2]-1.0)
        abs_dist_grid = np.fmod(prior_par - hyperpars[0],separation)
        
        for i in range(0,abs_dist_grid.size):
            if abs_dist_grid[i] > separation/2.0:
                abs_dist_grid[i] = separation - abs_dist_grid[i] 
        
        grid_range = np.where(abs_dist_grid <= hyperpars[3]*separation/2.0)
        prior_pdf[grid_range] = amplitude

    return prior_pdf


def print_background_params(catalog_id,star_id,subdir,root_path=None,output_dir=None,output_filename=None):
    """
    Author: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 16 Feb 2024
    INAF-OACT

    This method prints the resulting parameter estimates from the Background fit done with
    DIAMONDS. This method works also when the summary file is not available.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param subdir: the output directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    :param root_path: optional root path where the actual results are located, in case this is different
    than the default location of the python script (under Background/results/python/)
    :type root_path: str

    :param output_dir: optional full path of the directory to store the output file containing the results
    :type output_dir: str

    :param output_filename: optional filename of the output file containing the results
    :type output_filename: str

    """

    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    params,lower_error,upper_error = get_background_params(catalog_id,star_id,results_dir)
    model_name = get_background_name(catalog_id,star_id,results_dir)

    terminal_labels = [r'White Noise [ppm^2 / uHz]',
                       r'Amplitude_color [ppm]',
                       r'Frequency_color [uHz]',
                       r'Amplitude_long [ppm]',
                       r'Frequency_long [uHz]',
                       r'Amplitude_Meso [ppm]',
                       r'Frequency_Meso [uHz]',
                       r'Amplitude_Gran [ppm]',
                       r'Frequency_Gran [uHz]',
                       r'Ampltidue_Gran (original) [ppm]',
                       r'Frequency_Gran (original) [uHz]',
                       r'Height Gaussian 2 [ppm^2 / uHz]',
                       r'nu_max 2 [uHz]',
                       r'Sigma_envelope 2 [uHz]',
                       r'Height Gaussian [ppm^2 / uHz]',
                       r'nu_max [uHz]',
                       r'Sigma_envelope [uHz]']

    if model_name == 'FlatNoGaussian':
        terminal_labels = [terminal_labels[0]]

    if model_name == 'Flat':
        terminal_labels = [terminal_labels[0]] + terminal_labels[-3:]

    if model_name == 'Original':
        terminal_labels = [terminal_labels[0]] + terminal_labels[9:11] + terminal_labels[-3:]

    if model_name == 'OneHarveyNoGaussian':
        terminal_labels = [terminal_labels[0]] + terminal_labels[7:9]

    if model_name == 'OneHarvey':
        terminal_labels = [terminal_labels[0]] + terminal_labels[7:9] + terminal_labels[-3:]

    if model_name == 'OneHarveyColor':
        terminal_labels = terminal_labels[0:3] + terminal_labels[7:9] + terminal_labels[-3:]

    if model_name == 'TwoHarveyNoGaussian':
        terminal_labels = [terminal_labels[0]] + terminal_labels[5:9]
    
    if model_name == 'TwoHarvey':
        terminal_labels = [terminal_labels[0]] + terminal_labels[5:9] + terminal_labels[-3:]
    
    if model_name == 'TwoHarveyColor':
        terminal_labels = terminal_labels[0:3] + terminal_labels[5:9] + terminal_labels[-3:]
    
    if model_name == 'TwoHarveyTwoGaussians':
        terminal_labels = [terminal_labels[0]] + terminal_labels[5:9] + terminal_labels[-3:] + terminal_labels[11:14]

    if model_name == 'ThreeHarveyNoGaussian':
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9]
    
    if model_name == 'ThreeHarvey':
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9] + terminal_labels[-3:]
    
    if model_name == 'ThreeHarveyColor':
        terminal_labels = terminal_labels[0:9] + terminal_labels[-3:] 

    if model_name == 'ThreeHarveyTwoGaussians':
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9] + terminal_labels[-3:] + terminal_labels[11:14]

    flag_print_output_file = False
    if ((output_dir != None) & (output_filename != None)): flag_print_output_file = True

    if flag_print_output_file:
        filename = output_dir + output_filename + '.txt'

        header="""
        Background parameters obtained from the Background fit with DIAMONDS.
        Column #1: Parameter estimate
        Column #2: Lower error
        Column #3: Upper error
        """

        np.savetxt(filename, np.c_[params,lower_error,upper_error],fmt='%.8e',header=header)

    else:
        n_param = params.size
        for parnumb in range(0,n_param):        
            print(f" {Fore.YELLOW}{terminal_labels[parnumb]}{Style.RESET_ALL}: {Fore.GREEN}{params[parnumb]:e}{Style.RESET_ALL}, {Fore.YELLOW}Lower error: {Fore.GREEN}{lower_error[parnumb]:e}{Style.RESET_ALL}, {Fore.YELLOW}Upper error: {Fore.GREEN}{upper_error[parnumb]:e}{Style.RESET_ALL}")

    return terminal_labels


def background_function(params,freq,nyquist,model_name):
    """
    Authors: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 1 June 2021
    INAF-OACT

    This method generates the background model from a list of possible choices as implemented in
    the Background code extension of DIAMONDS.

    :param params: the input values of the free parameters to generate the model prediction
    :type params: array of floats

    :param freq: the input frequency array for which the background prediction has to be computed
    :type freq: array of floats

    :param nyquist: the value of the limiting sampling frequency of the dataset (Nyquist)
    :type nyquist: float

    :param model_name: the name of the background model to generate the predictions
    :type model_name: str
    """

    if model_name == 'Flat':
        w,hg,numax,sigma = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'FlatNoGaussian':
        w = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'Original':
        w,amp_gran_original,freq_gran_original,hg,numax,sigma = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarvey':
        w,amp_gran1,freq_gran1,hg,numax,sigma = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarveyNoGaussian':
        w,amp_gran1,freq_gran1 = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'OneHarveyColor':
        w,amp_color,freq_color,amp_gran1,freq_gran1,hg,numax,sigma = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarveyColorNoGaussian':
        w,amp_color,freq_color,amp_gran1,freq_gran1 = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'TwoHarvey':
        w,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1

    if model_name == 'TwoHarveyNoGaussian':
        w,amp_gran1,freq_gran1,amp_gran2,freq_gran2 = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'TwoHarveyColor':
        w,amp_color,freq_color,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,hg2,numax2,sigma2 = 0,1,0,1,0,1,1

    if model_name == 'TwoHarveyColorNoGaussian':
        w,amp_color,freq_color,amp_gran1,freq_gran1,amp_gran2,freq_gran2 = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,1,0,1,1

    if model_name == 'TwoHarveyTwoGaussians':
        w,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma,hg2,numax2,sigma2 = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,amp_color,freq_color = 0,1,0,1,0,1

    if model_name == 'ThreeHarveyNoGaussian':
        w,amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2 = params
        amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,1,0,1,1

    if model_name == 'ThreeHarvey':
        w,amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params
        amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,1
  
    if model_name == 'ThreeHarveyColor':
        w,amp_color,freq_color,amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params    
        amp_gran_original,freq_gran_original,hg2,numax2,sigma2 = 0,1,0,1,1

    if model_name == 'ThreeHarveyTwoGaussians':
        w,amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma,hg2,numax2,sigma2 = params
        amp_gran_original,freq_gran_original,amp_color,freq_color = 0,1,0,1

    zeta = 2.0*np.sqrt(2.0)/pi
    r = (np.sinc(0.5 * freq/nyquist))**2

    h_long = zeta * r * (amp_long**2/freq_long) / (1 + (freq/freq_long)**4)
    h_gran1 = zeta * r *(amp_gran1**2/freq_gran1) / (1 + (freq/freq_gran1)**4)
    h_gran2 = zeta * r *(amp_gran2**2/freq_gran2) / (1 + (freq/freq_gran2)**4)
    h_gran_original = 4 * r *(amp_gran_original**2/freq_gran_original) / (1 + (2*pi*freq/freq_gran_original)**2)
    h_color = 2*pi*amp_color*amp_color/(freq_color*(1+(freq/freq_color)**2)) 
    
    g = r * hg * np.exp(-(numax-freq)**2/(2.*sigma**2))
    g2 = r * hg2 * np.exp(-(numax2-freq)**2/(2.*sigma2**2))
    
    b1 = h_long + h_gran1 + h_gran2 + h_gran_original + w + h_color
    b2 = h_long + h_gran1 + h_gran2 + h_gran_original + g + w + h_color
   
    w = np.zeros(freq.size) + w 

    return b1,b2,h_long,h_gran1,h_gran2,h_gran_original,g,g2,w,h_color


def background_plot(catalog_id,star_id,subdir,root_path=None,params=None,save_bkg_level=False):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 1 June 2021
    INAF-OACT

    This method plots the global background fit on top of the stellar power spectral density
    as well as the individual components of the background model. The output plot is stored in a EPS file
    inside the star folder.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param subdir: the output sub-directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    :param root_path: optional root path where the actual results are located, in case this is different
    than the default location of the python script (under Background/results/python/)
    :type root_path: str

    :param save_bkg_level: optional boolean to store the output background level into an ASCII file
    with a 2-column format (Frequency and PSD)
    :type save_bkg_level: bool

    :param params: optional input parameter containing the values of the model free parameters
    :type params: array of floats

    """

    mpl.rcParams['xtick.labelsize']='medium'
    mpl.rcParams['ytick.labelsize']='medium'
    mpl.rcParams['agg.path.chunksize']= 10000
   
    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    freq,psd = get_background_data(catalog_id,star_id,data_dir) 
    model_name = get_background_name(catalog_id,star_id,results_dir)
    nyquist = np.max(freq)

    if params == None:
        params,lower_error,upper_error = get_background_params(catalog_id,star_id,results_dir)
    else:
        params = params

    # -------------------------------------------------------------------------------------------------------
    # Define some general parameters useful within the computations
    # -------------------------------------------------------------------------------------------------------
    numax = params[-2]
    dnu = 0.267*numax**0.760
    freqbin = np.median(np.diff(freq))
    width = np.round(dnu/freqbin)
    win_len=int(width)
    if win_len % 2 == 0: win_len += 1
    psd_smth = smooth(psd,window_len=win_len,window='flat')

    # -------------------------------------------------------------------------------------------------------
    # Plot the region of PSD containing the fitted background components
    # -------------------------------------------------------------------------------------------------------
    pdf = PdfPages(star_dir + catalog_id + star_id + '_' + subdir + '_Background.pdf')
    b1,b2,h_long,h_gran1,h_gran2,h_gran_original,g,g2,w,h_color=background_function(params,freq,nyquist,model_name)
  
    plt.ion() 
    fig = plt.figure(1,figsize=(10,4),linewidth=2.0)
    plt.clf()
    ax1 = plt.subplot(1,1,1)
    plt.loglog(freq,psd,color='grey')
    plt.xlim(np.min(freq), np.max(freq))
    plt.ylim(np.min(w)*0.1,np.max(psd))
    plt.xlabel(r'Frequency [$\mu$Hz]',fontsize='xx-large')
    plt.ylabel(r'PSD [ppm$^2$/$\mu$Hz]',fontsize='xx-large')
    #plt.ylabel(r'PSD [(m/s)$^2 \times 10^3$/$\mu$Hz]',fontsize='xx-large')
    ax1.tick_params(width=1.0,length=10,top=True,right=True,labelsize='xx-large')
    ax1.tick_params(which='minor',width=1.0,length=8,top=True,right=True)
    plt.plot(freq,psd_smth,'k',lw=2)
    plt.plot(freq,g,'m-.',lw=2)
    plt.plot(freq,g2,'m-.',lw=2)
    plt.plot(freq,h_color,'y-.',lw=2)
    plt.plot(freq,h_long,'b-.',lw=2)
    plt.plot(freq,h_gran1,'b-.',lw=2)
    plt.plot(freq,h_gran2,'b-.',lw=2)
    plt.plot(freq,h_gran_original,'b-.',lw=2)
    plt.plot(freq,w,'y-.',lw=2)
    plt.plot(freq,b1,'r-',lw=3)
    plt.plot(freq,b2,'g--',lw=2)
    plt.subplots_adjust(left=.12,right=.97,top=.94,bottom=.2)
    
    plt.text(.1,.075,'%s%s'% (catalog_id,star_id), size='xx-large', transform=ax1.transAxes)
    pdf.savefig()
    pdf.close()

    if save_bkg_level:
        filename = star_dir + catalog_id + star_id + '_backgroundLevel_' + subdir + '.txt'

        header="""
        Background level obtained from the Background fit with DIAMONDS (not including the Gaussian envelope).
        Column #1: Frequency (microHz)
        Column #2: Background level (PSD units)
        """

        #b1 /= 1.e3
        np.savetxt(filename, np.c_[freq,b1],fmt='%.8e',header=header)
    return

def background_mpd(catalog_id,star_id,subdir,root_path=None,x_label_rotation=0,full_range=False,overplot_prior=True):
    """
    Authors: Jean McKeever, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: 12 Aug 2016
    Edited: 6 Aug 2024
    INAF-OACT

    This method plots the marginal distributions for each of the fitted background parameters
    as well as the region of the credible intervals. The output plot is stored in a PDF file
    inside the star folder. The method works also when one or more the marginal distributions 
    are not available. If the parameter summary is not computed, the histogram of the counts 
    for each parameter is plotted instead. 

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param subdir: the output sub-directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    :param root_path: optional root path where the actual results are located, in case this is 
    different than the default location of the python script (under Background/results/python/)
    :type root_path: str

    :param x_label_rotation: optional value to specify the rotation of the x labels in degrees
    :type x_label_rotation: int

    :param full_range: optional flag to specify whether the marginal probability distributions 
    have to be plotted using the entire prior range available, or just up to a 7*sigma distance 
    from the median (on each side)
    :type full_range: bool

    """
    
    mpl.rcParams['xtick.labelsize']='x-small'
    mpl.rcParams['ytick.labelsize']='x-small'
    
    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    model_name = get_background_name(catalog_id,star_id,results_dir)

    plot_labels = [r'W [ppm$^2$/$\mu$Hz]',
                   r'$\sigma_{color}$ [ppm]',
                   r'$\nu_{color}$ [$\mu$Hz]',
                   r'$\sigma_{long}$ [ppm]',
                   r'$\nu_{long}$ [$\mu$Hz]',
                   r'$\sigma_{gran,1}$ [ppm]',
                   r'$\nu_{gran,1}$ [$\mu$Hz]',
                   r'$\sigma_{gran,2}$ [ppm]',
                   r'$\nu_{gran,2}$ [$\mu$Hz]',
                   r'$\sigma_{gran}^{org}$ [ppm]',
                   r'$\nu_{gran}^{org}$ [$\mu$Hz]',
                   r'H$_{osc,2}$ [ppm$^2$/$\mu$Hz]',
                   r'$\nu_{max,2}$ [$\mu$Hz]',
                   r'$\sigma_{env,2}$ [$\mu$Hz]',
                   r'H$_{osc}$ [ppm$^2$/$\mu$Hz]',
                   r'$\nu_{max}$ [$\mu$Hz]',
                   r'$\sigma_{env}$ [$\mu$Hz]']

    terminal_labels = [r'White Noise [ppm^2 / uHz]',
                       r'Amplitude_color [ppm]',
                       r'Frequency_color [uHz]',
                       r'Amplitude_long [ppm]',
                       r'Frequency_long [uHz]',
                       r'Amplitude_Meso [ppm]',
                       r'Frequency_Meso [uHz]',
                       r'Amplitude_Gran [ppm]',
                       r'Frequency_Gran [uHz]',
                       r'Ampltidue_Gran (original) [ppm]',
                       r'Frequency_Gran (original) [uHz]',
                       r'Height Gaussian 2 [ppm^2 / uHz]',
                       r'nu_max 2 [uHz]',
                       r'Sigma_envelope 2 [uHz]',
                       r'Height Gaussian [ppm^2 / uHz]',
                       r'nu_max [uHz]',
                       r'Sigma_envelope [uHz]']

    if model_name == 'FlatNoGaussian':
        plot_labels = [plot_labels[0]]
        terminal_labels = [terminal_labels[0]]

    if model_name == 'Flat':
        plot_labels = [plot_labels[0]] + plot_labels[-3:]
        terminal_labels = [terminal_labels[0]] + terminal_labels[-3:]

    if model_name == 'Original':
        plot_labels = [plot_labels[0]] + plot_labels[9:11] + plot_labels[-3:]
        terminal_labels = [terminal_labels[0]] + terminal_labels[9:11] + terminal_labels[-3:]

    if model_name == 'OneHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[7:9]
        terminal_labels = [terminal_labels[0]] + terminal_labels[7:9]

    if model_name == 'OneHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[7:9] + plot_labels[-3:]
        terminal_labels = [terminal_labels[0]] + terminal_labels[7:9] + terminal_labels[-3:]

    if model_name == 'OneHarveyColor':
        plot_labels = plot_labels[0:3] + plot_labels[7:9] + plot_labels[-3:]
        terminal_labels = terminal_labels[0:3] + terminal_labels[7:9] + terminal_labels[-3:]

    if model_name == 'TwoHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[5:9]
        terminal_labels = [terminal_labels[0]] + terminal_labels[5:9]
    
    if model_name == 'TwoHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[5:9] + plot_labels[-3:]
        terminal_labels = [terminal_labels[0]] + terminal_labels[5:9] + terminal_labels[-3:]
    
    if model_name == 'TwoHarveyColor':
        plot_labels = plot_labels[0:3] + plot_labels[5:9] + plot_labels[-3:]
        terminal_labels = terminal_labels[0:3] + terminal_labels[5:9] + terminal_labels[-3:]
    
    if model_name == 'TwoHarveyTwoGaussians':
        plot_labels = [plot_labels[0]] + plot_labels[5:9] + plot_labels[-3:] + plot_labels[11:14]
        terminal_labels = terminal_labels[0:3] + terminal_labels[5:9] + terminal_labels[-3:] + terminal_labels[11:14]

    if model_name == 'ThreeHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[3:9]
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9]
    
    if model_name == 'ThreeHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[3:9] + plot_labels[-3:]
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9] + terminal_labels[-3:]

    if model_name == 'ThreeHarveyColor':
        plot_labels = plot_labels[0:9] + plot_labels[-3:] 
        terminal_labels = terminal_labels[0:9] + terminal_labels[-3:] 
 
    if model_name == 'ThreeHarveyTwoGaussians':
        plot_labels = [plot_labels[0]] + plot_labels[3:9] + plot_labels[-3:] + plot_labels[11:14]
        terminal_labels = [terminal_labels[0]] + terminal_labels[3:9] + terminal_labels[-3:] + terminal_labels[11:14]

    params,lower_error,upper_error = get_background_params(catalog_id,star_id,results_dir)
    n_param = params.size

    hyperpar1,hyperpar2,hyperpar3,hyperpar4,prior_type,log_density = get_prior_parameters(results_dir)

    prior_type_name = ['flat','gauss','s-gauss','g-flat']

    if not os.path.isfile(results_dir + prefix + 'parameterSummary.txt'):
        filename_summary = np.sort(glob.glob(results_dir + prefix + 'parameter0*.txt'))
        n_param = filename_summary.size

        pdf = PdfPages(star_dir + catalog_id + star_id + '_' + subdir + '_ParameterHistograms.pdf')
        plt.ion()
        fig = plt.figure(3,figsize=(11,7))
        plt.clf()

        posterior = np.loadtxt(results_dir + prefix + 'posteriorDistribution.txt')
        
        for parnumb in range(0,n_param):
            if parnumb < 10:
                parstr = '0' + str(parnumb)
            else:
                parstr = str(parnumb)

            hyperpars = [hyperpar1[parnumb],hyperpar2[parnumb],hyperpar3[parnumb],hyperpar4[parnumb]]
            
            par = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt')
            
            plt.subplot(4,3,parnumb+1)
            
            binwidth = 50
            hist_y, hist_x, _ = plt.hist(par,weights=posterior,bins=binwidth,color='limegreen',alpha=.5,edgecolor='black')
            
            amplitude = np.max(hist_y)*.57
            par_sorted = np.sort(par)
            prior_pdf = prepare_prior_distribution(hyperpars,prior_type[parnumb],par_sorted,amplitude)
            
            plt.fill_between(par_sorted,prior_pdf,color='darkorange',alpha=.5)
            plt.hist(par,weights=posterior,bins=binwidth,color='limegreen',alpha=.6,edgecolor='black')

#            hist_y, hist_x, _ = plt.hist(par,bins='auto')
            
            if (x_label_rotation !=0):
                plt.xticks(rotation = x_label_rotation)
            plt.ylabel('Counts',fontsize='small')
            plt.vlines(params[parnumb],0,hist_y.max(),lw=1,color='k',linestyle='--')
            plt.title(plot_labels[parnumb],fontsize='small')
    
        plt.subplots_adjust(hspace=.5,wspace=.35,left=.08,bottom=.05,top=.93,right=.98)
        pdf.savefig()
        pdf.close()
    else:
        medianpar,lowerpar,upperpar = np.loadtxt(results_dir + prefix + 'parameterSummary.txt',unpack=True,usecols=(1,4,5))

        pdf = PdfPages(star_dir + catalog_id + star_id + '_' + subdir + '_MarginalDistributions.pdf')
        plt.ion()
        fig = plt.figure(2,figsize=(11,7))
        plt.clf()

        for parnumb in range(0,n_param):
            if parnumb < 10:
                parstr = '0' + str(parnumb)
            else:
                parstr = str(parnumb)
       
            ax1 = plt.subplot(4,3,parnumb+1)
            
            hyperpars = [hyperpar1[parnumb],hyperpar2[parnumb],hyperpar3[parnumb],hyperpar4[parnumb]]
        
            if not os.path.isfile(results_dir + prefix + 'marginalDistribution0' + parstr + '.txt'):
                par = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt')
                posterior = np.loadtxt(results_dir + prefix + 'posteriorDistribution.txt')
                binwidth = 50
                hist_y, hist_x, _ = plt.hist(par,weights=posterior,bins=binwidth,color='limegreen',alpha=.0,edgecolor='black')
                
                amplitude = np.max(hist_y)*.57
                par_sorted = np.sort(par)
                prior_pdf = prepare_prior_distribution(hyperpars,prior_type[parnumb],par_sorted,amplitude)
                plt.fill_between(par_sorted,prior_pdf,color='darkorange',alpha=.5)
                plt.hist(par,weights=posterior,bins=binwidth,color='limegreen',alpha=.6,edgecolor='black')

                if (x_label_rotation != 0):
                    plt.xticks(rotation = x_label_rotation)
                plt.ylabel('Counts',fontsize='small')
                plt.vlines(params[parnumb],0,hist_y.max(),lw=1,color='k',linestyle='--')
            else:
                par,marg = np.loadtxt(results_dir + prefix + 'marginalDistribution0' + parstr + '.txt',unpack=True)
                
                amplitude = np.max(marg)*.57
                prior_pdf = prepare_prior_distribution(hyperpars,prior_type[parnumb],par,amplitude)
                
                plt.plot(par,prior_pdf,ls='None',lw=1.)
                plt.plot(par,marg,'k-')
                if full_range:
                    plt.xlim(np.min(par),np.max(par))
                else:
                    plt.xlim(medianpar[parnumb]-(medianpar[parnumb]-lowerpar[parnumb])*7,medianpar[parnumb]+(upperpar[parnumb]-medianpar[parnumb])*7)
                if (x_label_rotation != 0):
                    plt.xticks(rotation = x_label_rotation)
                plt.ylim(0,np.max(marg)*1.1)
                plt.ylabel('MPD',fontsize='small')
                tmpci = np.where((par>lowerpar[parnumb]) & (par<upperpar[parnumb]))[0]
                ci = par[tmpci]
                postci = marg[tmpci]
                plt.fill_between(par,prior_pdf,color='darkorange',alpha=.5)
                plt.fill_between(ci,postci,color='dodgerblue',alpha=.6)
                plt.vlines(medianpar[parnumb],0,max(marg),lw=1,color='k',linestyle='--')

            plt.text(0.05,0.83,'par # %.f'%(parnumb), fontsize='small', transform=ax1.transAxes)
            plt.text(0.05,0.71,r'$\pi$ type: %s'%(prior_type_name[np.int32(prior_type[parnumb])]), fontsize='small', transform=ax1.transAxes)
            plt.text(0.05,0.59,'median: %.1f'%(medianpar[parnumb]), fontsize='small', transform=ax1.transAxes)
            plt.title(plot_labels[parnumb],fontsize='small')

        plt.subplots_adjust(hspace=.5,wspace=.35,left=.08,bottom=.05,top=.93,right=.98)
        pdf.savefig()
        pdf.close()
    return


def single_parameter_evolution(catalog_id,star_id,subdir,parameter,root_path=None):
    """
    Authors: Kevin Fusshoeller, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: April 2016
    Edited: 3 June 2021
    INAF-OACT

    This method plots the evolution of an input free parameter of the background model by means of
    the nested sampling computed by DIAMONDS.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param subdir: the output sub-directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    :param parameter: the number of the free parameter for which the parameter evolution is desired
    :type parameter: int

    :param root_path: optional root path where the actual results are located, in case this is different
    than the default location of the python script (under Background/results/python/)
    :type root_path: str

    """

    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    if parameter < 10:
        parstr = '0' + str(parameter)
    else:
        parstr = str(parameter)
    sampling = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt',unpack=True)

    plt.ion()
    fig = plt.figure(4,figsize=(11,4))
    plt.clf()
    ax1 = plt.subplot(1,1,1)
    plt.xlim(0,sampling.size)
    plt.ylim(np.min(sampling),np.max(sampling))
    plt.xlabel(r'Nested iteration')
    plt.ylabel(r'Parameter 0' + parstr)
    ax1.tick_params(width=1.5,length=8,top=True,right=True)
    ax1.tick_params(which='minor',length=6,top=True,right=True)
    plt.plot(np.arange(sampling.size),sampling,'k',lw=2)


def parameter_evolution(catalog_id,star_id,subdir,root_path=None):
    """
    Authors: Kevin Fusshoeller, Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: April 2016
    Edited: 3 June 2021
    INAF-OACT

    This method plots the evolution of all the free parameters used in the background model by means
    of the nested sampling computed by DIAMONDS.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param subdir: the output sub-directory where the ASCII files generated by DIAMONDS are stored
    :type subdir: str

    :param root_path: optional root path where the actual results are located, in case this is different
    than the default location of the python script (under Background/results/python/)
    :type root_path: str
    
    """

    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)
    filename_summary = np.sort(glob.glob(results_dir + prefix + 'parameter0*.txt'))
    n_param = filename_summary.size
   
    plt.ion()
    fig = plt.figure(5,figsize=(11,7))
    plt.clf()

    for parnumb in range(0,n_param):
        if parnumb < 10:
            parstr = '0' + str(parnumb)
        else:
            parstr = str(parnumb)

        sampling = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt',unpack=True)
        if n_param > 12:
            plt.subplot(4,4,parnumb+1)
        else:
            plt.subplot(4,3,parnumb+1)
        
        plt.xlim(0,sampling.size)
        plt.ylim(np.min(sampling),np.max(sampling))
        plt.xlabel(r'Nested iteration')
        plt.ylabel(r'Parameter 0' + parstr)
        plt.subplots_adjust(left=.12,right=.97,top=.94,bottom=.2)
        plt.plot(np.arange(sampling.size),sampling,'k',lw=2)
    
    plt.subplots_adjust(hspace=.5,wspace=.35,left=.08,bottom=.05,top=.93,right=.98)


def set_background_priors(catalog_id,star_id,dp,numax,model_name,numax_sig=None,numax2=None,subdir=0,root_path=None,flag_model_comparison_test=0,low_threshold=0,high_threshold=0,pca_flag=0,print_output=True,execute=False):
    """
    Author: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: January 2021
    INAF-OACT

    This method creates all the files needed for the background fitting of a star using DIAMONDS.

    :param catalog_id: the Catalog name of the star (e.g. KIC, TIC, etc.)
    :type catalog_id: str

    :param star_id: the ID number of the star
    :type star_id: str

    :param numax: a raw guess for the value of nuMax
    :type numax: float

    :param numax2: a raw guess for the value of nuMax of a secondary component

    :param model_name: the background model for which priors are desired
    :type model_name: str

    :parm numax_sig: an input value for the standard deviation of the Gaussian prior to be set on the nuMax parameter.
                     Default value set to None meaning that nuMax is treated with a uniform prior distribution.
    :type numax_sig: float

    :param subdir: the name for the subfolder to contain the fitting results
    :type subdir: str or int

    :param root_path: the path of the root folder containing the code
    :type root_path: str

    :param execute: a boolean specifying whether the code has to be executed right after the priors are generated
    :type execute: bool

    :param dp : Dictionary containing the DIAMONDS configuring parameters. See DIAMONDS documentation for full description of parameters.
    :type dp: dict

    :param flag_model_comparison_test: a flag to activate the maximum number of iterations in the nested sampling process
    :type flag_model_comparison_test: int
    """
 
    if isinstance(subdir,int): 
        if subdir < 10:
            subdir = '0' + str(subdir)
        else:
            subdir = str(subdir)

    data_dir,star_dir,results_dir,local_path = get_working_paths(catalog_id,star_id,subdir,root_path)
    freq,psd = get_background_data(catalog_id,star_id,data_dir)

    dnu = 0.267*numax**0.764  # Yu et al. (2018)
    lower_numax = numax - dnu*1.5
    upper_numax = numax + dnu*1.5
   

    # Obtain an estimate of the envelope width from its correlation with nuMax

    sigma = np.exp(-1.46182 + 0.877656*np.log(numax))  #alternate relation, might work better for MS stars
    #sigma = 0.66*numax**0.88   # Mosser et al. 2012, A&A, 537, A30
    lower_sigma = sigma*0.6
    upper_sigma = sigma*1.3
    
    freqbin = freq[1] - freq[0]
    smth_bins = int(dnu/freqbin)
    psd_smth = smooth(psd, window_len=smth_bins, window='flat')
    interesting_zone = np.where((freq > numax - 3*dnu) & (freq < numax + 3*dnu))[0]

    height = np.max(psd_smth[interesting_zone])
    lower_height = 0.1 * height
    upper_height = 1.40 * height


    # Apply an analogous estimation for the envelope of a secondary component (only if required)

    if numax2:
        dnu2 = 0.267*numax2**0.760
        lower_numax2 = numax2 - dnu2*1.5
        upper_numax2 = numax2 + dnu2*1.5
        
        sigma2 = np.exp(-1.46182 + 0.877656*np.log(numax2))
        lower_sigma2 = sigma2*0.6
        upper_sigma2 = sigma2*1.3
        
        smth_bins2 = int(dnu2/freqbin)
        psd_smth2 = smooth(psd, window_len=smth_bins2, window='flat')

        interesting_zone2 = np.where((freq > numax2 - 3*dnu2) & (freq < numax2 + 3*dnu2))[0]
        height2 = np.max(psd_smth2[interesting_zone2])
        lower_height2 = 0.1 * height2
        upper_height2 = 1.40 * height2


    # Define the priors for the white noise
    
    tmp_w = np.where(freq > numax+2*sigma)[0]
    
    if len(tmp_w) != 0:
        white_noise_array = psd[tmp_w]
    else:
        tmp_w = np.where(freq > numax)[0]
        white_noise_array = psd[tmp_w]
   
    n_elements_chunk = int(len(white_noise_array)/10.0)
    w_start = np.mean(white_noise_array[0:n_elements_chunk])
    w_end = np.mean(white_noise_array[-n_elements_chunk:])
    delta_w = np.absolute(w_start-w_end)
    white_noise = w_end
    gradient_w = delta_w/w_end
    #print(' W Gradient (%) = ',gradient_w*100)

    if gradient_w*100 >= 50.:
        lower_white_noise = white_noise - 0.7 * white_noise
        upper_white_noise = white_noise + 0.5 * white_noise
    else:
        lower_white_noise = white_noise - delta_w
        upper_white_noise = white_noise + delta_w 


    # Define the priors for the meso-granulation

    nu_g1 = 0.317 * numax**0.970
    lower_nu_g1 = 0.6 * nu_g1 
    upper_nu_g1 = 1.5 * nu_g1
    amp_g1 = 3383 * numax**-0.609
    
    g1_range = nu_g1 * 0.1
    tmp_g1 = np.where((freq >= nu_g1 - g1_range) & (freq <= nu_g1 + g1_range))[0]
    psd_g1 = np.max(psd[tmp_g1])
    amp_g1_data = np.sqrt(psd_g1*nu_g1)/(2*np.sqrt(2))*np.pi
    
    if amp_g1_data > amp_g1:
        amp_g1 = amp_g1_data
    
    lower_amp_g1 = 0.2 * amp_g1
    upper_amp_g1 = 1.5 * amp_g1 


    # Define the priors for the granulation 

    nu_g2 = 0.948 * numax**0.992
    lower_nu_g2 = 0.6 * nu_g2 
    upper_nu_g2 = 1.5 * nu_g2

    amp_g2 = 3383 * numax**-0.609
    lower_amp_g2 = 0.2 * amp_g1
    upper_amp_g2 = 1.5 * amp_g1 


    # Define the priors for the granulation in the case of the original formulation (Harvey profile with exponent set to 2)

    nu_g_original = nu_g2
    lower_nu_g_original = 0.4 * nu_g_original
    upper_nu_g_original = 1.7 * nu_g_original

    amp_g_original = amp_g2
    lower_amp_g_original = 0.2 * amp_g_original
    upper_amp_g_original = 1.7 * amp_g_original


    # Define the priors for the rotation
    # Make sure this is not overlapping with the meso-granulation

    nu_rot = nu_g1/2. 
    lower_nu_rot = np.min(freq)
    upper_nu_rot = 0.99*nu_g1
    
    rot_range = nu_rot * 0.1
    tmp_rot = np.where((freq >= nu_rot - rot_range) & (freq <= nu_rot + rot_range))[0]
    if len(tmp_rot) > 0:
        psd_rot = np.max(psd[tmp_rot])
    else:
        tmp_rot = np.where(freq < nu_g1)[0]
        psd_rot = np.max(psd[tmp_rot])
    amp_rot = np.sqrt(psd_rot*nu_rot)/(2*np.sqrt(2))*np.pi
    lower_amp_rot = 0.0
    upper_amp_rot = 1.5 * amp_rot


    # Define the priors for the colored noise

    nu_color = nu_rot*1.5
    lower_nu_color = np.min(freq)
    upper_nu_color = nu_color*1.5 
    amp_color = 0.0
    lower_amp_color = 0.0
    upper_amp_color = 2.0 * amp_rot


    # Checks for no overlap between prior ranges

    if upper_nu_g1 > lower_nu_g2 * 1.2:
        difference = upper_nu_g1 - lower_nu_g2
        upper_nu_g1 -= 0.5 * difference
        lower_nu_g2 += 0.5 * difference
    elif upper_nu_g1 < lower_nu_g2:
        # Make prior ranges to be contiguous
        upper_nu_g1 = (upper_nu_g1 + lower_nu_g2) / 2.0
        lower_nu_g2 = upper_nu_g1

    if upper_nu_rot > lower_nu_g1 * 1.3:
        difference = upper_nu_rot - lower_nu_g1
        upper_nu_rot -= 0.5 * difference
        lower_nu_g1 += 0.5 * difference
    elif upper_nu_rot < lower_nu_g1:
        # Make prior ranges to be contiguous
        upper_nu_rot = (upper_nu_rot + lower_nu_g1) / 2.0 
        lower_nu_g1 = upper_nu_rot

    
    # Set prior boundaries for the given background model

    if model_name == 'FlatNoGaussian':
        boundaries = np.array([lower_white_noise,upper_white_noise])
    
    if model_name == 'Original':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g_original, upper_amp_g_original, lower_nu_g_original, upper_nu_g_original])

    if model_name == 'OneHarveyNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])

    if model_name == 'OneHarveyColorNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color,
                        lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])   

    if model_name == 'TwoHarveyNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2])
   
    if model_name == 'TwoHarveyColorNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color,
                        lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])

    if model_name == 'ThreeHarveyNoGaussian':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, lower_amp_g1, upper_amp_g1, 
                        lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])
   
    if model_name == 'ThreeHarveyColorNoGaussian':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color, 
                        lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, 
                        lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])

    if model_name == 'Flat':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])
    
    if model_name == 'Original':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g_original, upper_amp_g_original, lower_nu_g_original, upper_nu_g_original, 
                        lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])

    if model_name == 'OneHarvey':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2, 
                        lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])
    
    if model_name == 'OneHarveyColor':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color, 
                        lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2, 
                        lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])
    
    if model_name == 'TwoHarvey':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])
    
    if model_name == 'TwoHarveyColor':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color, 
                        lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])

    if (model_name == 'TwoHarveyTwoGaussians' and numax2 != None):
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma, 
                        lower_height2, upper_height2, lower_numax2, upper_numax2, lower_sigma2, upper_sigma2])

    if model_name == 'ThreeHarvey':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, 
                        lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])
    
    if model_name == 'ThreeHarveyColor':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_color, upper_amp_color, lower_nu_color, upper_nu_color, 
                        lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, 
                        lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma])

    if (model_name == 'ThreeHarveyTwoGaussians' and numax2 != None):
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, 
                        lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2, lower_height, upper_height, lower_numax, upper_numax, lower_sigma, upper_sigma,
                        lower_height2, upper_height2, lower_numax2, upper_numax2, lower_sigma2, upper_sigma2])

    if numax2:
        if model_name != (TwoHarveyTwoGaussians or ThreeHarveyTwoGaussians):
            raise ValueError(f"{Fore.LIGHTRED_EX} Background model name has to match the presence of a secondary component.{Style.RESET_ALL}")


    # Write an ASCII file for the priors
    
    filename = star_dir + 'background_hyperParameters_' + subdir + '.txt'

    header="""
    Hyper parameters used for setting up priors.
    Each line corresponds to a different free parameter (coordinate).
    Column #1: hyper parameter 1
    Column #2: hyper parameter 2
    Column #3: hyper parameter 3
    Column #4: hyper parameter 4
    Column #5: prior type
    """
    n_param = int(len(boundaries)/2)
    boundaries = np.reshape(np.array(boundaries),(n_param,2))
    # np.savetxt(filename, boundaries,fmt='%.3e',header=header)
    hyperpar_extra = np.zeros(n_param)
    c = np.array([hyperpar_extra,hyperpar_extra,hyperpar_extra])
   
    if isinstance(numax_sig,float):
        # Set nuMax to a Gaussian prior type because a nuMax standard deviation was provided as input
        c[2,-2] = 1
        boundaries[-2,0] = numax
        boundaries[-2,1] = numax_sig
    
    np.savetxt(filename,np.concatenate((boundaries,c.T), axis=1),fmt='%.3e %.3e %.1f %.1f %d',header=header)


    # Write an ASCII file for the nested sampler configuring parameters.

    filename = star_dir + 'NSMC_configuringParameters.txt'
    if flag_model_comparison_test == 0:
        NSMC_array = np.array([dp['n_live'], dp['n_live_end'], dp['max_draw_attempts'], dp['n_initial_it'], dp['n_it_same_clust'], dp['enlarg_fraction'], dp['shrinking_rate'], dp['termination_factor']])
    else:
        NSMC_array = np.array([dp['n_live_test'], dp['n_live_end_test'], dp['max_draw_attempts'], dp['n_initial_it'], dp['n_it_same_clust'], dp['enlarg_fraction'], dp['shrinking_rate'], dp['termination_factor'], dp['max_nested_it_test']])

    np.savetxt(filename, NSMC_array.T,fmt='%.1f')


    # Write a file with the value of the Nyquist

    filename = star_dir + 'NyquistFrequency.txt'
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    with open(filename, 'w') as f:
        f.write('{}'.format(np.max(freq)))


    # Write a file with the parameters for the X means clustering algorithm.

    filename = star_dir + 'Xmeans_configuringParameters.txt'
    xmeans_array = np.array([dp['min_ncluster'], dp['max_ncluster']])
    np.savetxt(filename, xmeans_array.T,fmt='%d')

    if print_output: 
        print(f' Priors for model {Fore.YELLOW}{model_name}{Style.RESET_ALL} done.')


    # If requested, automatically execute the run after generating the priors
    
    if execute:
        prior_filename = 'background_hyperParameters'

        cwd = os.getcwd()
        background_path = local_path + 'build/'
        os.chdir(background_path)

        output_err_filename = catalog_id + star_id + '_' + subdir + '.out'
        command = './background {} {} {} {} {} {} {} {}'.format(catalog_id,star_id,subdir,model_name,prior_filename,low_threshold,high_threshold,pca_flag)
        process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)

        os.chdir(cwd)


def improve_priors(catalog_id,star_id,star_id_reference,subdir,root_path=None,min_freq=0.0,n_sigma_prior_adjust=3.0,numax_prior_type='uniform'):
    """
    Improve the existing prior hyper-parameters used for a reference star in order to be able to run a new fit
    for the input star. This routine assumes that the reference background models have the Gaussian envelope included.
    """
 
    if isinstance(subdir,int): 
        if subdir < 10:
            subdir = '0' + str(subdir)
        else:
            subdir = str(subdir)

    data_dir,_,results_dir_reference,_ = get_working_paths(catalog_id,star_id_reference,subdir,root_path)
    model_name = get_background_name(catalog_id,star_id,results_dir_reference)
    params,lower_error,upper_error = get_background_params(catalog_id,star_id_reference,results_dir_reference)

    print(' Improving priors for model',model_name)
    
    if not os.path.isfile(results_dir_reference + prefix + 'hyperParameters.txt'):
        hyperpar1, hyperpar2 = np.loadtxt(results_dir + prefix + 'hyperParametersUniform.txt',
                                          unpack=True,comments='#',usecols=(0,1))
        hyperpar3 = np.zeros(hyperpar1.size)
        hyperpar4 = np.zeros(hyperpar1.size)
        prior_type = np.zeros(n_param)
    else:
        hyperpar1, hyperpar2, hyperpar3, hyperpar4, prior_type = np.loadtxt(results_dir_reference + prefix + 'hyperParameters.txt',
                                                                            unpack=True, comments='#',usecols=(0,1,2,3,4))
    
    n_param = hyperpar1.size

    hyperpar1_new = np.zeros(n_param)
    hyperpar2_new = np.zeros(n_param)
    hyperpar3_new = np.zeros(n_param)
    hyperpar4_new = np.zeros(n_param)
   
    if params[-2] > min_freq: 
        for i in range(0,n_param):
            if numax_prior_type == 'gaussian':
                if (i == n_param-2): continue
            if params[i]-lower_error[i]*n_sigma_prior_adjust > 0:
                hyperpar1_new[i] = params[i]-lower_error[i]*n_sigma_prior_adjust
            else:
                hyperpar1_new[i] = 0.0
            hyperpar2_new[i] = params[i]+upper_error[i]*n_sigma_prior_adjust

    else:
        if params[0]-lower_error[0]*n_sigma_prior_adjust > 0:
            hyperpar1_new[0] = params[0]-lower_error[0]*n_sigma_prior_adjust
        else:
            hyperpar1_new[0] = 0.0
        hyperpar2_new[0] = params[0]+upper_error[0]*n_sigma_prior_adjust

    if numax_prior_type == 'gaussian':
        hyperpar1_new[n_param-2] = params[-2]
        hyperpar2_new[n_param-2] = np.sqrt(lower_error[-2]**2 + upper_error[-2]**2)/np.sqrt(2)*n_sigma_prior_adjust

    _,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)


    # Write an ASCII file for the priors
    
    filename = star_dir + 'background_hyperParameters_' + subdir + '.txt'

    header="""
    Hyper parameters used for setting up priors.
    Each line corresponds to a different free parameter (coordinate).
    Column #1: hyper parameter 1
    Column #2: hyper parameter 2
    Column #3: hyper parameter 3
    Column #4: hyper parameter 4
    Column #5: prior type
    """

    c = np.array([hyperpar1_new,hyperpar2_new,hyperpar3_new,hyperpar4_new,prior_type])
    np.savetxt(filename,c.T,fmt='%.3e %.3e %.1f %.1f %d',header=header)


def extract_priors_nogaussian(catalog_id,star_id,subdir,subdir_nogaussian,root_path=None):

    if isinstance(subdir,int): 
        if subdir < 10:
            subdir = '0' + str(subdir)
        else:
            subdir = str(subdir)

    data_dir,star_dir,results_dir,_ = get_working_paths(catalog_id,star_id,subdir,root_path)

    if not os.path.isfile(results_dir + prefix + 'hyperParameters.txt'):
        hyperpar1, hyperpar2 = np.loadtxt(results_dir + prefix + 'hyperParametersUniform.txt',
                                          unpack=True,comments='#',usecols=(0,1))
        hyperpar3 = np.zeros(hyperpar1.size)
        hyperpar4 = np.zeros(hyperpar1.size)
        prior_type = np.zeros(n_param)
    else:
        hyperpar1, hyperpar2, hyperpar3, hyperpar4, prior_type = np.loadtxt(results_dir + prefix + 'hyperParameters.txt',
                                                                            unpack=True, comments='#',usecols=(0,1,2,3,4))
  

    # Remove the priors related to the parameters of the Gaussian envelope (the last three in the set)

    hyperpar1_new = hyperpar1[0:-3]
    hyperpar2_new = hyperpar2[0:-3]
    hyperpar3_new = hyperpar3[0:-3]
    hyperpar4_new = hyperpar4[0:-3]
    prior_type_new = prior_type[0:-3]


    # Write an ASCII file for the priors
    
    filename = star_dir + 'background_hyperParameters_' + subdir_nogaussian + '.txt'

    header="""
    Hyper parameters used for setting up priors.
    Each line corresponds to a different free parameter (coordinate).
    Column #1: hyper parameter 1
    Column #2: hyper parameter 2
    Column #3: hyper parameter 3
    Column #4: hyper parameter 4
    Column #5: prior type
    """

    c = np.array([hyperpar1_new,hyperpar2_new,hyperpar3_new,hyperpar4_new,prior_type_new])
    np.savetxt(filename,c.T,fmt='%.3e %.3e %.1f %.1f %d',header=header)