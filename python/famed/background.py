 # Python suite for execution and output handling of the Background code extension of DIAMONDS.
 #
 # Main Usage: 
 #   import background as bkg
 #   bkg.background_plot('KIC','012008916','00')        # To plot the background fit of the tutorial RGB star KIC012008916
 #   bkg.background_mpd('KIC','012008916','00')         # To plot the marginal probability distributions for the background parameters 
 #                                                        of the tutorial RGB star KIC012008916
 #   bkg.set_background_priors('KIC','012008916',162,'ThreeHarvey’,0)       # To generate priors and configuring parameters to run the background fit
 # ------------------------------------------------------------------------------------------------------

import numpy as np, matplotlib.pyplot as plt, glob, os
import subprocess
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib as mpl
#import star_privateer as sp # Requires star-privateer v=1.1.4
pi=np.pi
prefix = 'background_'

def smooth(x, window_len=11, window='hanning'):
    """
    Author: Jean McKeever
    email: jean.mckeever@yale.edu
    Created: December 2020
    
    Smooth the data using a window with requested size.
    
    This method is based on the convolution of a scaled window with the signal.
    The signal is prepared by introducing reflected copies of the signal 
    (with the window size) in both ends so that transient parts are minimized
    in the begining and end part of the output signal.
    
    :param x: The input signal 
    :type x: array
    :param window_len: The dimension of the smoothing window; should be an odd
                       integer
    :type window_len: int
    :param window: The type of window from 'flat', 'hanning', 'hamming', 
                   'bartlett', 'blackman'. Flat window will produce a moving 
                   average smoothing.
    :type window: str
    :return The smoothed signal  
    :rtype array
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

#def mean_psd(time, flux, len_chunk=90) :
#    """
#    Author: Sylvain Breton
#    email: sylvain.breton@inaf.it
#    Created: 22 Nov 2024
#    INAF-OACT
#
#    Compute mean PSD of a light curve, by subdividing it
#    into chunks of equal length. The light curve sampling
#    is assumed to be regular.
#   
#    Parameters
#    ----------
#    param time: ndarray
#      Input time vector in days
#   
#    param flux: ndarray
#      Input flux of the light curve in ppm
#     
#    param len_chunk: float
#      Length of the chunks in days.
#      Optional, default 90
#     
#    Returns
#    -------
#    tuple of arrays
#      A tuple with frequency and power spectral density
#      vectors.
#    """
#    dt = np.median (np.diff(time))
#    size_chunk = int(len_chunk / dt)
#    n_chunk = time.size // size_chunk
#   
#    # Removing the final points of the time series
#    # to have the length being a multiple of n_chunk
#    # and reshaping
#    time = time[:size_chunk*n_chunk].reshape((n_chunk, size_chunk))
#    flux = flux[:size_chunk*n_chunk].reshape((n_chunk, size_chunk))
#   
#    # Initialising with first chunk
#    freq, psd = sp.compute_lomb_scargle (time[0], flux[0],
#                                         return_frequency_vector=True,
#                                         normalisation="psd")
#    for t_chunk, f_chunk in zip (time, flux) :
#        _, aux = sp.compute_lomb_scargle (t_chunk, f_chunk,
#                                          return_frequency_vector=True,
#                                          normalisation="psd")
#        psd += aux
#    psd /= n_chunk
#    return freq*1e6, psd, n_chunk*1.0

def get_numax(teff,logg):
    """
    Author: Enrico Corsaro
    email: enrico.corsaro@inaf.it
    Created: June 2022
    INAF-OACT

    This method provides as output an estimate of nuMax (frequency of maximum oscillation power) based on 
    input values of effective temperature and surface gravity. The estimate relies on the scaling relation suggested
    by Brown et al. 1991 (see also Kjeldsen & Bedding 1995, Garcia & Ballot 2019).
    
    :param teff: Stellar effective temperature in Kelvin
    :type teff: float

    :param logg: Stellar surface gravity in dex
    :type logg: float

    """

    logg_sun = 4.43775      # log g is in dex and g has to be in cgs units
    numax_sun = 3150.0
    teff_sun = 5777.0
    numax = numax_sun * 10**(logg - logg_sun) / np.sqrt(teff_sun/teff)
    return numax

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
        hyperpar1, hyperpar2, hyperpar3, hyperpar4, prior_type = np.loadtxt(results_dir + prefix + 'hyperParameters.txt',unpack=True, comments='#',usecols=(0,1,2,3,4))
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

    print(' ----------------------------------------------------------------- ')
    print(' The background model adopted for ' + catalog_id + star_id + ' is ' + bg_name)
    print(' ----------------------------------------------------------------- ')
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

    if not os.path.isfile(results_dir + prefix + 'parameterSummary.txt'):
        print(' Background fit did not produce Summary file.\n Using sampling evolution and posterior values to compute results.\n')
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
        lower_error = params - lowerpar
        upper_error = upperpar - params

    return params,lower_error,upper_error


def print_background_params(catalog_id,star_id,subdir,root_path=None):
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

    n_param = params.size
    for parnumb in range(0,n_param):
        print(" {}: {}, Lower error: {}, Upper error: {}".format(terminal_labels[parnumb],"{:e}".format(params[parnumb]),"{:e}".format(lower_error[parnumb]),"{:e}".format(upper_error[parnumb])))



def background_function(params,freq,model_name,star_dir):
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

    :param model_name: the name of the background model to generate the predictions
    :type model_name: str

    :param star_dir: the path of the folder containing the configuring parameters and results of the given star.
    This is required in order to retrieve the actual Nyquist frequency used within the computation
    :type stellar_directory: str

    """

    if model_name == 'FlatNoGaussian':
        w = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'Flat':
        w,hg,numax,sigma = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarveyNoGaussian':
        w,amp_gran1,freq_gran1 = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'Original':
        w,amp_gran_original,freq_gran_original,hg,numax,sigma = params
        amp_long,freq_long,amp_gran1,freq_gran1,amp_gran2,freq_gran2,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarvey':
        w,amp_gran1,freq_gran1,hg,numax,sigma = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,0,1,1

    if model_name == 'OneHarveyColor':
        w,amp_color,freq_color,amp_gran1,freq_gran1,hg,numax,sigma = params
        amp_long,freq_long,amp_gran2,freq_gran2,amp_gran_original,freq_gran_original,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1

    if model_name == 'TwoHarveyNoGaussian':
        w,amp_gran1,freq_gran1,amp_gran2,freq_gran2 = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,amp_color,freq_color,hg,numax,sigma,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1,0,1,1

    if model_name == 'TwoHarvey':
        w,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,amp_color,freq_color,hg2,numax2,sigma2 = 0,1,0,1,0,1,0,1,1

    if model_name == 'TwoHarveyColor':
        w,amp_color,freq_color,amp_gran1,freq_gran1,amp_gran2,freq_gran2,hg,numax,sigma = params
        amp_long,freq_long,amp_gran_original,freq_gran_original,hg2,numax2,sigma2 = 0,1,0,1,0,1,1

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
    nyq = np.loadtxt(star_dir + 'NyquistFrequency.txt')
    r = (np.sinc(0.5 * freq/nyq))**2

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

    if params == None:
        params,lower_error,upper_error = get_background_params(catalog_id,star_id,results_dir)
    else:
        params = params

    # -------------------------------------------------------------------------------------------------------
    # Define some general parameters useful within the computations
    # -------------------------------------------------------------------------------------------------------
    numax = params[-2]
    dnu = 0.267*numax**0.760
    freqbin = freq[1]-freq[0]
    width = dnu/freqbin
    win_len=int(width)
    if win_len % 2 == 0: win_len += 1
    psd_smth = smooth(psd,window_len=win_len,window='flat')

    # -------------------------------------------------------------------------------------------------------
    # Plot the region of PSD containing the fitted background components
    # -------------------------------------------------------------------------------------------------------
    pdf = PdfPages(star_dir + catalog_id + star_id + '_' + subdir + '_Background.pdf')
    b1,b2,h_long,h_gran1,h_gran2,h_gran_original,g,g2,w,h_color=background_function(params,freq,model_name,star_dir)
  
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
        print(" No marginal probability distributions are available.\n Using sampling evolution to plot standard histograms for each parameter.\n") 
        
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
                print(" No marginal probability distribution produced for the parameter {} ({}).\n Plotting a standard histogram instead.".format('0'+ parstr, terminal_labels[parnumb]))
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


def set_background_priors(catalog_id,star_id,numax,model_name,numax2=None,subdir=0,root_path=None,execute=False,maxNiterations=0):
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

    :param subdir: the name for the subfolder to contain the fitting results
    :type subdir: str or int

    :param root_path: the path of the root folder containing the code
    :type root_path: str

    :param execute: a boolean specifying whether the code has to be executed right after the priors are generated
    :type execute: bool

    :param maxNiterations: the maximum number of iterations in the nested sampling process
    :type maxNIterations: int
    """ 

    print(' ---------------------------------------------- ')
    print(' Creating Background priors for ' + catalog_id + star_id)
    print(' ---------------------------------------------- ')
 
    if isinstance(subdir,int): 
        if subdir < 10:
            subdir = '0' + str(subdir)
        else:
            subdir = str(subdir)

    data_dir,star_dir,results_dir,local_path = get_working_paths(catalog_id,star_id,subdir,root_path)
    freq,psd = get_background_data(catalog_id,star_id,data_dir)

    dnu = 0.267*numax**0.760
    lower_numax = numax - dnu*1.5
    upper_numax = numax + dnu*1.5
   

    # Obtain an estimate of the envelope width from its correlation with nuMax

    sigma = np.exp(-1.46182 + 0.877656*np.log(numax))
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
    print(' W Gradient (%) = ',gradient_w*100)

    if gradient_w*100 >= 50.:
        lower_white_noise = white_noise - 0.5 * white_noise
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
    
    if model_name == 'OneHarveyNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])
    
    if model_name == 'TwoHarveyNoGaussian':
        lower_nu_g1 = np.min(freq)
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_g1, upper_amp_g1, lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, 
                        lower_nu_g2, upper_nu_g2])
    
    if model_name == 'ThreeHarveyNoGaussian':
        boundaries = np.array([lower_white_noise, upper_white_noise, lower_amp_rot, upper_amp_rot, lower_nu_rot, upper_nu_rot, lower_amp_g1, upper_amp_g1, 
                        lower_nu_g1, upper_nu_g1, lower_amp_g2, upper_amp_g2, lower_nu_g2, upper_nu_g2])
    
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
            raise ValueError("Background model name has to match the presence of a secondary component")

    # Write an ASCII file for the priors
    
    filename = star_dir + 'background_hyperParameters_' + subdir + '.txt'

    header="""
    Hyper parameters used for setting up uniform priors.
    Each line corresponds to a different free parameter (coordinate).
    Column #1: Minima (lower boundaries)
    Column #2: Maxima (upper boundaries)
    """

    boundaries = np.reshape(np.array(boundaries),(int(len(boundaries)/2),2))
    np.savetxt(filename, boundaries,fmt='%.3e',header=header)


    # Write an ASCII file for the nested sampler configuring parameters.

    filename = star_dir + 'NSMC_configuringParameters.txt'
    if maxNiterations == 0:
        NSMC_array = np.array([500, 500, 50000, 1000, 50, 1.5363, 0.0, 1.0])
    else:
        if isinstance(maxNiterations,int) & (maxNiterations > 0):
            NSMC_array = np.array([500, 500, 50000, 1000, 50, 1.5363, 0.0, 1.0, maxNiterations])
        else:
            NSMC_array = np.array([500, 500, 50000, 1000, 50, 1.5363, 0.0, 1.0])

    np.savetxt(filename, NSMC_array.T,fmt='%.1f')


    # Write a file with the value of the Nyquist

    filename = star_dir + 'NyquistFrequency.txt'
    os.makedirs(os.path.dirname(filename), exist_ok=True)
    with open(filename, 'w') as f:
        f.write('{}'.format(np.max(freq)))


    # Write a file with the parameters for the X means clustering algorithm.

    filename = star_dir + 'Xmeans_configuringParameters.txt'
    xmeans_array = np.array([3, 6])
    np.savetxt(filename, xmeans_array.T,fmt='%d')


    # If requested, automatically execute the run after generating the priors
    
    prior_filename = 'background_hyperParameters'
    low_threshold = 0.0
    high_threshold = 0.0
    pca_flag = 0


    cwd = os.getcwd()
    background_path = local_path + 'build/'
    os.chdir(background_path)

    if execute:
        output_err_filename = catalog_id + star_id + '_' + subdir + '.out'
        command = './background {} {} {} {} {} {} {} {}'.format(catalog_id,star_id,subdir,model_name,prior_filename,low_threshold,high_threshold,pca_flag)
        process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)

    os.chdir(cwd)