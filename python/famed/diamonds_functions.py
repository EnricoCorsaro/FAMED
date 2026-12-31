import numpy as np
import os
import subprocess

from colorama import init as colorama_init
from colorama import Fore
from colorama import Style
from . import asteroseismic_functions as astero
from . import background_functions as bkg

__all__ = ['write_uniform_prior',
           'write_data_range',
           'run_background',
           'get_background',
           'set_peakbagging',
           'run_peakbagging',
           'run_asymptotic']

def write_uniform_prior(filename, boundaries):
    """
    Write a uniform prior hyper-parameter ASCII file to be used by DIAMONDS.

    Parameters
    ----------
    filename : str
        Full path for output file.
    boundaries : numpy ndarray, list
        A Nx2 set of lower and upper boundaries to write to file.
    """
    header="""
# Hyper parameters used for setting up uniform priors.
# Each line corresponds to a different free parameter (coordinate).
# Column #1: Minima (lower boundaries)
# Column #2: Maxima (upper boundaries) \n
"""
    np.savetxt(filename, boundaries, fmt='%.3f',header=header)

def write_data_range(filename, boundaries):
    """
    Write data boundaries for a fit to input ASCII file to be used by DIAMONDS.

    Parameters
    ----------
    filename : str
        Full path for output file.
    boundaries : array-like
        Lower and upper data range values to write to file.
    """
    np.savetxt(filename, [boundaries],fmt='%.5f')

def run_background(catalog_id, star_id, subdir, model_name, diamonds_path, prior_filename='background_hyperParameters', low_threshold=0.0, high_threshold=0.0, pca_flag=0, clean=False):
    """
    Execute the DIAMONDS Background code. 

    This function executes the background code based on DIAMONDS for multiple input models. 
    
    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    subdir : str
        The name(s) of the subfolder(s) in which the results will be stored.
    n_threads : int, default: 12
        Number of available threads for parallel processing of multiple runs.
    prior_filename : str, default: 'prior_hyperParameters'
        Root of the prior hyperparameters filename.
    """

    background_results_dir = diamonds_path/'Background'/'results'
    star_dir = background_results_dir/(catalog_id + star_id)

    # Create subdirectories for each run, if not already present

    if isinstance(subdir,str):
        n_runs = 1
    else:
        n_runs = len(subdir)    
    
    for i in range(0, n_runs):
        if n_runs == 1:
            directory = star_dir/subdir
        else:
            directory = star_dir/str(subdir[i])
        
        os.makedirs(directory, exist_ok=True)

        # Clean the current subdirectory content if requested and there is at least one file already present
        if clean:
            if os.path.isfile(directory/'background_computationParameters.txt'):
                for filename in os.listdir(directory):
                    file_path = os.path.join(directory, filename)
                    if os.path.isfile(file_path):
                        os.remove(file_path)

    cwd = os.getcwd()
    os.chdir(diamonds_path/'Background'/'build')

    output_err_filename = catalog_id + star_id + '_bkg.out'

    if n_runs == 1:
        command = './background {} {} {} {} {} {} {} {}'.format(catalog_id,star_id,subdir,model_name,prior_filename,low_threshold,high_threshold,pca_flag)
        process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)
    else:
        filename_subdir =  catalog_id + star_id + '_subdir.txt'
        with open(filename_subdir,'w') as f:
            for subdir_run in subdir:
                f.write('{}\n'.format(subdir_run))

        filename_model_name =  catalog_id + star_id + '_model_names.txt'
        with open(filename_model_name,'w') as f:
            for model_name_run in model_name:
                f.write('{}\n'.format(model_name_run))

        command = 'parallel ./background ::: {} ::: {} :::: {} ::::+ {} ::: {} ::: {} ::: {} ::: {}'.format(catalog_id,star_id,filename_subdir,filename_model_name,prior_filename,low_threshold,high_threshold,pca_flag)
        process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)
        os.remove(filename_subdir)
        os.remove(filename_model_name)
   
    if process.returncode==0:
        os.remove(output_err_filename) 
    
    os.chdir(cwd)
    flag_computation_completed = np.zeros(n_runs,dtype='int')

    if n_runs == 1:
        if os.path.isfile(star_dir/subdir/'background_parameterSummary.txt'):
            flag_computation_completed[0] = 1
    else:
        for i in range(0, n_runs):
            if os.path.isfile(star_dir/str(subdir[i])/'background_parameterSummary.txt'):
                flag_computation_completed[i] = 1

    return flag_computation_completed

def get_background(catalog_id, star_id, background_results_dir, background_run_number='00', external_background_results_dir='-99', external_background_filename_suffix='_backgroundParameters.txt'):
    """
    Retrieve the background model if previously fitted using DIAMONDS.

    This function retrieves the background name adopted during the background 
    fit with DIAMONDS, as well as its resulting fitted parameters. Currently, 
    only background fits with DIAMONDS are supported.
    
    Parameters
    ---------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler ot 'TIC' for TESS).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    background_results_dir : str
        Full path to location of the DIAMONDS Background results for this star.
    background_run_number : str or int, default: '00'
        Specific subdirectory of the background model to load. 

    Returns
    -------
    bgp : dict
        A dictionary ``{'parameters': bg_par, 'name': bg_name}``, where
        *parameters* is the array of values for the background parameters and 
        *name* is the type the background model (e.g. 'TwoHarvey' or 
        'ThreeHarveyColor')
    """
    bg_name_list = np.array(['Flat','Original','OneHarvey','OneHarveyColor','TwoHarvey','TwoHarveyColor','ThreeHarvey','ThreeHarveyColor'])

    flag_avgpsd = 0

    if external_background_results_dir == '-99':
        # First check if there is a background solution obtained from the BACKGROUND module of FAMED
        results_dir = str(background_results_dir) + '/' + catalog_id + star_id + '/summary/'
        
        all_files = os.listdir(results_dir)
        filtered_files = list(filter(lambda x : (star_id in x) and ('model' in x), all_files))
        
        if len(filtered_files) > 0:
            background_summary_filename = filtered_files[0]
            # Read background model name
            config = np.loadtxt(results_dir + background_summary_filename,max_rows=1,dtype='str',comments='#')
            bg_name = config[14]
            background_run_number = config[15]
            flag_avgpsd = int(config[16])

            # Read background model fitted parameters obtained by the Background code extension of DIAMONDS
            print(f' Reading background fit result from {Fore.LIGHTGREEN_EX}BACKGROUND{Style.RESET_ALL} module solution {Fore.LIGHTYELLOW_EX}{background_run_number}{Style.RESET_ALL}')
            bg_par = np.loadtxt(results_dir + background_summary_filename,skiprows=2, usecols=(0,))

        else:
            # Read background model fitted parameters obtained by the Background code extension of DIAMONDS
            print(' Reading background fit result from subfolder' + str(background_run_number).zfill(2))
            results_dir = str(background_results_dir) + '/' + catalog_id + star_id + '/' + str(background_run_number).zfill(2) + '/'
            bg_par, _, _ = bkg.get_background_params(results_dir)

            # Read background model name
            if os.path.isfile(background_results_dir/(catalog_id + star_id)/str(background_run_number).zfill(2)/'background_computationParameters.txt'):
                bg_name = bkg.get_background_name(results_dir)
            else:
                config = np.loadtxt(background_results_dir/(catalog_id + star_id)/str(background_run_number).zfill(2)/'background_configuringParameters.txt',dtype='str',comments='#')
                bg_name = config[-2]

        # Apply the following in case the background name is not listed among the
        # computation parameters of the Background fit (e.g. an older version of
        # DIAMONDS was used for the Background fit).
        bg_name_npar = np.array([1,3,3,5,5,7,7,9])
        bg_name_flag = np.array([1,0,0,1,0,1,0,1])

        tmp_match = np.where(bg_name_list == bg_name)[0]
        if len(tmp_match) < 1:
            n_bg_par = len(bg_par)-3
            tmp_match2 = np.where((bg_name_npar == n_bg_par) & (bg_name_flag == 1))[0]
            bg_name = bg_name_list[tmp_match2[0]]
    else:
        # In this case the user has required to adopt an external background, not fitted using the Background code extension of Diamonds.
        # Read background model fitted parameters and background name
        print(f' {Fore.LIGHTYELLOW_EX}Using an external background fit provided by the user{Style.RESET_ALL}\n')
        
        bg_variables = np.loadtxt(external_background_results_dir/(catalog_id + star_id + external_background_filename_suffix),dtype='str')
        bg_name = bg_variables[0]
        tmp_match = np.where(bg_name_list == bg_name)[0]

        if len(tmp_match) < 1:
            raise NameError(f' {Fore.LIGHTRED_EX}There is no background model recognized by PeakBagging with the name {bg_name}{Style.RESET_ALL}')
        else:
            bg_par = bg_variables[1:].astype(np.float)

    print(f' Background model name: {Fore.LIGHTCYAN_EX}{bg_name}{Style.RESET_ALL}\n')

    bgp = {'parameters':    bg_par,
           'name':          bg_name,
           'flag_avgpsd':   flag_avgpsd}

    return bgp


def set_peakbagging(catalog_id, star_id, bgp, diamonds_path, background_data_dir, background_results_dir, external_background_results_dir, dnu_cl2=9, dnu_agb=3.2, n_dnu_envelope=4.5, n_sigma_envelope=4.5, n_sigma_envelope_cl=2.5, n_sigma_envelope_tip=1.2, numax_threshold=300, numax_coeff_low=0.267, numax_coeff_high=0.22, numax_exponent_low=0.76, numax_exponent_high=0.797, force=False):
    """
    Verify or create the proper folder structure for DIAMONDS PeakBagging.

    Verifies that the peakbagging folder is properly set up for running DIAMONDS
    PeakBagging fits. If the setup is missing, this function will prepare it for
    you, based on the computation of a background model with DIAMONDS as a 
    previous step. Currently, only background fits with DIAMONDS are supported.

    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    bgp : dict
        A dictionary ``{'parameters': bg_par, 'name': bg_name}``, where
        *parameters* is the array of values for the background parameter and
        *name* is the type the background model (e.g. 'TwoHarvey' or 
        'ThreeHarveyColor')
    diamonds_path : str
        Path to the local DIAMONDS installation folder that contains the 
        PeakBagging and Background packages.    
    background_data_dir : str
        Path to the folder that contains the PSD dataset used for the
        background fit.    
    background_results_dir : str
        Path to the folder that contains the results of the background fit as
        obtained by the DIAMONDS+Background code.    
    external_background_results_dir : str
        Path to the folder that contains the dataset and results of the background fit as
        obtained by a code different than the DIAMONDS+Background code.    
    dnu_cl2 : float, default: 9
        Threshold value of `dnu` that identifies that stars are in the red clump.
    dnu_agb : float, default: 3.15
        Threshold value of `dnu` that separates clump stars from evolved RGB and
        early AGB stars.
    n_dnu_envelope : float, default: 4.5
        The maximum number of times `dnu` to set the envelope width.
    n_sigma_envelope : float, defualt: 4.5
        The number of times the standard deviation of the Gaussian mode envelope
        to set the total frequency range on either side of `numax`.
    n_sigma_envelope_cl : float, default: 2.5
        The number of times the standard deviation of the Gaussian mode envelope
        to set the total frequency range on either side of `numax` for stars 
        identified as clump stars.
    n_sigma_envelope_tip: float, default: 1.2
        The number of times the standard deviation of the Gaussian mode envelope
        to set the total frequency range on either side of `numax` for stars 
        identified as being near the tip of the RGB.
    numax_threshold : float, default: 300
        Threshold in `numax` which roughly separates RGB stars from subgiant
        and main sequence stars. 
    numax_coeff_low : float, default: 0.267 
        Power law coefficient used for stars below *numax_threshold*.
    numax_coeff_high : float, default: 0.22 
        Power law coefficient used for stars above *numax_threshold*.
    numax_exponent_low : float, default: 0.76
        Power law exponent used for stars below *numax_threshold*.
    numax_exponent_high : float, default0.797
        Power law exponent used for stars above *numax_threshold*.
    """
    peakbagging_results_dir = diamonds_path/'PeakBagging'/'results'
    peakbagging_data_dir  = diamonds_path/'PeakBagging'/'data'
    bg_par = bgp['parameters']
    flag_avgpsd = bgp['flag_avgpsd']

    if not os.path.isfile(peakbagging_data_dir/(catalog_id + star_id + '.txt')) or force:
       
        # Check whether the PSD dataset has to be read from an external source 
        if external_background_results_dir == '-99':
            freq,psd = np.loadtxt(background_data_dir/(catalog_id + star_id + '.txt')).T
        else:
            freq,psd = np.loadtxt(external_background_results_dir/(catalog_id + star_id + '.txt')).T

        # Trim the global PSD of the star, used for the background fit, to a
        # narrower frequency region centered around nuMax
        numax = bg_par[len(bg_par)-2]
        sig_env = bg_par[len(bg_par)-1]
        dnu = astero.compute_dnu_scaling(numax, numax_threshold, numax_coeff_low, numax_coeff_high, numax_exponent_low, numax_exponent_high)

        if dnu <= dnu_cl2:
            if dnu <= dnu_agb:
                width_factor = n_sigma_envelope_tip
            else:
                width_factor = n_sigma_envelope_cl
        else:
            width_factor = n_sigma_envelope

        if n_dnu_envelope*dnu < sig_env*width_factor:
            env_width = sig_env*width_factor
        else:
            env_width = n_dnu_envelope*dnu

        lower_bound = numax - env_width
        upper_bound = numax + env_width

        tmp_clipping = np.where((freq >= lower_bound) & (freq <= upper_bound))[0]

        freq_pb = freq[tmp_clipping]
        psd_pb = psd[tmp_clipping]

        filename = peakbagging_data_dir/(catalog_id + star_id + '.txt')
        os.makedirs(os.path.dirname(filename), exist_ok=True)
        with open(filename, 'w') as f:
            for i in range(0,len(freq_pb)):
                f.write('{}    {}\n'.format(freq_pb[i],psd_pb[i]))

    if not os.path.isfile(peakbagging_results_dir/(catalog_id + star_id)/'backgroundParameters.txt'):
        filename = peakbagging_results_dir/(catalog_id + star_id)/'backgroundParameters.txt'
        os.makedirs(os.path.dirname(filename), exist_ok=True)
        with open(filename, 'w') as f:
            f.write("""
# Configuring parameters for background model of {}{}
# These parameters are the median values of the result derived
# from the Background code based on DIAMONDS.\n
            """.format (catalog_id,star_id))
            for par in bg_par[:-3]:
                f.write('{}\n'.format(par))

    if not os.path.isfile(peakbagging_results_dir/(catalog_id + star_id)/'gaussianEnvelopeParameters.txt'):
        with open(peakbagging_results_dir/(catalog_id + star_id)/'gaussianEnvelopeParameters.txt','w') as f:
            f.write("""
# Parameters of the Gaussian envelope fit for background model of {}{}
# Row #1: height
# Row #2: numax
# Row #3: sigma_env\n
            """.format(catalog_id,star_id))
            for par in bg_par[-3:]:
                f.write('{}\n'.format(par))

    if not os.path.isfile(peakbagging_results_dir/(catalog_id + star_id)/'NyquistFrequency.txt'):
        if external_background_results_dir == '-99':
            if flag_avgpsd == 0:
                subprocess.call(('cp {} {}'.format(background_results_dir/(catalog_id + star_id)/'NyquistFrequency.txt',peakbagging_results_dir/(catalog_id + star_id))),shell=True)
            else:
                subprocess.call(('cp {} {}'.format(background_results_dir/(catalog_id + star_id + '_avg')/'NyquistFrequency.txt',peakbagging_results_dir/(catalog_id + star_id))),shell=True)
        else:
            subprocess.call(('cp {} {}'.format(external_background_results_dir/(catalog_id + star_id + '_NyquistFrequency.txt'),peakbagging_results_dir/(catalog_id + star_id)/'NyquistFrequency.txt')),shell=True)

def run_peakbagging(catalog_id, star_id, parameters, flag_peaktest, flag_asymptotic, flag_bglevel, dp, diamonds_path, n_threads=12, prior_filename='prior_hyperParameters', merge=False, clean=False):
    """
    Execute the DIAMONDS PeakBagging code. 

    This function executes the peakbagging code based on DIAMONDS for different
    kind of fits, as determined by the input flags. These flags differentiate 
    between uni-modal, multi-modal, peak testing, and sliding pattern fits.
    
    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    parameters : dict
        A dictionary with the parameters of the specific run.
    flag_peaktest: int
        Flag used to indicate running as a peak test.
    flag_asymptotic : int
        Flag used to indicate running a sliding pattern fit.
    flag_bglevel : int
        Flag used to write the background fit level out to an ASCII file.
    dp : dict
        Dictionary containing the DIAMONDS configuring parameters. See DIAMONDS
        documentation for full description of parameters.
    diamonds_path : str
        Path to the local DIAMONDS installation folder that contains the 
        PeakBagging package.
    n_threads : int, default: 12
        Number of available threads for parallel processing of multiple runs.
    prior_filename : str, default: 'prior_hyperParameters'
        Root of the prior hyperparameters filename.
    merge : bool, default: False
        Merge
    clean : bool, default: False
        Activate if the output results folder has to be emptied before running the fit 

    Returns
    -------
    flag_run_completed : bool
        Returns ``True`` if PeakBagging ran successfully

    """
    # Setup DIAMONDS configuring parameters
    peakbagging_results_dir = diamonds_path/'PeakBagging'/'results'
    star_dir = peakbagging_results_dir/(catalog_id + star_id)
    nsmc_filename = star_dir/parameters['subdir']/'NSMC_configuringParameters.txt'
    xmeans_filename = star_dir/parameters['subdir']/'Xmeans_configuringParameters.txt'
    fwhm_minimum = np.min(parameters['fwhm'])

    
    # Uni-modal peak bagging or peak testing for FWHM fit
    if ((fwhm_minimum < 0) and (flag_peaktest == 0)) or (flag_peaktest == 2):
        nsmc_keys = ['n_live_test','n_live_end_test','max_draw_attempts','n_initial_it','n_it_same_clust','enlarg_fraction','shrinking_rate','termination_factor','max_nested_it']
        nsmc_parameters = [dp.get(key) for key in nsmc_keys ]
        xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster']]

    # Peak testing
    if flag_peaktest == 1:
        nsmc_keys = ['n_live_test','n_live_end_test','max_draw_attempts','n_initial_it','n_it_same_clust','enlarg_fraction','shrinking_rate','termination_factor_test','max_nested_it']
        nsmc_parameters = [dp.get(key) for key in nsmc_keys ]
        xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster']]
        
    # Multi-modal peak bagging
    if (fwhm_minimum >= 0) & (flag_peaktest == 0) & (flag_asymptotic == 0):
        nsmc_keys = ['n_live','n_live_end','max_draw_attempts','n_initial_it','n_it_same_clust','enlarg_fraction','shrinking_rate','termination_factor','max_nested_it']
        nsmc_parameters = [dp.get(key) for key in nsmc_keys ]

        if parameters['duplet']:
            xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster_duplet']]
        else:
            xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster']]

    # Sliding pattern fit
    if flag_asymptotic == 1:
        nsmc_keys = ['n_live','n_live_end','max_draw_attempts','n_initial_it','n_it_same_clust','enlarg_fraction','shrinking_rate','termination_factor','max_nested_it']
        nsmc_parameters = [dp.get(key) for key in nsmc_keys ]
        xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster']]

    with open(nsmc_filename, 'w') as f:
        f.write("\n".join(map(str,nsmc_parameters)))
    with open(xmeans_filename, 'w') as f:
        f.write("\n".join(map(str,xmeans_parameters)))


    # Create subdirectories for each run, if not already present
    if isinstance(parameters['run'],str):
        n_runs = 1
        directory = star_dir/parameters['subdir']/str(parameters['run'])
        os.makedirs(directory, exist_ok=True)
    
        # Clean the subdirectory content if requested and there is at least one file already present
        if clean:
            if os.path.isfile(directory/'peakbagging_computationParameters.txt'):
                for filename in os.listdir(directory):
                    file_path = os.path.join(directory, filename)
                    if os.path.isfile(file_path):
                        os.remove(file_path)
    else:
        n_runs = len(parameters['run'])    
        for i in range(0, n_runs):
            directory = star_dir/parameters['subdir']/str(parameters['run'][i])
            os.makedirs(directory, exist_ok=True)

            # Clean the current subdirectory content if requested and there is at least one file already present
            if clean:
                if os.path.isfile(directory/'peakbagging_computationParameters.txt'):
                    for filename in os.listdir(directory):
                        file_path = os.path.join(directory, filename)
                        if os.path.isfile(file_path):
                            os.remove(file_path)

    cwd = os.getcwd()
    os.chdir(diamonds_path/'PeakBagging'/'build')

    if n_runs > 1:
        n_chunks = int(np.ceil(n_runs*1.0/n_threads))
        start_indices = np.zeros(n_chunks,dtype='int')
        end_indices = np.zeros(n_chunks,dtype='int')
        start_index = 0
        
        if n_runs >= n_threads:
            # Estimate how many chunks to divide the total run set into
            end_index = n_threads
            start_indices[0] = start_index
            end_indices[0] = end_index

            for j in range(1, n_chunks):
                if j == n_chunks-1:
                    start_index = end_index
                    end_index = n_runs 
                    start_indices[j] = start_index
                    end_indices[j] = end_index
                else:
                    start_index = end_index
                    end_index = end_index + n_threads
                    start_indices[j] = start_index
                    end_indices[j] = end_index
        else:
            start_indices[0] = start_index
            end_indices[0] = n_runs
            
        for j in range(0, n_chunks):
            start_index = start_indices[j]
            end_index = end_indices[j]

            if merge:
                filename_run =  catalog_id + star_id + '_run_indices.txt'
                with open(filename_run,'w') as f:
                    for run in parameters['run'][start_index:end_index]:
                        f.write('{}\n'.format(run))

                filename_bg =  catalog_id + star_id + '_bg_names.txt'
                with open(filename_bg,'w') as f:
                    for bg in parameters['background'][start_index:end_index]:
                        f.write('{}\n'.format(bg))

                filename_prior = catalog_id + star_id + '_prior_filenames.txt'
                with open(filename_prior,'w') as f:
                    for i in range(0,end_index-start_index+1):
                        f.write('{}\n'.format(prior_filename))

                filename_fwhm = catalog_id + star_id + '_linewidths.txt'
                with open(filename_fwhm,'w') as f:
                    for fwhm in parameters['fwhm'][start_index:end_index]:
                        f.write('{}\n'.format(fwhm))

                output_err_filename = catalog_id + star_id + '_' + parameters['subdir'] + '_parallel.out'
                command = 'parallel ./peakbagging ::: {} ::: {} ::: {} :::: {} ::::+ {} ::::+ {} ::::+ {} ::: {} ::: {} ::: {}'.format(catalog_id,star_id,parameters['subdir'],filename_run,filename_bg,filename_prior,filename_fwhm,flag_peaktest,flag_asymptotic,flag_bglevel)
                process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)
                os.remove(filename_run)
                os.remove(filename_bg)
                os.remove(filename_prior)
                os.remove(filename_fwhm)
            else:
                with open(parameters['filename_run']+'.txt','w') as f:
                    for run in parameters['run'][start_index:end_index]:
                        f.write('{}\n'.format(run))

                output_err_filename =  catalog_id + star_id + '_' + parameters['subdir'] + '_'+ parameters['filename_run'] + '_parallel.out'
                command='parallel ./peakbagging ::: {} ::: {} ::: {} :::: {}.txt ::: {} ::: {} ::: {} ::: {} ::: {} ::: {}'.format(catalog_id,star_id,parameters['subdir'],parameters['filename_run'],parameters['background'],prior_filename,parameters['fwhm'],flag_peaktest,flag_asymptotic,flag_bglevel)
                process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)
                os.remove(parameters['filename_run']+'.txt')

    else:
        output_err_filename = catalog_id + star_id + '_' + parameters['subdir'] + '_' + str(parameters['run']) + '.out'
        command = './peakbagging {} {} {} {} {} {} {} {} {} {}'.format(catalog_id,star_id,parameters['subdir'],parameters['run'],parameters['background'],prior_filename,parameters['fwhm'],flag_peaktest,flag_asymptotic,flag_bglevel)
        process = subprocess.run(command,shell=True,stdout=open(output_err_filename,'w'),stderr=subprocess.STDOUT)

    if process.returncode==0:
        os.remove(output_err_filename)
    os.chdir(cwd)
    flag_computation_completed = np.zeros(len(parameters['run']),dtype='int')

    for i in range(0, len(parameters['run'])):
        if os.path.isfile(star_dir/parameters['subdir']/str(parameters['run'][i])/'peakbagging_parameterSummary.txt'):
            flag_computation_completed[i] = 1

    return flag_computation_completed


def run_asymptotic(catalog_id, star_id, parameters, numax, ell, dp, diamonds_path, prior_filename='prior_hyperParameters',clean=False):
    """
    Execute the DIAMONDS Asymptotic code. 

    This function executes the asymptotic code based on DIAMONDS for different 
    asymptotic relations as given by the input angular degree. Radial (l=0) and
    dipole (l=1) modes are supported. 
    
    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    parameters : dict
        A dictionary with the parameters of the specific run.
    numax : float
        The frequency of maximum oscillation.
    ell : int
        The degree of the modes, either 0 or 1.
    dp : dict
        Dictionary containing the DIAMONDS configuring parameters. See DIAMONDS
        documentation for full description of parameters.
    diamonds_path : str
        Path to the local DIAMONDS installation folder that contains the
        PeakBagging and Asymptotic packages.
    prior_filename : str, default: 'prior_hyperParameters'
        Root of the prior hyperparameters filename.
    clean : bool, default: False
        Activate if the output results folder has to be emptied before running the fit 
 
    Returns
    -------
    flag_computation_completed : bool
        Returns True if the Asymptotic code ran successfully

    """
    peakbagging_results_dir = diamonds_path/'PeakBagging'/'results'
    asymptotic_path = diamonds_path/'Asymptotic'/'build'
    star_dir = peakbagging_results_dir/(catalog_id+star_id)
    nsmc_filename = star_dir/parameters['subdir']/'NSMC_configuringParameters.txt'
    xmeans_filename = star_dir/parameters['subdir']/'Xmeans_configuringParameters.txt'
    nsmc_keys = ['n_live','n_live_end','max_draw_attempts','n_initial_it','n_it_same_clust','enlarg_fraction','shrinking_rate','termination_factor','max_nested_it']
    nsmc_parameters = [dp.get(key) for key in nsmc_keys ]
    xmeans_parameters = [dp['min_ncluster'], dp['max_ncluster']]

    with open(nsmc_filename, 'w') as f:
        f.write("\n".join(map(str,nsmc_parameters)))
    with open(xmeans_filename, 'w') as f:
        f.write("\n".join(map(str,xmeans_parameters)))

    if not os.path.isdir(star_dir/parameters['subdir']/parameters['run']):
        subprocess.call(['mkdir',star_dir/parameters['subdir']/parameters['run']])
    if not os.path.isdir(star_dir/parameters['subdir']/'data'):
        subprocess.call(['mkdir',star_dir/parameters['subdir']/'data'])

    # Clean the subdirectory content if requested and there is at least one file already present
    if clean:
        directory = star_dir/parameters['subdir']/parameters['run']
        if os.path.isfile(directory/'asymptotic_computationParameters.txt'):
            for filename in os.listdir(directory):
                file_path = os.path.join(directory, filename)
                if os.path.isfile(file_path):
                    os.remove(file_path)

    # Add in logger here to say path is changing and what it is changed to etc.
    cwd = os.getcwd()
    os.chdir(asymptotic_path)
    output_err_filename = catalog_id + star_id + '_' + parameters['subdir'] + '_' + parameters['run'] + '.out'

    subprocess.call(['./asymptotic', catalog_id, star_id, parameters['subdir'], 
                    parameters['run'], prior_filename, str(numax), str(ell)],
                    stdout=open(output_err_filename,'w'), stderr=subprocess.STDOUT)

    os.remove(output_err_filename)
    os.chdir(cwd)
    
    flag_computation_completed = False
    if os.path.isfile(star_dir/parameters['subdir']/parameters['run']/'peakbagging_parameterSummary.txt'): 
        flag_computation_completed = True

    return flag_computation_completed
