import numpy as np
import os
import shutil
import subprocess
import glob
import pickle
import time as t
import matplotlib.pyplot as plt
from colorama import init as colorama_init
from colorama import Fore
from colorama import Style

from scipy.interpolate import interp1d
from uncertainties import ufloat
from pathlib import Path

from .bidimensional_acf import (
    calculate_relative_power,
    calculate_bidimensional_ACF,
    collapse_ACF,
    evaluate_FAPs,
    numax_estimate_ACF,
)

from .coefficients_variation import (
    calculate_CoVs,
    smooth_CoVs,
    evaluate_FAPs,
    numax_estimate_CoV,
)

from .star_object import *
from .utils import *

from . import diamonds_functions as diamonds
from . import asteroseismic_functions as astero
from . import plotting_functions as famed_plots
from . import background_functions as bkg

__all__ = ['Background']

class Background(FamedStar):
    """
    FamedStar sub-class specific to the running of the BACKGROUND modality.    

    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    background_fit : bool
        A flag to specify whether the background fit has to be activated. Set to True by default.
    """

    def __init__(self, catalog_id, star_id, background_fit=True):
        FamedStar.__init__(self, catalog_id, star_id, background_fit=background_fit)

        #colorama_init(autoreset=True)
        colorama_init()

        if self.cp.print_on_screen:
            print('----------------------------------------------------')
            print(f' Performing {Fore.GREEN}BACKGROUND{Style.RESET_ALL} modality for {Fore.LIGHTRED_EX}' + catalog_id + ' ' + star_id + f'{Style.RESET_ALL}.')
            print('----------------------------------------------------')
            print(' ')

        if not os.path.isdir(self.cp.background_star_dir):
            os.makedirs(self.cp.background_star_dir,exist_ok=True)
        if not os.path.isdir(self.cp.background_star_dir/self.cp.figs_subdir):
            os.makedirs(self.cp.background_star_dir/self.cp.figs_subdir,exist_ok=True)
        if not os.path.isdir(self.cp.background_star_dir/self.cp.summary_subdir):
            os.makedirs(self.cp.background_star_dir/self.cp.summary_subdir,exist_ok=True)

        self.modality='BACKGROUND'

        # Copy the configuring parameters to the summary/ directory

        target_dir = self.cp.background_star_dir/self.cp.summary_subdir
        if self.cp.local_config:
            shutil.copy('famed_config.yml',target_dir/('famed_config_'+self.catalog_id + self.star_id + '_BACKGROUND.yml'))
        else:
            shutil.copy(self.cp.famed_path/'famed_config.yml',target_dir/('famed_config_'+self.catalog_id + self.star_id + '_BACKGROUND.yml'))
        shutil.copy(self.cp.configuring_parameters_file,target_dir/('famed_configuring_parameters_'+self.catalog_id + self.star_id + '_BACKGROUND.txt'))

        # Prepare datasets for the analysis
        # First build the full PSD and then the averaged PSD. Both can be used for the inference process
        # If the length of the light curve is not larger than two times the input light curve chunk length, then the averaged PSD will coincide with the full PSD.
        
        self.n_lc_chunks, self.lc_length, self.nyquist = bkg.prepare_background_data(catalog_id,star_id,self.cp.diamonds_path,self.cp.lc_subdir,self.cp.lc_chunk_length)

        if self.cp.print_on_screen:
            print(f" The stellar PSD has a Nyquist frequency of {Fore.LIGHTCYAN_EX}{self.nyquist:.1f}{Style.RESET_ALL} uHz.\n")
            
            if self.cp.integration_frequency != 0.0:
                print(f" The integration frequency differs from the Nyquist frequency and it is set to {Fore.LIGHTCYAN_EX}{self.integration_frequency:.1f}{Style.RESET_ALL} uHz.\n")

        accepted_prior_type = ['uniform','gaussian','supergaussian']
        if self.cp.numax_prior_type not in accepted_prior_type:
            raise Exception (f"{Fore.LIGHTRED_EX}Invalid prior type for nuMax, choose one in {', '.join(accepted_prior_type)}{Style.RESET_ALL}")


    def make_guess(self, teff=None, logg=None, numax_guess=None, force=False):
        """
        Evaluates guesses for the frequency of maximum oscillation power directly from the power spectral density
        by means of different methodologies, such as 2D autocorrelation function, coefficients of variation, scaling
        relations.
        
        logg: float
            Surface gravitiy of the star in logarithmic dex.

        teff: float
            Effective temperature of the star in Kelvin.

        numax_guess: float
            An input guess for numax to be used in replacement of providing both teff and logg. This guess will be
            used as a guidance for the estimation of a final guess from the 2DACF and CoV methods.
        """

        if teff != None:
            teff = float(teff)
        if logg != None:
            logg = float(logg)
        if numax_guess != None:
            numax_guess = float(numax_guess)

        weights = np.array([self.cp.weight_acf,self.cp.weight_cov,self.cp.weight_scaling])


        # Check whether a value of numax from the Brown et al. 1991 scaling relations can be computed.
        # Exclude the scaling relation guess from the final weighting in case Teff and logg are not provided as inputs.

        self.flag_input_numax_guess = False
        self.input_teff = 0.0
        self.input_logg = 0.0

        if isinstance(teff,float) & isinstance(logg,float) & isinstance(numax_guess,float):
            raise Exception (f" {Fore.LIGHTRED_EX}Cannot feed both an input nuMax guess and Teff and logg at the same time. Only stick to one or another.{Style.RESET_ALL}")

        if isinstance(teff,float) & isinstance(logg,float):
            if self.cp.print_on_screen:
                print(" Using Teff and logg to evaluate nuMax from scaling.\n")
            numax_scaling = astero.compute_numax_scaling(teff,logg)
            self.numax_scaling = numax_scaling
            self.input_teff = teff
            self.input_logg = logg
        elif isinstance(numax_guess,float):
            if self.cp.print_on_screen:
                print(" Using an input nuMax to guide the estimation of a nuMax guess.\n")
            numax_scaling = numax_guess
            self.numax_scaling = numax_guess
            self.flag_input_numax_guess = True
        else:
            if self.cp.print_on_screen:
                print(" No value of nuMax from scaling is available.\n The computation of the nuMax guess will only rely on the 2DACF and CoV methods.\n")
            numax_scaling = None
            self.numax_scaling = 0.0
            weights[2] = 0.0


        # Evaluate the bi-dimensional autocorrelation function following Viani et al. 2019.
        # For this purpose, adopt the highest frequency resolution dataset that is available
       
        data_dir = str(self.cp.background_data_dir) + '/'
        freq, psd = bkg.get_background_data(self.catalog_id, self.star_id, data_dir) 

        # Define observation length from frequency resolution in case the light curve is not provided

        if self.lc_length < 0:
            self.lc_length = 1.0/((freq[1]-freq[0])*1e-6)/(60.*60.*24.)

#        self.nyquist = np.max(freq)
        
        if self.nyquist > 300:
            if self.nyquist > 5000:
                # Kepler 1 minute cadence
                min_freq = self.cp.acf_min_freq_1min
            else:
                # TESS 2 minute cadence
                min_freq = self.cp.acf_min_freq_2min
        else:
            # 30min-cadence data
            min_freq = self.cp.acf_min_freq_30min

        overlap_scales = [self.cp.acf_overlap_scale_1, self.cp.acf_overlap_scale_2, self.cp.acf_overlap_scale_3]
        width_factors = [self.cp.acf_width_factor_1, self.cp.acf_width_factor_2, self.cp.acf_width_factor_3, self.cp.acf_width_factor_4]
        smoothing_factors = [self.cp.acf_smoothing_factor_1, self.cp.acf_smoothing_factor_2, self.cp.acf_smoothing_factor_3]

        start = t.perf_counter()
        normalized_power, _ = calculate_relative_power(freq, psd)
        two_dim_ACF_results = calculate_bidimensional_ACF(freq, normalized_power, overlap_scales, width_factors, min_freq) 
        CACF_results = collapse_ACF(two_dim_ACF_results, smoothing_factors)
        CACF_results = evaluate_FAPs(CACF_results, self.lc_length)
        numax_2DACF, numax_sig_2DACF, CACF_results = numax_estimate_ACF(CACF_results, numax_scaling, self.cp.max_acf_fit_iterations, self.cp.n_sigma_numax_acf)
        end = t.perf_counter()

        if self.cp.print_on_screen:
            print(f" 2DACF computation time: {end - start:.3f} seconds")


        # Make an evaluation of a numax guess using the Coefficients of Variation (Bell et al. 2018).
        
        start = t.perf_counter()
        CoV_results = calculate_CoVs(freq, psd, overlap_scales, width_factors, min_freq)
        CoV_results = smooth_CoVs(CoV_results, smoothing_factors)
        CoV_results = evaluate_FAPs(CoV_results, self.lc_length)
        numax_CoV, numax_sig_CoV, CoV_results = numax_estimate_CoV(CoV_results, numax_scaling)
        end = t.perf_counter()

        if self.cp.print_on_screen:
            print(f" CoV computation time: {end - start:.3f} seconds")

        if (numax_2DACF == np.nan or numax_2DACF < 0):
            numax_2DACF = 0.
            numax_sig_2DACF = 0.
            weights[0] = 0.0

        if (numax_CoV == np.nan or numax_CoV < 0): 
            numax_CoV = 0.
            numax_sig_CoV = 0.
            weights[1] = 0.0

        self.ACF_results = CACF_results
        self.CoV_results = CoV_results

        self.numax_2DACF = numax_2DACF
        self.numax_sig_2DACF = numax_sig_2DACF
        self.numax_CoV = numax_CoV
        self.numax_sig_CoV = numax_sig_CoV


        # Obtain a first final guess for numax by combining the different sources

        if np.sum(weights) == 0 :
            raise ValueError(f" {Fore.LIGHTRED_EX}No usable nuMax guess is available from this computation. Some error occurred during the computation of both 2DACF and CoV.\nUsing an input nuMax as a guess could help in overcoming this problem.\n{Style.RESET_ALL}")
        
        numax_labels = np.array(['2DACF','CoV','scaling relation'])
        numaxes = np.array([self.numax_2DACF, self.numax_CoV, self.numax_scaling])
        numaxes_sig = np.array([self.numax_sig_2DACF, self.numax_sig_CoV, 0.0])

        gaussian_weights = np.zeros(len(weights))
        if weights[0] != 0 and weights[1] != 0:
            gaussian_weights[0] = 1.0 + np.exp(-1.0*(self.numax_2DACF - self.numax_CoV)**2/(2*self.numax_sig_CoV**2))
            gaussian_weights[1] = 1.0 + np.exp(-1.0*(self.numax_CoV - self.numax_2DACF)**2/(2*self.numax_sig_2DACF**2))
        elif weights[0] == 0 and weights[1] != 0:
            gaussian_weights[1] = 1.0
        elif weights[0] != 0 and weights[1] == 0:
            gaussian_weights[0] = 1.0 
        if weights[0] != 0 and weights[1] != 0 and weights[2] != 0:
            gaussian_weights[2] = 1.0 + np.exp(-1.0*(self.numax_scaling - self.numax_2DACF)**2/(2*self.numax_sig_2DACF**2))
            + np.exp(-1.0*(self.numax_scaling - self.numax_CoV)**2/(2*self.numax_sig_CoV**2))
        elif weights[0] != 0 and weights[1] == 0 and weights[2] != 0: 
            gaussian_weights[2] = 1.0 + np.exp(-1.0*(self.numax_scaling - self.numax_2DACF)**2/(2*self.numax_sig_2DACF**2))
        elif weights[0] == 0 and weights[1] != 0 and weights[2] != 0:
            gaussian_weights[2] = 1.0 + np.exp(-1.0*(self.numax_scaling - self.numax_CoV)**2/(2*self.numax_sig_CoV**2))

        gaussian_weights /= np.max(gaussian_weights)
        numax_guess = np.sum(numaxes*gaussian_weights*weights)/np.sum(gaussian_weights*weights)
        
        tmp_nonzero = np.where(weights != 0.0)[0]
        if len(tmp_nonzero) > 1:
            numax_sig_guess = np.sqrt(np.cov(numaxes, aweights=gaussian_weights*weights))/np.sqrt(len(gaussian_weights)-1)
        elif weights[2] == 0:
            numax_sig_guess = float(numaxes_sig[tmp_nonzero])
        elif weights[2] != 0:
            numax_sig_guess = numax_guess*0.1 # Consider a nominal 10% uncertainty if no other sources are available

        if self.cp.print_on_screen:
            print(" First iteration guess for nuMax:",ufloat(numax_guess,numax_sig_guess),"uHz\n") 

        if len(tmp_nonzero) > 1:
            tmp_outlier = np.where(np.abs(numaxes - numax_guess) >= numax_sig_guess*self.cp.n_sigma_numax_outlier)[0]
            

            # Recompute the final numax guess with the updated weights
        
            if len(tmp_outlier) > 0:
                weights[tmp_outlier] = 0.0
                numax_guess = np.sum(numaxes*gaussian_weights*weights)/np.sum(gaussian_weights*weights)

                tmp_nonzero = np.where(weights != 0.0)[0]
                if len(tmp_nonzero) > 1:
                    numax_sig_guess = np.sqrt(np.cov(numaxes, aweights=gaussian_weights*weights))/np.sqrt(len(gaussian_weights)-1)
                elif weights[2] == 0:
                    numax_sig_guess = numaxes_sig[tmp_nonzero]
                elif weights[2] != 0:
                    numax_sig_guess = numax_guess*0.1 # Consider a nominal 10% uncertainty if no other sources are available
            
                if self.cp.print_on_screen:
                    print(' The value of the final guess for nuMax is recomputed because the nuMax value for',numax_labels[tmp_outlier][0],'was found to be an outlier.')
                    print(" Second iteration guess for nuMax:",ufloat(numax_guess,numax_sig_guess),"uHz\n") 

        self.numax_final_weights = gaussian_weights*weights/np.max(gaussian_weights*weights)
        self.numax_guess = numax_guess
        self.numax_sig_guess = numax_sig_guess
      
        if self.cp.print_on_screen:
            if numax_sig_2DACF != 0:
                print(f" {Fore.LIGHTYELLOW_EX}2DACF nuMax:{Style.RESET_ALL}",ufloat(numax_2DACF,numax_sig_2DACF),"uHz")
            else:
                print(f" {Fore.LIGHTYELLOW_EX}2DACF nuMax: {Style.RESET_ALL}{numax_2DACF:.2f} uHz")
            if numax_sig_CoV != 0:
                print(f" {Fore.LIGHTYELLOW_EX}CoV nuMax:{Style.RESET_ALL}",ufloat(numax_CoV,numax_sig_CoV),"uHz")
            else:
                print(f" {Fore.LIGHTYELLOW_EX}CoV nuMax: {Style.RESET_ALL}{numax_CoV:.2f} uHz")
            
            print(f" {Fore.LIGHTYELLOW_EX}SR nuMax:{Style.RESET_ALL}",numax_scaling,"uHz")
            print(f" {Fore.LIGHTGREEN_EX}Final guess for nuMax:{Style.RESET_ALL}",ufloat(numax_guess,numax_sig_guess),"uHz") 
            print(" ")


    def make_sampling(self, numax=None, force=False, clean=True):
        """
        Performs the background fitting and model comparison process based on the Background code extention of DIAMONDS.
       
        numax: float
            The input value of numax to be used for the fitting. If this is provided, the estimation of the numax guess from make_guess() is not executed.

        """

        # Load the background model names and corresponding subfolder names from configuring file
        
        start = t.perf_counter()
        self.flag_input_numax_fit = False
        if numax == None:
            if self.cp.print_on_screen:
                print(" The nuMax estimate obtained from a preliminary analysis of the PSD is being used for the fitting process.\n")
        else:
            if self.cp.print_on_screen:
                print(" Using the input nuMax value to set up the fitting of the PSD.\n")
            self.flag_input_numax_fit = True
            self.flag_input_numax_guess = False
            self.numax_guess = numax
            self.numax_sig_guess = numax*1e-5 # Adopt a 5% variation around the input value
            self.numax_2DACF = 0.0
            self.numax_CoV = 0.0
            self.numax_scaling = 0.0
            self.input_teff = 0.0
            self.input_logg = 0.0

        if self.numax_guess <= self.cp.low_numax_threshold:
            if self.cp.print_on_screen:
                print(f" Including colored noise term in the background models being tested because the star has a numax below {Fore.LIGHTCYAN_EX}{self.cp.low_numax_threshold:.2f}{Style.RESET_ALL} uHz")
            model_name = ['']*len(self.cp.bkg_model_names_low_numax)
            subdir = ['']*len(self.cp.bkg_subdir_names_low_numax)
        
            i=0
            for key in self.cp.bkg_model_names_low_numax:
                model_name[i] = self.cp.bkg_model_names_low_numax[key]
                i+=1

            i=0
            for key in self.cp.bkg_subdir_names_low_numax:
                subdir[i] = self.cp.bkg_subdir_names_low_numax[key]
                i+=1
        else:
            model_name = ['']*len(self.cp.bkg_model_names)
            subdir = ['']*len(self.cp.bkg_subdir_names)
            
            i=0
            for key in self.cp.bkg_model_names:
                model_name[i] = self.cp.bkg_model_names[key]
                i+=1

            i=0
            for key in self.cp.bkg_subdir_names:
                subdir[i] = self.cp.bkg_subdir_names[key]
                i+=1

        model_name_total = []
        subdir_total = []
        
        for it in range(0,self.cp.n_iterations_model_selection):
            model_name_total += model_name
            subdir_iteration = [s + str(it) for s in map(str, subdir)]
            subdir_total += subdir_iteration

        
        # Prepare corresponding models without the Gaussian envelope included

        model_name_nogauss = [s + 'NoGaussian' for s in map(str, model_name)]
        subdir_nogauss = [s[0:-1] for s in map(str, subdir)]
        
        model_name = np.array(model_name)
        subdir = np.array(subdir)

        model_name_total = np.array(model_name_total)
        subdir_total = np.array(subdir_total)


        # Start by performing a crude fitting with multiple background models in order to identify the favored one. 
        # Evaluate the minimum frequency allowed (in uHz) based on the length of an individual light curve chunk (expressed in days).
        # If nuMax is below this threshold, then discard any further usage of a potential averaged PSD.

        if self.cp.print_on_screen:
            print(f" Start by performing a model comparison to identify the most favoured background model.\n Nested sampling is stopped at {Fore.LIGHTRED_EX}{self.cp.dp_bkg['max_nested_it_test']} {Style.RESET_ALL}iterations.\n A total of{Fore.LIGHTCYAN_EX}",len(subdir),f"{Style.RESET_ALL}models for{Fore.LIGHTYELLOW_EX}",self.cp.n_iterations_model_selection,f"{Style.RESET_ALL}different iterations are being analyzed.\n")

        if self.nyquist > 500.0 and self.numax_guess > 300.0:
            min_allowed_freq = 1.0/(self.cp.lc_chunk_length_high_numax*24.*60.*60.)*1.e6*self.cp.min_freq_multiplication_factor
        else:
            min_allowed_freq = 1.0/(self.cp.lc_chunk_length*24.*60.*60.)*1.e6*self.cp.min_freq_multiplication_factor
        
        if self.cp.print_on_screen:
            if self.numax_guess <= min_allowed_freq:
                print(f" {Fore.LIGHTRED_EX}It is not possible to use the AvgPSD for the analysis of this star, its nuMax is too low.\n{Style.RESET_ALL}") 

        flag_averaged_psd = False

        flag_low_numax_chunk_length = False
        flag_high_numax_chunk_length = False

        if self.numax_guess > min_allowed_freq:
            star_id = self.star_id + '_avg'

            # For very low-numax stars, check if a longer chunk timespan in the averaged PSD provides a better match with the full PSD.
            if self.numax_guess <= self.cp.low_numax_threshold:
                data_dir = str(self.cp.background_data_dir) + '/'
                freq, psd = bkg.get_background_data(self.catalog_id, self.star_id, data_dir)
                freq_avg, psd_avg = bkg.get_background_data(self.catalog_id, star_id, data_dir)

                dnu = astero.compute_dnu_scaling(self.numax_guess) 
                freqbin = np.median(np.diff(freq))
                width = np.round(dnu/freqbin)
                win_len=int(width)
                if win_len % 2 == 0: win_len += 1
                
                psd_smth = smooth(psd,window_len=win_len,window='flat')
                psd_avg_interp = interp1d(freq_avg,psd_avg,fill_value='extrapolate',bounds_error=False)(freq)
                psd_ratio_smth = smooth(psd_avg_interp/psd_smth,window_len=win_len,window='flat')
                tmp = np.where(freq > self.numax_guess)[0]
                
                if len(tmp) > 0:
                    mean_ratio_short = np.mean(psd_ratio_smth[tmp])
                    n_lc_chunks, _, _ = bkg.prepare_background_data(self.catalog_id,self.star_id,self.cp.diamonds_path,self.cp.lc_subdir,self.cp.lc_chunk_length_low_numax,print_on_screen=False)
                    freq_avg, psd_avg = bkg.get_background_data(self.catalog_id, star_id, data_dir)
                    
                    psd_avg_interp = interp1d(freq_avg,psd_avg,fill_value='extrapolate',bounds_error=False)(freq)
                    psd_ratio_smth = smooth(psd_avg_interp/psd_smth,window_len=win_len,window='flat')
                    tmp = np.where(freq > self.numax_guess)[0]
                    mean_ratio_long = np.mean(psd_ratio_smth[tmp])

                    deviation = (mean_ratio_short-mean_ratio_long)/mean_ratio_short
                    if deviation < 0.2:
                        self.n_lc_chunks, _, _ = bkg.prepare_background_data(self.catalog_id,self.star_id,self.cp.diamonds_path,self.cp.lc_subdir,self.cp.lc_chunk_length,print_on_screen=False)
                    else:
                        flag_low_numax_chunk_length = True
                        self.n_lc_chunks = n_lc_chunks
                        self.cp.lc_chunk_length = self.cp.lc_chunk_length_low_numax

            # For stars with a large number of data bins (high Nyquist frequency), apply a smaller timespan for the chunks in order
            # to improve the computational speed
            if self.nyquist > 500.0 and self.numax_guess > 300.0:
                flag_high_numax_chunk_length = True
                self.n_lc_chunks, _, _ = bkg.prepare_background_data(self.catalog_id,self.star_id,self.cp.diamonds_path,self.cp.lc_subdir,self.cp.lc_chunk_length_high_numax,print_on_screen=False)
                self.cp.lc_chunk_length = self.cp.lc_chunk_length_high_numax

            if self.n_lc_chunks >= self.cp.minimum_allowed_chunks: 
                flag_averaged_psd = True
                background_star_dir = Path(str(self.cp.background_star_dir) + '_avg')
           
                if self.cp.print_on_screen:
                    if flag_low_numax_chunk_length:
                        print(f" Low nuMax star. Using a chunk length of{Fore.LIGHTCYAN_EX} {self.cp.lc_chunk_length} {Style.RESET_ALL}days, a total of{Fore.LIGHTCYAN_EX} {self.n_lc_chunks} {Style.RESET_ALL}chunks were used to evaluate the AvgPSD.\n")
                    elif flag_high_numax_chunk_length:
                        print(f" High nuMax star. Using a chunk length of{Fore.LIGHTCYAN_EX} {self.cp.lc_chunk_length} {Style.RESET_ALL}days, a total of{Fore.LIGHTCYAN_EX} {self.n_lc_chunks} {Style.RESET_ALL}chunks were used to evaluate the AvgPSD.\n")
                    else:
                        print(f" Using a chunk length of{Fore.LIGHTCYAN_EX} {self.cp.lc_chunk_length} {Style.RESET_ALL}days, a total of{Fore.LIGHTCYAN_EX} {self.n_lc_chunks} {Style.RESET_ALL}chunks were used to evaluate the AvgPSD.\n")
            else:
                star_id = self.star_id
                background_star_dir = self.cp.background_star_dir

                if self.cp.print_on_screen:
                    print(f" {Fore.LIGHTRED_EX}It is not possible to use the AvgPSD for the analysis of this star. The identified number of chunks, here only {self.n_lc_chunks}, is below the minimum allowed of {self.cp.minimum_allowed_chunks} chunks.\n{Style.RESET_ALL}") 
        else:
            star_id = self.star_id
            background_star_dir = self.cp.background_star_dir

            if self.cp.print_on_screen:
                print(f" {Fore.LIGHTRED_EX}It is not possible to use the AvgPSD for the analysis of this star. The typical modal oscillation time is comparable to the length of an individual chunk.\n{Style.RESET_ALL}") 

        if not os.path.isfile(background_star_dir/subdir_total[0]/'background_computationParameters.txt') or force:
            print_output = True
            
            for i in range(0,len(subdir_total)):
                if i >= len(subdir): print_output = False

                if self.cp.numax_prior_type == 'gaussian':
                    bkg.set_background_priors(self.catalog_id, star_id, self.cp.dp_bkg, self.numax_guess, model_name_total[i],
                                              numax_sig=self.numax_sig_guess*self.cp.n_sigma_prior_adjust, subdir=subdir_total[i], root_path=self.cp.diamonds_path, 
                                              flag_model_comparison_test=1, int_frequency=self.cp.integration_frequency, print_output=print_output)
                else:
                    bkg.set_background_priors(self.catalog_id, star_id, self.cp.dp_bkg, self.numax_guess, model_name_total[i],
                                              subdir=subdir_total[i], root_path=self.cp.diamonds_path, flag_model_comparison_test=1, 
                                              int_frequency=self.cp.integration_frequency, print_output=print_output)

            flag_computation_completed = diamonds.run_background(self.catalog_id, star_id, subdir_total, model_name_total, 
                                                                 self.cp.diamonds_path, low_threshold=self.cp.low_frequency_threshold_fit, 
                                                                 high_threshold=self.cp.high_frequency_threshold_fit, pca_flag=self.cp.pca_activated)


        # Identify the best competing model by picking up the one with the highest Bayesian evidence
        # Repeat this operation for each iteration

        ln_evidence = np.zeros(len(subdir))
        ln_max_evidence_array = np.zeros(self.cp.n_iterations_model_selection)
        ln_second_max_evidence_array = np.zeros(self.cp.n_iterations_model_selection)
        best_model_name_array = np.array([],dtype='str')
        second_best_model_name_array = np.array([],dtype='str')

        for it in range(0,self.cp.n_iterations_model_selection):
            for i in range(0,len(subdir)):
                # Collect and correct the evidence for the number of chunks adopted in the computation of the averaged PSD (if any).

                ln_evidence[i] = np.loadtxt(background_star_dir/subdir_total[it*len(subdir) + i]/'background_evidenceInformation.txt',usecols=(0,))
                ln_evidence[i] *= self.n_lc_chunks

            max_evidence_index = np.argmax(ln_evidence)
            max_evidence = np.max(ln_evidence)
            second_max_evidence = np.sort(ln_evidence)[len(ln_evidence)-2]
            second_max_evidence_index = int(np.where(ln_evidence == second_max_evidence)[0][0])

            ln_max_evidence_array[it] = max_evidence
            ln_second_max_evidence_array[it] = second_max_evidence
            best_model_name = model_name[max_evidence_index]
            best_model_name_array = np.append(best_model_name_array, best_model_name)
            second_best_model_name = model_name[second_max_evidence_index]
            second_best_model_name_array = np.append(second_best_model_name_array, second_best_model_name)

            if self.cp.print_on_screen:
                print(" ")
                print(f" Iteration{Fore.LIGHTCYAN_EX}",it,f"{Style.RESET_ALL}has as favored background model{Fore.GREEN}", model_name[max_evidence_index],f"{Style.RESET_ALL}")
                print(f" Iteration{Fore.LIGHTCYAN_EX}",it,f"{Style.RESET_ALL}has as second-best background model{Fore.YELLOW}", model_name[second_max_evidence_index],f"{Style.RESET_ALL}")

        ln_bayes_factor_array = ln_max_evidence_array-ln_second_max_evidence_array
        ln_bayes_factor_of_best_model = np.max(ln_bayes_factor_array)
        best_bayes_factor_index = np.argmax(ln_bayes_factor_array)
        
        best_model_name = best_model_name_array[best_bayes_factor_index]
        second_best_model_name = second_best_model_name_array[best_bayes_factor_index]
        best_model_index = int(np.where(model_name == best_model_name)[0][0])
        best_model_subdir = subdir[best_model_index]
        best_iteration_subdir = subdir_total[best_model_index + best_bayes_factor_index*len(subdir)]
        
        if self.cp.print_on_screen:
            print(" ")
            print(f" The final favored background model is{Fore.LIGHTGREEN_EX} {best_model_name}{Style.RESET_ALL}")
            print(f" The final second-best background model is{Fore.LIGHTYELLOW_EX} {second_best_model_name}{Style.RESET_ALL}")
            print(f" ln(Bayes factor) with respect to the second best model:{Fore.LIGHTMAGENTA_EX} {ln_bayes_factor_of_best_model:.2f} {Style.RESET_ALL}")
            print(" ")


        # Perform the subsequent full fit of the best model using the averaged PSD (if possible) in order to have a fast estimation
        # of the parameter estimates. Here generate new priors by adopting the numax guess obtained from the preliminary fit.
        # If the averaged PSD is not available, then only do this operation once.

        if flag_averaged_psd:
            if self.cp.print_on_screen:
                print(f" Now running the complete fit only for the best model using the {Fore.LIGHTRED_EX}Averaged PSD{Style.RESET_ALL}.\n")
        else:
            if self.cp.print_on_screen:
                print(f" Now running the complete fit only for the best model using the {Fore.LIGHTRED_EX}Full PSD{Style.RESET_ALL}.\n") 

        if not os.path.isfile(background_star_dir/best_model_subdir/'background_computationParameters.txt') or force:
            print_output = True
           
            # Improve priors for white and colored noise, and long-trend variations, if applicable.

            input_prior_bounds = bkg.improve_priors(self.catalog_id, star_id, subdir=best_iteration_subdir, root_path=self.cp.diamonds_path, n_sigma_prior_improve=self.cp.n_sigma_prior_improve, print_output=print_output)
            #input_prior_bounds = False
            #print(input_prior_bounds)

            if self.cp.numax_prior_type == 'gaussian':
                bkg.set_background_priors(self.catalog_id, star_id, self.cp.dp_bkg, self.numax_guess, best_model_name, input_prior_bounds=input_prior_bounds, 
                                          numax_sig=self.numax_sig_guess*self.cp.n_sigma_prior_adjust, subdir=best_model_subdir, 
                                          root_path=self.cp.diamonds_path, int_frequency=self.cp.integration_frequency)
            else:
                bkg.set_background_priors(self.catalog_id, star_id, self.cp.dp_bkg, self.numax_guess, best_model_name, input_prior_bounds=input_prior_bounds, 
                                          subdir=best_model_subdir, root_path=self.cp.diamonds_path, int_frequency=self.cp.integration_frequency)

            flag_computation_completed = diamonds.run_background(self.catalog_id, star_id, best_model_subdir, best_model_name, 
                                                                 self.cp.diamonds_path, low_threshold=self.cp.low_frequency_threshold_fit, 
                                                                 high_threshold=self.cp.high_frequency_threshold_fit, pca_flag=self.cp.pca_activated)
      

        # Extract the final estimates of the free parameters (including error bars). 

        data_dir,star_dir,results_dir,_ = bkg.get_working_paths(self.catalog_id, star_id, best_model_subdir, self.cp.diamonds_path)
        params,lower_error,upper_error = bkg.get_background_params(results_dir)
        

        # Rescale the error bars accordingly if only the averaged PSD was used.

        if flag_averaged_psd:
            lower_error /= np.sqrt(self.n_lc_chunks)
            upper_error /= np.sqrt(self.n_lc_chunks)


        # Evaluate the signal-to-noise ratio of the power excess (i.e. the height of the Gaussian envelope with respect to the estimated level
        # of the background) 

        sdv_envelope = params[-1]
        numax = params[-2]
        height_gaussian = params[-3]

        if self.cp.integration_frequency == 0.0:
            integration_frequency = self.nyquist
        else:
            integration_frequency = self.cp.integration_frequency

        freq, psd = bkg.get_background_data(self.catalog_id, self.star_id, data_dir)
        b1,b2,_,_,_,_,_,_,_,_ = bkg.background_function(params, freq, integration_frequency, best_model_name)
        b1_numax = interp1d(freq,b1,'cubic',fill_value='extrapolate',bounds_error=False)(numax)
        b2_numax = interp1d(freq,b2,'cubic',fill_value='extrapolate',bounds_error=False)(numax)
        self.snr_oscillations = b2_numax/b1_numax
        n_params = len(params)


        # Evaluate the Bayesian evidence of the model with the Gaussian envelope included, and correct the evidence for the number 
        # of chunks adopted in the computation of the averaged PSD (if any). This works on average, in principle, and it stems from the definition of the Bayesian evidence integral

        ln_evidence_full = np.loadtxt(background_star_dir/best_model_subdir/'background_evidenceInformation.txt',usecols=(0,))
        ln_evidence_full *= self.n_lc_chunks
        envelope_detection_probability = 1.0


        # For the best model selected, perform a detection test of the solar-like oscillation envelope if required from the input configuring parameter file
        # and only if the SNR of the identified power excess is not above 11 (see also Corsaro et al. 2015a).
        
        if self.cp.envelope_detection_test_activated:
            model_name_test = model_name_nogauss[best_model_index]
            subdir_test = subdir_nogauss[best_model_index]

            model_name_nogauss_total = ['']*self.cp.n_iterations_model_selection
            subdir_nogauss_total = ['']*self.cp.n_iterations_model_selection

            for it in range(0,self.cp.n_iterations_model_selection):
                model_name_nogauss_total[it] = model_name_test
                subdir_nogauss_total[it] = subdir_test + str(it)

            model_name_nogauss_total = np.array(model_name_nogauss_total)
            subdir_nogauss_total = np.array(subdir_nogauss_total)

            if self.cp.print_on_screen:
               print(f" Performing the oscillation envelope detection test in the case of the best model identified using model{Fore.YELLOW}", model_name_test, f"{Style.RESET_ALL}") 

            if not os.path.isfile(background_star_dir/subdir_nogauss_total[0]/'background_computationParameters.txt') or force:
                for it in range(0,self.cp.n_iterations_model_selection):
                    actual_subdir_test = subdir_nogauss_total[it]

                    bkg.extract_priors_nogaussian(self.catalog_id, star_id, subdir=best_model_subdir, 
                                                  subdir_nogaussian=actual_subdir_test, root_path=self.cp.diamonds_path)

                flag_computation_completed = diamonds.run_background(self.catalog_id, star_id, subdir_nogauss_total, model_name_nogauss_total, 
                                                                     self.cp.diamonds_path, low_threshold=self.cp.low_frequency_threshold_fit, 
                                                                     high_threshold=self.cp.high_frequency_threshold_fit, pca_flag=self.cp.pca_activated)

            ln_evidence_null_array = np.zeros(self.cp.n_iterations_model_selection)

            for it in range(0,self.cp.n_iterations_model_selection):
                actual_subdir_test = subdir_nogauss_total[it]
                ln_evidence_null_array[it] = np.loadtxt(background_star_dir/actual_subdir_test/'background_evidenceInformation.txt',usecols=(0,))
                
                # Correct the evidence for the number of chunks adopted in the computation of the averaged PSD (if any).
                
                ln_evidence_null_array[it] *= self.n_lc_chunks

            ln_bayes_factor_array = ln_evidence_full - ln_evidence_null_array
            best_ln_bayes_factor = np.max(ln_bayes_factor_array)
            best_bayes_factor_index = np.argmax(ln_bayes_factor_array)
            ln_evidence_null = ln_evidence_null_array[best_bayes_factor_index]

            if self.cp.print_on_screen:
                print(f" ln(Bayes factor) with respect to a model without the Gaussian envelope:{Fore.LIGHTMAGENTA_EX} {best_ln_bayes_factor:.2f} {Style.RESET_ALL}")
            
            if (ln_evidence_full >= ln_evidence_null):
                ln_evidence_total = ln_evidence_full + np.log(1.+np.exp(ln_evidence_null-ln_evidence_full)) 
            else:
                ln_evidence_total = ln_evidence_null + np.log(1.+np.exp(ln_evidence_full-ln_evidence_null))
           
            envelope_detection_probability = np.exp(ln_evidence_full - ln_evidence_total)
            self.flag_envelope_detected = True

            if envelope_detection_probability >= self.cp.envelope_detection_probability_threshold:
                print(f" {Fore.LIGHTGREEN_EX}The envelope of solar-like oscillations is detected with a probability of",envelope_detection_probability*100,f"%.\n{Style.RESET_ALL}")
            elif (ln_evidence_full - ln_evidence_null) > -5.0:
                print(f" {Fore.LIGHTYELLOW_EX}The envelope of solar-like oscillations is likely not detected.\n{Style.RESET_ALL}")
            else:
                print(f" {Fore.LIGHTRED_EX}The envelope of solar-like oscillations is not detected.\n{Style.RESET_ALL}")
                self.flag_envelope_detected = False

        #print(ln_evidence_full/self.n_lc_chunks, ln_evidence_null/self.n_lc_chunks)

        self.envelope_detection_probability = envelope_detection_probability


        # Evaluate the large frequency separation Dnu (in microHz) using the full PSD (it requires the highest frequency resolution possible)
        # Perform this analysis only if the oscillation envelope is not detected (ln B < -5.0).
       
        if self.cp.print_on_screen:
           print(f" Estimating Dnu and Amax from the complete PSD. ") 
       
        if self.cp.subplot_parameter1 < 10:
            parameter1 = self.cp.subplot_parameter1
            if parameter1 < 0:
                parameter1 = n_params + parameter1
            parstr1 = '0' + str(parameter1)
        else:
            parstr1 = str(self.cp.subplot_parameter1) 
      
        if self.cp.subplot_parameter2 < 10:
            parameter2 = self.cp.subplot_parameter2
            if parameter2 < 0:
                parameter2 = n_params + parameter2
            parstr2 = '0' + str(parameter2)
        else:
            parstr2 = str(self.cp.subplot_parameter2) 
 
        self.bkg_par1 = parstr1
        self.bkg_par2 = parstr2 
        self.numax = numax
        self.numax_sig = np.sqrt(lower_error[-2]**2 + upper_error[-2]**2)/np.sqrt(2)
       
        dnu_scaling = astero.compute_dnu_scaling(numax)

        if dnu_scaling <= self.cp.dnu_cl2:
            if dnu_scaling <= self.cp.dnu_agb:
                width_factor = self.cp.n_sigma_envelope_tip
            else:
                width_factor = self.cp.n_sigma_envelope_cl
        else:
            width_factor = self.cp.n_sigma_envelope

        if self.cp.n_dnu_envelope*dnu_scaling < sdv_envelope*width_factor:
            psd_range_width = sdv_envelope*width_factor
        else:
            psd_range_width = self.cp.n_dnu_envelope*dnu_scaling
       
        self.scaling_dnu = dnu_scaling
        self.bkg_model_name = best_model_name
        self.bkg_fit_subdir = best_model_subdir
        self.actual_star_id = star_id       # Used for plotting purposes only
       
        if self.flag_envelope_detected: 
            coeff_acf, err_acf, _,interpolated_dnu, interpolated_acf = bkg.compute_dnu_acf(freq, psd, numax, 
                                                                                       psd_range_width, self.cp.upper_dnu_range_fraction, 
                                                                                       self.cp.lower_dnu_range_fraction, self.cp.dnu_fraction_psd_smoothing_acf)
            gaussian_fit = gaussian_func(interpolated_dnu, coeff_acf[0], coeff_acf[1], coeff_acf[2], coeff_acf[3], coeff_acf[4], coeff_acf[5])
            dnu_acf = coeff_acf[1]
            dnu_acf_sig = np.abs(coeff_acf[2])

            self.gaussian_fit_dnu_bkg = gaussian_fit
            self.interpolated_acf_bkg = interpolated_acf
            self.interpolated_dnu_bkg = interpolated_dnu
            self.acf_dnu_bkg = dnu_acf
            self.acf_dnu_bkg_sig = dnu_acf_sig


            # Evaluate the amplitude of maximum oscillation power Amax (in ppm) given the estimated background level

            amax, amax_sig, freq_amp, amp, freq_amp_min_sig, freq_amp_max_sig = bkg.compute_amax(self.catalog_id, star_id, freq, psd, numax, 
                                                                                                 dnu_acf, sdv_envelope, integration_frequency, subdir=best_model_subdir, 
                                                                                                 c=self.cp.coefficient_mode_density, root_path=self.cp.diamonds_path)

            self.amax = amax
            self.amax_sig = amax_sig
            self.freq_amp_bkg = freq_amp
            self.amp_bkg = amp
            self.freq_amp_min_sig = freq_amp_min_sig
            self.freq_amp_max_sig = freq_amp_max_sig

            if self.cp.print_on_screen:
                print(" ")
                print(f" {Fore.LIGHTCYAN_EX}Dnu from ACF^2:{Style.RESET_ALL}",ufloat(dnu_acf, dnu_acf_sig)," uHz")
                print(f" {Fore.LIGHTCYAN_EX}Amax:{Style.RESET_ALL}",ufloat(amax, amax_sig)," ppm")
                print(f" {Fore.LIGHTCYAN_EX}nuMax fit:{Style.RESET_ALL}",ufloat(self.numax, self.numax_sig)," uHz")
                print(" ")
        else:
            self.acf_dnu_bkg = 0.0
            self.acf_dnu_bkg_sig = 0.0
            self.amax = 0.0
            self.amax_sig = 0.0


        # Compute flags assessing whether the granulation and meso-granulation (if present) are visible above the white noise level.

        white_noise = params[0]

        flag_gran_detected = False
        flag_meso_detected = False
        if best_model_name != 'Flat':
            gran_height = (2*np.sqrt(2))/np.pi * params[-5]**2 / params[-4]
            if gran_height >= white_noise: flag_gran_detected = True

            if (best_model_name != 'OneHarvey') and (best_model_name != 'Original'):
                meso_height = (2*np.sqrt(2))/np.pi * params[-7]**2 / params[-6]
                if meso_height >= white_noise: flag_meso_detected = True

        self.flag_gran_detected = flag_gran_detected
        self.flag_meso_detected = flag_meso_detected
        self.flag_averaged_psd = flag_averaged_psd

        # Save the values of the numax guesses, DeltaNu, Amax, the envelope detection probability. 

        background_filename = self.cp.background_star_dir/self.cp.summary_subdir/(self.catalog_id + self.star_id + '_model_' + self.bkg_fit_subdir + '_' + self.modality + '.txt')
        parameter_labels = bkg.print_background_params(self.catalog_id, star_id, subdir=best_model_subdir, root_path=self.cp.diamonds_path, scaling_factor=np.sqrt(self.n_lc_chunks))

        with open(background_filename, 'w') as f:
            f.write('# nuMax 2DACF (uHz), nuMax CoV (uHz), nuMax SR/IG (uHz), nuMax FG (uHz), logg (dex), Teff (K), DeltaNu_ACF (uHz), DeltaNu_ACF_sig (uHz), Amax (ppm), Amax_sig (uHz), N_LC_chunks, LC length (days), Envelope detection probability, Envelope SNR, Background model name, Background subdir, Flag Averaged PSD used (0 = Full PSD, 1 = Averaged PSD), Flag Granulation Visible (0 = No, 1 = Yes), Flag Meso-Granulation Visible (0 = No, 1 = Yes)\n')
            f.write('{:.3f}  {:.3f}  {:.3f}  {:.3f}  {:.2f}  {:.1f}  {:.3f}  {:.3f}  {:.2f}  {:.2f}  {:d}  {:.2f}  {:f}  {:.2f}  {:s}  {:s}  {:d}  {:d}  {:d}\n'.format(self.numax_2DACF,self.numax_CoV,
                                                                                                                              self.numax_scaling,self.numax_guess, self.input_logg,self.input_teff,self.acf_dnu_bkg,
                                                                                                                              self.acf_dnu_bkg_sig,self.amax,self.amax_sig,
                                                                                                                              int(self.n_lc_chunks),self.lc_length,envelope_detection_probability,self.snr_oscillations,
                                                                                                                              best_model_name,best_model_subdir,flag_averaged_psd,flag_gran_detected,flag_meso_detected))

            # Save the estimates of each free parameter of the identified background model.

            f.write('# List of parameter names. The corresponding estimates are listed below as one line for each free parameter.\n')
            for i in range(0, len(parameter_labels)):
                f.write('# {:s}\n'.format(parameter_labels[i]))
            f.write('# Median parameter estimate, Lower error, Upper error\n')
            for i in range(0, len(params)):
                f.write('{:>12.5f} {:>12.5f} {:>12.5f}\n'.format(params[i],lower_error[i],upper_error[i]))

        end = t.perf_counter()

        if self.cp.print_on_screen:
            print(f" Background analysis computation time: {end - start:.3f} seconds")


    def make_background_plots(self):
        """
        Produce all plots related to the BACKGROUND modality and save as desired.
        """
        plt.style.use(self.cp.famed_path/self.cp.mplstyle)
        famed_plots.background_plot(self)

        if self.cp.save_png:
            plt.savefig(self.cp.background_star_dir/self.cp.figs_subdir/(self.catalog_id+self.star_id + '_model_' + self.bkg_fit_subdir + '_par_' + self.bkg_par1 + '_' + self.bkg_par2 + '_' + self.modality + '.png'))
        if self.cp.save_eps:
            plt.savefig(self.cp.background_star_dir/self.cp.figs_subdir/(self.catalog_id+self.star_id+ '_model_' + self.bkg_fit_subdir + '_par_' + self.bkg_par1 + '_' + self.bkg_par2 + '_' + self.modality + '.eps'))