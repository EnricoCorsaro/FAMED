import numpy as np
import os
import shutil
import subprocess
import glob
import pickle
from statistics import median_high
import matplotlib.pyplot as plt

from .star_object import *
from .utils import *

from . import diamonds_functions as diamonds
from . import asteroseismic_functions as astero
from . import plotting_functions as famed_plots
from . import background as bkg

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
    teff : float
        Effective temperature of the star in Kelvin.
    background_run_number : str or int
        Number of the background subfolder that contains the results of
        the background fit.
    """

    def __init__(self, catalog_id, star_id, teff, background_run_number=None, background_fit=True):
        FamedStar.__init__(self, catalog_id, star_id, teff, background_run_number, background_fit)

        if self.cp.print_on_screen:
            print('-------------------------------------------------')
            print(' Performing BACKGROUND modality for ' + catalog_id + star_id + '.')
            print('-------------------------------------------------')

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
            shutil.copy('famed_config.yml',target_dir/('famed_config_'+self.catalog_id + self.star_id + '_' + self.cp.isla_subdir + '_' + self.cp.global_subdir+'_BACKGROUND.yml'))
        else:
            shutil.copy(self.cp.famed_path/'famed_config.yml',target_dir/('famed_config_'+self.catalog_id + self.star_id + '_' + self.cp.isla_subdir + '_' + self.cp.global_subdir+'_BACKGROUND.yml'))
        shutil.copy(self.cp.configuring_parameters_file,target_dir/('famed_configuring_parameters_'+self.catalog_id + self.star_id + '_' + self.cp.isla_subdir + '_' + self.cp.global_subdir+'_BACKGROUND.txt'))


    def make_guess(self,force=False):
        """
        Evaluates guesses for the frequency of maximum oscillation power directly from the power spectral density
        by means of different methodologies, such as 2D autocorrelation function, coefficients of variation, scaling
        relations and fliper.
        """ 

    def make_sampling(self,force=False):
        """
        Performs the background fitting and model comparison process based on the Background code extention of DIAMONDS.
        """

        model_name = ['Flat','OneHarvey','TwoHarvey','ThreeHarvey']
        model_name_nogauss = ['FlatNoGaussian','OneHarveyNoGaussian','TwoHarveyNoGaussian','ThreeHarveyNoGaussian']
        subdir = ['fg','1hg','2hg','3hg']
        subdir_nogauss = ['f','1h','2h','3h']

        self.numax_guess = 160.

        for i in range(0,len(subdir)):
        	bkg.set_background_priors(self.catalog_id,self.star_id,self.numax_guess,model_name[i],subdir=subdir[i],root_path=self.cp.diamonds_path,maxNiterations=2000)
        
        flag_computation_completed = diamonds.run_background(self.catalog_id,self.star_id,subdir,model_name,self.cp.diamonds_path)

        # Identify the best competing model by picking up the one with the best Bayesian evidence

        # Estimate the final free parameters by re-performing the fit until optimal convergence

        # For the best model selected, perform a detection test of the solar-like oscillation envelope

        if cp.envelope_detection_test_activated:

        	flag_computation_completed = diamonds.run_background(self.catalog_id,self.star_id,subdir,model_name,self.cp.diamonds_path)

    def make_background_plots(self):
        """
        Produce all plots related to the BACKGROUND modality and save as desired.
        """
        plt.style.use(self.cp.famed_path/self.cp.mplstyle)
        famed_plots.background_plot(self)

        if self.cp.save_png:
            plt.savefig(self.cp.background_star_dir/self.cp.figs_subdir/(self.catalog_id+self.star_id+'_BACKGROUND.png'))
        if self.cp.save_eps:
            plt.savefig(self.cp.background_star_dir/self.cp.figs_subdir/(self.catalog_id+self.star_id+'_BACKGROUND.eps'))