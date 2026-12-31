import numpy as np
from scipy.interpolate import interp1d
from PIL import Image
from . import asteroseismic_functions as astero
from . import background_functions as bkg
from .utils import *
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
import matplotlib.ticker
from matplotlib.ticker import ScalarFormatter

__all__ = ['background_plot',
           'global_plot',
           'chunk_plot',
           'complete_plot',
           'numax_comparison_plot',
           'numax_weights_plot',
           'collapsed_acf_plot',
           'cov_plot',
           'amax_plot',
           'prior_plot',
           'evolution_plot',
           'psd_plot_bkg',
           'nested_iterations_plot',
           'psd_plot',
           'psd_inset_plot',
           'psd_fit_plot',
           'epsilon_plot',
           'acf_plot',
           'asef_histogram',
           'text_panel_bkg',
           'text_panel',
           'lorentzian_profile']

plt.ion()

def background_plot(famed_obj):
    """
    Produce the multipanel GLOBAL output plot for FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    """
    fig = plt.figure(figsize=(18,8))     # original size
    plt.clf()
    plt.rcParams['xtick.color']=famed_obj.cp.xtick_color
    plt.rcParams['ytick.color']=famed_obj.cp.ytick_color

    if not famed_obj.flag_input_numax_fit:
        ax_collapsed_acf = fig.add_axes([0.05,0.725,0.25,0.25])
        collapsed_acf_plot(famed_obj,ax_collapsed_acf,display_xlabel=False)
        ax_cov = fig.add_axes([0.05,0.455,0.25,0.26])
        cov_plot(famed_obj,ax_cov)
        ax_numax = fig.add_axes([0.05,0.18,0.25,0.19])
        numax_comparison_plot(famed_obj,ax_numax,display_xlabel=False)
        ax_numax_weights = fig.add_axes([0.05,0.07,0.25,0.10])
        numax_weights_plot(famed_obj,ax_numax_weights)
   
    if famed_obj.flag_envelope_detected:
        ax_acf = fig.add_axes([0.35,0.07,0.12,0.34])
        acf_plot(famed_obj,ax_acf,background=True)
        ax_amax = fig.add_axes([0.35,0.50,0.12,0.34])
        amax_plot(famed_obj,ax_amax)
    
    ax_psdfit = fig.add_axes([0.53,0.51,0.45,0.33])
    psd_plot_bkg(famed_obj,ax_psdfit)
    ax_prior1 = fig.add_axes([0.52,0.07,0.1,0.30])
    prior_plot(famed_obj,famed_obj.cp.subplot_parameter1,ax=ax_prior1)
    ax_prior2 = fig.add_axes([0.63,0.07,0.1,0.30])
    prior_plot(famed_obj,famed_obj.cp.subplot_parameter2,ax=ax_prior2,display_ylabel=False)
    ax_evolution1 = fig.add_axes([0.78,0.07,0.20,0.16])
    evolution_plot(famed_obj,famed_obj.cp.subplot_parameter1,ax=ax_evolution1)
    ax_evolution2 = fig.add_axes([0.78,0.255,0.20,0.16])
    evolution_plot(famed_obj,famed_obj.cp.subplot_parameter2,ax=ax_evolution2,display_xlabel=False)
    ax_text = fig.add_axes([0.36,0.88,0.65,0.25],xticks=[],yticks=[])
    text_panel_bkg(famed_obj,ax_text)

    #pdf.savefig()
    #pdf.close()
    
def global_plot(famed_obj):
    """
    Produce the multipanel GLOBAL output plot for FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    """
    fig = plt.figure(figsize=(18,8))
    plt.clf()
    ax_eps = fig.add_axes([0.05,0.7,0.15,0.27])
    epsilon_plot(famed_obj,ax_eps)
    ax_acf = fig.add_axes([0.25,0.7,0.1,0.27])
    acf_plot(famed_obj,ax_acf)
    ax_nested = fig.add_axes([0.05,0.07,0.3,0.55])
    nested_iterations_plot(famed_obj,ax_nested)
    ax_psd = fig.add_axes([0.42,0.435,0.56,0.42])
    psd_plot(famed_obj,ax_psd)
    ax_asef = fig.add_axes([0.42,0.07,0.56,0.35],sharex=ax_psd)
    asef_histogram(famed_obj,ax_asef)
    plt.setp(ax_psd.get_xticklabels(), visible=False)
    ax_inset = fig.add_axes([0.81,0.60,0.16,0.10],yticklabels=[])
    psd_inset_plot(famed_obj,ax_inset)
    ax_text = fig.add_axes([0.36,0.88,0.65,0.25],xticks=[],yticks=[])
    text_panel(famed_obj,ax_text)


def chunk_plot(famed_obj,chunk=None):
    """
    Produce the multipanel CHUNK output plot for FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    chunk : int
        The chunk identifier for which the plot is desired. If chunk is none,
        then all the chunks are plotted in one single figure.
    """

    if chunk is not None:
        fig = plt.figure(figsize=(18,8))
        plt.clf()

        ax_nested = fig.add_axes([0.05,0.07,0.3,0.9])
        nested_iterations_plot(famed_obj,ax_nested,chunk=chunk)
        ax_psd = fig.add_axes([0.42,0.435,0.56,0.42])
        psd_plot(famed_obj,ax_psd,chunk=chunk)
        ax_asef = fig.add_axes([0.42,0.07,0.56,0.35],sharex=ax_psd)
        asef_histogram(famed_obj,ax_asef,chunk=chunk)
        plt.setp(ax_psd.get_xticklabels(), visible=False)
        ax_text = fig.add_axes([0.36,0.88,0.65,0.25],xticks=[],yticks=[])
        text_panel(famed_obj,ax_text,chunk=chunk)
    else:
        fig = plt.figure(figsize=(18,6))
        plt.clf()
        ax_psd_total = fig.add_axes([0.05,0.1,0.94,0.88])
        psd_total_plot(famed_obj,ax_psd_total)


def echelle_plot(famed_obj):
    print('This feature is not yet implemented')


def complete_plot(famed_obj,chunk):
    """
    Produce the COMPLETE output plot for FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    chunk : float (or int)
        The chunk identifier for which the plot is desired.
    """

    fig = plt.figure(figsize=(18,6))
    plt.clf()
    ax_psd = fig.add_axes([0.05,0.1,0.94,0.88])
    psd_fit_plot(famed_obj,chunk,ax_psd)


def numax_comparison_plot(famed_obj,ax=None,display_xlabel=True):
    """
    Plots the different values of numax that are considered for the evaluation of a final guess in the
    BACKGROUND module of FAMED.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()

    catalog_id = famed_obj.catalog_id
    star_id = famed_obj.star_id
    data_dir,star_dir,results_dir,_ = bkg.get_working_paths(catalog_id,star_id,famed_obj.bkg_fit_subdir,famed_obj.cp.diamonds_path)
    freq,psd = bkg.get_background_data(catalog_id,star_id,data_dir)

    dnu = astero.compute_dnu_scaling(famed_obj.numax_guess)
    freqbin = np.median(np.diff(freq))

    width = np.round(dnu/freqbin)
    win_len=int(width)
    if win_len % 2 == 0: win_len += 1
    psd_smth = smooth(psd,window_len=win_len,window='flat')

    numaxes = np.array([famed_obj.numax_2DACF,famed_obj.numax_CoV,famed_obj.numax_scaling])
    numaxes_sig = np.array([famed_obj.numax_sig_2DACF,famed_obj.numax_sig_CoV,0.0])
    max_numaxes = numaxes+numaxes_sig
    min_numaxes = numaxes-numaxes_sig
    tmp_numaxes_nonzero = np.where(famed_obj.numax_final_weights != 0.0)[0]
    if len(tmp_numaxes_nonzero) != 0:
        numaxes = numaxes[tmp_numaxes_nonzero]

    if len(numaxes) > 1:
        numax_range = np.max(numaxes)-np.min(numaxes)
        numax_sdv = famed_obj.numax_sig_guess
    elif len(numaxes) == 1:
        numax_range = 4*dnu
        numax_sdv = 0.0
  
    interesting_zone = np.where((freq > famed_obj.numax_guess - 3*dnu) & (freq < famed_obj.numax_guess + 3*dnu))[0]
    height = np.max(psd[interesting_zone])
    #height /= np.max(height) 
    min_psd = height*0.002
    max_psd = height*5.0
    height_range = max_psd - min_psd

    ax.semilogy(freq,psd,'-',color=famed_obj.cp.psd_psd)
    ax.plot(freq,psd_smth,'-',color='lightskyblue',lw=2)
    ax.set_ylabel(r'PSD (ppm$^2$/$\mu$Hz)')
    
    if display_xlabel:
        ax.set_xlabel(r'$\nu_\mathrm{max}$ Guess ($\mu$Hz)')
    else:
        ax.set_xticklabels([])

    if not famed_obj.flag_input_numax_fit:
        min_numax_allowed = np.min(numaxes)-numax_range*10
        if min_numax_allowed < 0: min_numax_allowed = 0.

        max_numax_allowed = np.max(numaxes)+numax_range*10
        if max_numax_allowed > famed_obj.nyquist: max_numax_allowed = famed_obj.nyquist
        
        x = np.linspace(min_numax_allowed,max_numax_allowed,1000)

        tmp_err = np.where((x >= famed_obj.numax_guess-numax_sdv*famed_obj.cp.n_sigma_numax_outlier) & (x <= famed_obj.numax_guess+numax_sdv*famed_obj.cp.n_sigma_numax_outlier))[0]
        upper_numax = np.zeros(len(tmp_err)) + max_psd
        lower_numax = np.zeros(len(tmp_err)) + min_psd
        ax.fill_between(x[tmp_err], lower_numax, upper_numax, color='forestgreen', alpha=0.3)
    else:
        numax_sdv = 0.0

    if not famed_obj.flag_input_numax_fit:
        ax.errorbar(famed_obj.numax_2DACF,min_psd + height_range*0.032,xerr=famed_obj.numax_sig_2DACF,
            color='violet',mec='violet',marker='o',mfc='purple',ms=10*famed_obj.numax_final_weights[0],
            label=r' $\nu_\mathrm{max}^\mathrm{2DACF}$')
        ax.errorbar(famed_obj.numax_CoV,min_psd + height_range*0.08,xerr=famed_obj.numax_sig_CoV,
            color='gold',mec='gold',marker='o',mfc='darkorange',ms=10*famed_obj.numax_final_weights[1],
            label=r' $\nu_\mathrm{max}^\mathrm{CoV}$')
    
        if famed_obj.numax_final_weights[2] != 0.0:
            if famed_obj.flag_input_numax_guess:
                ax.errorbar(famed_obj.numax_scaling,min_psd + height_range*0.013,xerr=0,
                    color='coral',mec='coral',marker='o',mfc='orangered',ms=10*famed_obj.numax_final_weights[2],
                    label=r' $\nu_\mathrm{max}^\mathrm{IG}$')
            else:
                ax.errorbar(famed_obj.numax_scaling,min_psd + height_range*0.013,xerr=0,
                    color='deepskyblue',mec='deepskyblue',marker='o',mfc='blue',ms=10*famed_obj.numax_final_weights[2],
                    label=r' $\nu_\mathrm{max}^\mathrm{SR}$')

    ax.errorbar(famed_obj.numax_guess,min_psd + height_range*0.2,xerr=numax_sdv,
        color='limegreen',mec='limegreen',marker='*',mfc='olivedrab',ms=10,
        label=r' $\nu_\mathrm{max}^\mathrm{FG}$')

    ax.axvline(famed_obj.numax_guess,ls=':',color='limegreen',lw=2)
#    ax.axhline(min_psd + height_range*0.2,ls=':',color='greenyellow',lw=1)
  
    valid = (max_numaxes > 0)
    max_plot_freq = np.max(max_numaxes[valid])+dnu*3
    if max_plot_freq > famed_obj.nyquist: max_plot_freq = famed_obj.nyquist

    min_plot_freq = np.min(min_numaxes[valid])-dnu*4
    if min_plot_freq < 0.0: min_plot_freq = 0.0

    if famed_obj.numax_guess >= (min_plot_freq + (max_plot_freq - min_plot_freq)/2.):
        ax.legend(loc="lower left",fontsize=14) 
    else:
        ax.legend(loc="lower right",fontsize=14) 
    
    ax.set_xlim(min_plot_freq,max_plot_freq)
    ax.set_ylim(min_psd,max_psd)
    

def numax_weights_plot(famed_obj,ax=None):
    """
    Plots the kernel density for the different nuMax guess values considered for the evaluation of a final guess in the
    BACKGROUND module of FAMED.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()

    dnu = astero.compute_dnu_scaling(famed_obj.numax_guess)
    numaxes = np.array([famed_obj.numax_2DACF,famed_obj.numax_CoV,famed_obj.numax_scaling])
    numaxes_sig = np.array([famed_obj.numax_sig_2DACF,famed_obj.numax_sig_CoV,0.0])
    max_numaxes = numaxes+numaxes_sig
    min_numaxes = numaxes-numaxes_sig
    tmp_numaxes_nonzero = np.where(famed_obj.numax_final_weights != 0.0)[0]
    if len(tmp_numaxes_nonzero) > 1:
        numax_range = np.max(numaxes)-np.min(numaxes)
    elif len(tmp_numaxes_nonzero) == 1:
        numax_range = 4*dnu

    valid = (max_numaxes > 0)
    max_plot_freq = np.max(max_numaxes[valid])+dnu*3
    if max_plot_freq > famed_obj.nyquist: max_plot_freq = famed_obj.nyquist

    min_plot_freq = np.min(min_numaxes[valid])-dnu*4
    if min_plot_freq < 0.0: min_plot_freq = 0.0

    x = np.linspace(min_plot_freq,max_plot_freq,1000)
    zero = np.zeros(len(x))

    if numaxes_sig[0] != 0:
        g0 = famed_obj.numax_final_weights[0]*np.exp(-1.0*(x - numaxes[0])**2/(2*numaxes_sig[0]**2))
    else:
        g0 = np.zeros(len(x))

    if numaxes_sig[1] != 0:
        g1 = famed_obj.numax_final_weights[1]*np.exp(-1.0*(x - numaxes[1])**2/(2*numaxes_sig[1]**2))
    else:
        g1 = np.zeros(len(x))

    g2 = np.exp(-1.0*(x - famed_obj.numax_guess)**2/(2*famed_obj.numax_sig_guess**2))

    gm = g0 + g1

    ax.plot(x,gm,'-',color='gray',lw=2,alpha=0.8)
    ax.plot(x,g0,'-',color='purple',lw=2,alpha=0.8)
    ax.plot(x,g1,'-',color='darkorange',lw=2,alpha=0.8)
    ax.plot(x,g2,'-',color='olivedrab',lw=2,alpha=0.8)
    if famed_obj.flag_input_numax_guess:
        ax.axvline(famed_obj.numax_scaling,0,famed_obj.numax_final_weights[2],ls='-',color='orangered',lw=2)
    else:
        ax.axvline(famed_obj.numax_scaling,0,famed_obj.numax_final_weights[2],ls='-',color='deepskyblue',lw=2)
    ax.fill_between(x, zero, gm, color='lightgrey', alpha=0.4)
    ax.fill_between(x, zero, g0, color='violet', alpha=0.2)
    ax.fill_between(x, zero, g1, color='gold', alpha=0.2)
    ax.fill_between(x, zero, g2, color='limegreen', alpha=0.2)
    ax.axvline(famed_obj.numax_guess,ls=':',color='limegreen',lw=2)
    ax.set_ylabel(r'KDE')
    ax.set_xlabel(r'$\nu_\mathrm{max}$ Guess ($\mu$Hz)')
    ax.set_xlim(min_plot_freq,max_plot_freq)
    ax.set_ylim(0.0,np.max(gm)*1.2)


def collapsed_acf_plot(famed_obj,ax=None,display_xlabel=True):
    """
    Plots the resulting collapsed ACF out of the 2DACF computed for obtaining a guess of nuMax from
    a power spectral density
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel(r'Collapsed 2DACF')

    min_CACF = 1.0
    max_CACF = 0.0
    min_freq_CACF = 1.0

    if display_xlabel:
        ax.set_xlabel(r'Frequency ($\mu$Hz)')
    else:
        ax.set_xticklabels([])

    for data in famed_obj.ACF_results.values():
        freq_CACF = np.asarray(data["bin_centers"])
        CACF = np.asarray(data["cacf_raw"])
        smooth_CACF = np.asarray(data["cacf_smoothed"])

        # 1. Plot raw and smoothed CACFs
        if famed_obj.cp.cov_acf_plot_scale == 'log':
            ax.semilogx(freq_CACF,CACF,'-',lw=1,alpha=0.4,zorder=-5,color='steelblue')
            ax.semilogx(freq_CACF,smooth_CACF,'-',alpha=0.4,zorder=-4,lw=1,color='k') 
        else:
            ax.plot(freq_CACF,CACF,'-',lw=1,alpha=0.4,zorder=-5,color='steelblue')
            ax.plot(freq_CACF,smooth_CACF,'-',lw=1,alpha=0.4,zorder=-4,color='k') 
   
        # 2. Plot FAP curves if present
        if "fap" in data and data["fap"] is not None:
            ax.plot(freq_CACF, data["fap"], c='green', alpha=0.3, zorder=-2)

        # 3. Plot Gaussian fit if present
        if "fit_params" in data and data["fit_params"] is not None:    
            fit_vals = data["fit_params"]

        x = np.linspace(np.min(freq_CACF), np.max(freq_CACF), len(freq_CACF) * 10)
        y_fit = gaussian_func_flat(x, fit_vals["amp"], fit_vals["numax"], fit_vals["sigma"], fit_vals["offset"])
        ax.plot(x, y_fit, c="r", lw=1, alpha=0.3, zorder=-3)

        if np.min(CACF) < min_CACF:
            min_CACF = np.min(CACF)

        if np.max(CACF) > max_CACF:
            max_CACF = np.max(CACF)

        if np.min(freq_CACF) < min_freq_CACF:
            min_freq_CACF = np.min(freq_CACF)


    if famed_obj.flag_input_numax_guess: 
        ax.axvline(famed_obj.numax_scaling,ls=':',
            color='coral',zorder=-1,
            label=r' $\nu_\mathrm{max}^\mathrm{IG}$')
    else:
        if famed_obj.numax_scaling != 0:
            ax.axvline(famed_obj.numax_scaling,ls=':',
                color='deepskyblue',zorder=-1,
                label=r' $\nu_\mathrm{max}^\mathrm{SR}$')
    
    # 4. Plot final nuMax value with its uncertainty
    ax.axvline(famed_obj.numax_2DACF,ls='-.',
        color='violet',zorder=1,
        label=r' $\nu_\mathrm{max}^\mathrm{2DACF}$')
    ax.errorbar(famed_obj.numax_2DACF,max_CACF,xerr=famed_obj.numax_sig_2DACF,ecolor='violet',marker='o',mfc='purple',ms=7)
    
    ax.set_ylim(min_CACF,max_CACF*1.3)
    ax.set_xlim(min_freq_CACF,famed_obj.nyquist)

    if famed_obj.numax_2DACF >= (famed_obj.nyquist)/2.:
        ax.legend(loc="upper left",fontsize=14) 
    else:
        ax.legend(loc="upper right",fontsize=14) 


def cov_plot(famed_obj,ax=None):
    """
    Plot the coefficients of variation as a function of frequency for the BACKGROUND
    module of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel(r'Coeff. of Variation')
    ax.set_xlabel(r'Frequency ($\mu$Hz)')

    min_CoV = 1.0
    max_CoV = 0.0
    min_freq_CoV = 1.0

    for data in famed_obj.CoV_results.values():
        freq_CoV = np.asarray(data["bin_centers"])
        CoV = np.asarray(data["cov"])
        smooth_CoV = np.asarray(data["cov_smoothed"])

        # 1. Plot raw and smoothed CoVs
        if famed_obj.cp.cov_acf_plot_scale == 'log':
            ax.semilogx(freq_CoV,CoV,'-',lw=1,alpha=0.4,zorder=-5,color='steelblue')
            ax.semilogx(freq_CoV,smooth_CoV,'-',alpha=0.4,zorder=-4,lw=1,color='k') 
        else:
            ax.plot(freq_CoV,CoV,'-',lw=1,alpha=0.4,zorder=-5,color='steelblue')
            ax.plot(freq_CoV,smooth_CoV,'-',lw=1,alpha=0.4,zorder=-4,color='k') 
   
        # 2. Plot FAP curves if present
        if "fap" in data and data["fap"] is not None:
            ax.plot(freq_CoV, np.asarray(data["fap"]), c='green', alpha=0.3, zorder=-2)

        # 3. Plot Gaussian fit if present
        if "fit_params" in data and data["fit_params"] is not None:    
            fit_vals = data["fit_params"]

        x = np.linspace(np.min(freq_CoV), np.max(freq_CoV), len(freq_CoV) * 10)
        y_fit = gaussian_func_flat(x, fit_vals["amp"], fit_vals["numax"], fit_vals["sigma"], fit_vals["offset"])
        ax.plot(x, y_fit, c="r", lw=1, alpha=0.3, zorder=-3)

        if np.min(CoV) < min_CoV:
            min_CoV = np.min(CoV)

        if np.max(CoV) > max_CoV:
            max_CoV = np.max(CoV)

        if np.min(freq_CoV) < min_freq_CoV:
            min_freq_CoV = np.min(freq_CoV)

    #difference = famed_obj.CoV - famed_obj.faps_CoV
    #good_region = np.where((difference > 0) & (famed_obj.freq_CoV >= (famed_obj.numax_CoV - 3*famed_obj.numax_sig_CoV)) & (famed_obj.freq_CoV <= (famed_obj.numax_CoV + 3*famed_obj.numax_sig_CoV)))[0]

    freq_CoV = np.linspace(min_freq_CoV, famed_obj.nyquist, 500)
    upper_CoV_limit = 2.69*freq_CoV**0.154
    ax.fill_between(freq_CoV, upper_CoV_limit, 10, color='tomato', alpha=0.5)

    #if len(good_region) > 0:
    #    ax.fill_between(famed_obj.freq_CoV[good_region], famed_obj.faps_CoV[good_region], famed_obj.CoV[good_region], color='magenta', alpha=0.4)
    
    
    if famed_obj.flag_input_numax_guess: 
        ax.axvline(famed_obj.numax_scaling,ls=':',color='coral',zorder=-1,label=r' $\nu_\mathrm{max}^\mathrm{IG}$')
    else:
        if famed_obj.numax_scaling != 0:
            ax.axvline(famed_obj.numax_scaling,ls=':',color='deepskyblue',zorder=-1,label=r' $\nu_\mathrm{max}^\mathrm{SR}$')
    
    # 4. Plot final nuMax value with its uncertainty
    ax.axvline(famed_obj.numax_CoV,ls='-.',color='gold',zorder=0,label=r' $\nu_\mathrm{max}^\mathrm{CoV}$')
    ax.errorbar(famed_obj.numax_CoV,np.max(max_CoV),xerr=famed_obj.numax_sig_CoV,ecolor='gold',marker='o',mfc='darkorange',ms=7)
    
    ax.set_ylim(min_CoV, max_CoV*1.3)
    ax.set_xlim(min_freq_CoV, famed_obj.nyquist)

    if famed_obj.numax_CoV >= (famed_obj.nyquist)/2.:
        ax.legend(loc="upper left",fontsize=14) 
    else:
        ax.legend(loc="upper right",fontsize=14) 


def amax_plot(famed_obj,ax=None):
    """
    Plot the spectrum of the smoothed amplitude per radial mode for the BACKGROUND
    module of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """

    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel(r'Amplitude (ppm)')
    ax.set_xlabel(r'Frequency ($\mu$Hz)')
    ax.plot(famed_obj.freq_amp_bkg,famed_obj.amp_bkg,'-',lw=2,color='lightgrey')
    ax.set_ylim(0,np.max(famed_obj.amp_bkg)*1.2)

    tmp_sig = np.where((famed_obj.freq_amp_bkg <= famed_obj.freq_amp_max_sig) & (famed_obj.freq_amp_bkg >= famed_obj.freq_amp_min_sig))[0]
    freq_sig_interval = famed_obj.freq_amp_bkg[tmp_sig]
    amp_sig_interval_upper = famed_obj.amp_bkg[tmp_sig]
    amp_sig_interval_lower = np.zeros(len(freq_sig_interval))
    ax.fill_between(freq_sig_interval, amp_sig_interval_lower, amp_sig_interval_upper, color='lightblue', alpha=0.8)
    ax.axvline(famed_obj.numax,lw=1,ls=':',color='magenta')
    ax.errorbar(famed_obj.numax,famed_obj.amax,yerr=famed_obj.amax_sig,ecolor='darkorange',marker='o',mfc='darkorange',ms=8)
    
    #plt.text(.1,.075,'%s%s'% (catalog_id,star_id), size='xx-large', transform=ax1.transAxes)

def get_background_plot_labels(model_name):
    """
    Get the labels of the free parameters of the input model to be used only for plotting purposes
    """

    plot_labels = [r'W (ppm$^2$/$\mu$Hz)',
                   r'$\sigma_\mathrm{color}$ (ppm)',
                   r'$\nu_\mathrm{color}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{long}$ (ppm)',
                   r'$\nu_\mathrm{long}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{gran,1}$ (ppm)',
                   r'$\nu_\mathrm{gran,1}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{gran,2}$ (ppm)',
                   r'$\nu_\mathrm{gran,2}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{gran}^{org}$ (ppm)',
                   r'$\nu_\mathrm{gran}^{org}$ ($\mu$Hz)',
                   r'H$_\mathrm{osc,2}$ (ppm$^2$/$\mu$Hz)',
                   r'$\nu_\mathrm{max,2}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{env,2}$ ($\mu$Hz)',
                   r'H$_\mathrm{osc}$ (ppm$^2$/$\mu$Hz)',
                   r'$\nu_\mathrm{max}$ ($\mu$Hz)',
                   r'$\sigma_\mathrm{env}$ ($\mu$Hz)']


    if model_name == 'FlatNoGaussian':
        plot_labels = [plot_labels[0]]

    if model_name == 'Flat':
        plot_labels = [plot_labels[0]] + plot_labels[-3:]

    if model_name == 'Original':
        plot_labels = [plot_labels[0]] + plot_labels[9:11] + plot_labels[-3:]

    if model_name == 'OneHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[7:9]

    if model_name == 'OneHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[7:9] + plot_labels[-3:]

    if model_name == 'OneHarveyColor':
        plot_labels = plot_labels[0:3] + plot_labels[7:9] + plot_labels[-3:]

    if model_name == 'TwoHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[5:9]
    
    if model_name == 'TwoHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[5:9] + plot_labels[-3:]
    
    if model_name == 'TwoHarveyColor':
        plot_labels = plot_labels[0:3] + plot_labels[5:9] + plot_labels[-3:]
    
    if model_name == 'TwoHarveyTwoGaussians':
        plot_labels = [plot_labels[0]] + plot_labels[5:9] + plot_labels[-3:] + plot_labels[11:14]

    if model_name == 'ThreeHarveyNoGaussian':
        plot_labels = [plot_labels[0]] + plot_labels[3:9]
    
    if model_name == 'ThreeHarvey':
        plot_labels = [plot_labels[0]] + plot_labels[3:9] + plot_labels[-3:]

    if model_name == 'ThreeHarveyColor':
        plot_labels = plot_labels[0:9] + plot_labels[-3:] 
 
    if model_name == 'ThreeHarveyTwoGaussians':
        plot_labels = [plot_labels[0]] + plot_labels[3:9] + plot_labels[-3:] + plot_labels[11:14]

    return plot_labels


def prior_plot(famed_obj,parameter,full_range=None,ax=None,display_ylabel=True):
    """
    """
    prefix = 'background_'
    catalog_id = famed_obj.catalog_id
    star_id = famed_obj.actual_star_id
    data_dir, star_dir, results_dir, _ = bkg.get_working_paths(catalog_id,star_id,famed_obj.bkg_fit_subdir,famed_obj.cp.diamonds_path)
    model_name = bkg.get_background_name(results_dir)
    plot_labels = get_background_plot_labels(model_name)

    params,lower_error,upper_error = bkg.get_background_params(results_dir)
    n_params = len(params)
    hyperpar1,hyperpar2,hyperpar3,hyperpar4,prior_type,log_density = bkg.get_prior_parameters(results_dir)
    prior_type_name = ['flat','gauss','s-gauss','g-flat']

    if ax is None:
        plt.clf()
        ax = plt.axes()

    if parameter < 0:
        parameter = n_params + parameter
        
    if parameter < 10:
        parstr = '0' + str(parameter)
    else:
        parstr = str(parameter)

    hyperpars = [hyperpar1[parameter],hyperpar2[parameter],hyperpar3[parameter],hyperpar4[parameter]]
    
    if not os.path.isfile(results_dir + prefix + 'parameterSummary.txt') or not os.path.isfile(results_dir + prefix + 'marginalDistribution0' + parstr + '.txt'):
        par = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt')
        posterior = np.loadtxt(results_dir + prefix + 'posteriorDistribution.txt')
        
        if full_range:
            min_value = np.min(par)
            max_value = np.max(par)
        else:
            min_value = params[parameter]-lower_error[parameter]*6
            max_value = params[parameter]+upper_error[parameter]*6

        binwidth = (max_value - min_value)/40.0
        n_bins = int(np.round((np.max(par) - np.min(par))/binwidth))

        hist_y, hist_x, _ = ax.hist(par,weights=posterior,bins=n_bins,color='mediumseagreen',alpha=.5,edgecolor=famed_obj.cp.cov_acf_line)
 
        amplitude = np.max(hist_y)*.3
        par_sorted = np.sort(par)
        prior_pdf = bkg.prepare_prior_distribution(hyperpars,prior_type[parameter],par_sorted,amplitude)

        ax.fill_between(par_sorted,prior_pdf,color='orange',alpha=.8)

        ax.hist(par,weights=posterior,bins=n_bins,color='mediumseagreen',alpha=.5,lw=2,edgecolor=famed_obj.cp.cov_acf_line)
        ax.set_xlim(min_value,max_value)

        if display_ylabel:
            ax.set_ylabel('Norm. Counts')
        else:
            ax.set_yticklabels([])
        ax.set_xlabel(plot_labels[parameter])

        tmpci = np.where((hist_x>(params[parameter]-lower_error[parameter])) & (hist_x<(params[parameter]+upper_error[parameter])))[0]
        ci = hist_x[tmpci]
        postci = hist_y[tmpci]
        ax.fill_between(ci,postci,color='mediumseagreen',alpha=.9)
        ax.vlines(params[parameter],0,hist_y.max(),lw=2,color='deeppink',linestyle='--')
        x_text = min_value + (max_value-min_value)*0.05
        ax.text(x_text,np.max(hist_y) + (np.max(hist_y) - np.min(hist_y))*0.20,r'$\pi$ type: %s'%(prior_type_name[int(prior_type[parameter])]), c=famed_obj.cp.cov_acf_line,fontsize=14)
        ax.text(x_text,np.max(hist_y) + (np.max(hist_y) - np.min(hist_y))*0.10,r'median: %.1f'%(params[parameter]), c=famed_obj.cp.cov_acf_line,fontsize=14)
    else:        
        par,marg = np.loadtxt(results_dir + prefix + 'marginalDistribution0' + parstr + '.txt',unpack=True)

        binwidth = np.median(np.diff(par))
        width = np.round((np.max(par)-np.min(par))/40./binwidth)
        win_len=int(width)
        if win_len % 2 == 0: win_len += 1
        marg_smth = smooth(marg,window_len=win_len,window='flat')
        marg = marg_smth
        marg /= np.max(marg)
        amplitude = np.max(marg)*.3
        prior_pdf = bkg.prepare_prior_distribution(hyperpars,prior_type[parameter],par,amplitude)
                
        ax.plot(par,prior_pdf,ls='None',lw=1.)
        ax.plot(par,marg,linestyle='-',lw=2.0,color=famed_obj.cp.cov_acf_line)
        if full_range:
            min_value = np.min(par)
            max_value = np.max(par)
        else:
            min_value = params[parameter]-lower_error[parameter]*6
            max_value = params[parameter]+upper_error[parameter]*6
            
        ax.set_xlim(min_value,max_value)
        #plt.rc('xtick', labelsize=14)    # fontsize of the tick labels
        #plt.rc('ytick', labelsize=14)
        ax.set_ylim(0,np.max(marg)*1.1)

        if display_ylabel:
            ax.set_ylabel('Norm. Smoothed MPD')
        else:
            ax.set_yticklabels([])
        ax.set_xlabel(plot_labels[parameter])
            
        tmpci = np.where((par>(params[parameter]-lower_error[parameter])) & (par<(params[parameter]+upper_error[parameter])))[0]
        ci = par[tmpci]
        postci = marg[tmpci]
        ax.fill_between(par,prior_pdf,color='orange',alpha=.8)
        ax.fill_between(ci,postci,color='lightskyblue',alpha=.8)
        ax.vlines(params[parameter],0,max(marg)*1.1,lw=2,color='deeppink', linestyle='--')
        x_text = min_value + (max_value-min_value)*0.05
        ax.text(x_text,1.25,r'$\pi$ type: %s'%(prior_type_name[int(prior_type[parameter])]), c=famed_obj.cp.cov_acf_line,fontsize=14)
        ax.text(x_text,1.15,r'median: %.1f'%(params[parameter]), c=famed_obj.cp.cov_acf_line,fontsize=14)
            

def evolution_plot(famed_obj,parameter,ax=None,display_xlabel=True):
    """
    Plot the evolution of an input free parameter of the background model by means of
    the nested sampling computed by DIAMONDS.
    """

    prefix = 'background_'
    catalog_id = famed_obj.catalog_id
    star_id = famed_obj.actual_star_id
    data_dir, star_dir, results_dir, _ = bkg.get_working_paths(catalog_id,star_id,famed_obj.bkg_fit_subdir,famed_obj.cp.diamonds_path)
    model_name = bkg.get_background_name(results_dir)
    plot_labels = get_background_plot_labels(model_name)
    params,lower_error,upper_error = bkg.get_background_params(results_dir)
    n_params = len(params)

    if ax is None:
        plt.clf()
        ax = plt.axes()

    if parameter < 0:
        parameter = n_params + parameter
        
    if parameter < 10:
        parstr = '0' + str(parameter)
    else:
        parstr = str(parameter)

    sampling = np.loadtxt(results_dir + prefix + 'parameter0' + parstr + '.txt',unpack=True)

    ax.set_xlim(0,sampling.size)
    ax.set_ylim(np.min(sampling),np.max(sampling))

    if display_xlabel:
        ax.set_xlabel(r'Nested iteration')
    else:
        ax.set_xticklabels([])

    ax.set_ylabel(plot_labels[parameter])
    
    if params[parameter]-2*lower_error[parameter] <= np.min(sampling) or params[parameter]+2*upper_error[parameter] >= np.max(sampling):
        ax.plot(sampling,'.',c=famed_obj.cp.nested_dots,ms=1)
    else:
        ax.plot(sampling,'.',c='limegreen',ms=1)

    ax.axhline(params[parameter],ls='-',color='gold',lw=2)


def psd_plot_bkg(famed_obj,ax=None):
    """
    Plot the PSD and estimated background model from the BACKGROUND module of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the BACKGROUND 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    catalog_id = famed_obj.catalog_id
    star_id = famed_obj.star_id
    actual_star_id = famed_obj.actual_star_id
    data_dir,_,_,_ = bkg.get_working_paths(catalog_id,star_id,famed_obj.bkg_fit_subdir,famed_obj.cp.diamonds_path)
    freq,psd = bkg.get_background_data(catalog_id,star_id,data_dir)
    
    if famed_obj.flag_averaged_psd:
        freq_avg,psd_avg = bkg.get_background_data(catalog_id,star_id + '_avg',data_dir)
    
    _,_,results_dir,_ = bkg.get_working_paths(catalog_id,actual_star_id,famed_obj.bkg_fit_subdir,famed_obj.cp.diamonds_path)
    model_name = bkg.get_background_name(results_dir)
    params, _, _ = bkg.get_background_params(results_dir)

    if famed_obj.cp.integration_frequency == 0.0:
        integration_frequency = famed_obj.nyquist
    else:
        integration_frequency = famed_obj.cp.integration_frequency
    b1,b2,h_long,h_gran1,h_gran2,h_gran_original,g,g2,w,h_color = bkg.background_function(params,freq,integration_frequency,model_name)

    numax = params[-2]
    dnu = famed_obj.acf_dnu_bkg
    freqbin = np.median(np.diff(freq))
    width = np.round(dnu/freqbin)
    win_len=int(width)
    if win_len % 2 == 0: win_len += 1
    psd_smth = smooth(psd,window_len=win_len,window='flat')

    if ax is None:
        plt.clf()
        ax = plt.axes()

    ax.axvline(famed_obj.numax,ls=':',c='lightgrey',lw=1)
    ax.loglog(freq,psd,c='steelblue',label='Full PSD')

    if famed_obj.flag_averaged_psd:
        ax.loglog(freq_avg,psd_avg,c='lightsteelblue',label='Averaged PSD')
    
    if numax > 5.:
        min_freq = 1e-1
    else:
        min_freq = np.min(freq)
    
    min_freq = np.min(freq) # original
    max_freq = np.max(freq) # original
    #min_freq = 0.5
    #max_freq = 283.0
    #min_freq = 1.0
    #max_freq = 8496.0
    #min_freq = 0.1    # evolved rgb
    #max_freq = 4166.0
    ax.set_xlim(min_freq, max_freq)
    ax.set_ylim(np.min(w)*0.1,np.max(psd))     # original
    #ax.set_ylim(0.87,1010228.0)     # freq. res. degradation
    #ax.set_ylim(np.min(w)*0.1,np.max(psd)*0.3)     # KIC 12008916
    #ax.set_ylim(np.min(w)*0.1,np.max(psd)*1.5)     # SG
    #ax.set_ylim(0.01,200)     # mock
    ax.set_xlabel(r'Frequency ($\mu$Hz)')
    ax.set_ylabel(r'PSD (ppm$^2$/$\mu$Hz)')
    ax.plot(freq,psd_smth,'k',lw=2)
    ax.plot(freq,g,'m-.',lw=2)
    ax.plot(freq,g2,'m-.',lw=2)
    ax.plot(freq,h_color,'y-.',lw=2)
    ax.plot(freq,h_long,'b-.',lw=2)
    ax.plot(freq,h_gran1,'b-.',lw=2)
    ax.plot(freq,h_gran2,'b-.',lw=2)
    ax.plot(freq,h_gran_original,'b-.',lw=2)
    ax.plot(freq,w,'-.',lw=2,c='darkorange')
    ax.plot(freq,b1,'r-',lw=3)
    ax.plot(freq,b2,'g--',lw=2)
    #ax.legend(loc="lower left",fontsize=12)
    # 'KIC 3744681 - Secondary Clump'
    # 'KIC 12008916 - RGB'
    # 'KIC 4448777 - Early RGB'
    # 'KIC 12069424 - MS'
    # 'KIC 8561221 - Late SG'
    # 'KIC 4351319 - Late SG'
    # r'Evolved RGB - Model: $\mathcal{H}^3_\mathrm{G}$'
    #scal = 0.08   3744681
    #scal = 0.176   #KIC 12008916
    #scal = 0.14   #freq. res. degradation
    #scal = 0.1   #KIC 3744681
    #scal = 0.23   #KIC 4448777
    #scal = 0.23   #KIC 12008916
    #x_start = 0.15   # LC
    #x_start = 1.47   # SC
    #y_start = 0.60
    #y_start = np.exp(scal*np.log(np.max(psd)-(np.min(w)*0.1))) + np.min(w)*0.1     # RGs
    #y_start = np.exp(scal*np.log(1010228.0-0.87)) + 0.87     # RGs
    #x_start = 0.15 # evolved RGB
    #y_start = 60.0 
    # x_start = 0.17 mock
    # y_start = 0.05 mock 
    #ax.set_xticklabels([])
    #$\mathcal{H}^2_\mathrm{CG}
    #ann = ax.annotate('',xy=(15,0.55),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(15,0.8),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color='red', lw=2, arrowstyle='-|>'))
    ann = ax.annotate('',xy=(famed_obj.numax,.90),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(famed_obj.numax,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color='limegreen', lw=2, arrowstyle='-|>'))
    #ax.text(x_start,y_start,'T = 30 d',size=20,verticalalignment='baseline', horizontalalignment='left', 
    #        bbox=dict(boxstyle="round",
    #               ec=(0.5, 0.5, 0.5),
    #               fc=(0.5, 0.8, 0.8),
    #               ))
    ann.arrow_patch.set_clip_box(ax.bbox)


def nested_iterations_plot(famed_obj,ax=None,chunk=None):
    """
    Plot the nested iterations from a multimodal sampling run of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if chunk is not None:
        nested_iters = famed_obj.nested_iters[chunk]
    else:
        nested_iters = famed_obj.nested_iters
    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel(r'Frequency ($\mu$Hz)')
    ax.set_xlabel('Nested iteration')
    ax.plot(nested_iters,'.',c=famed_obj.cp.nested_dots,zorder=1,ms=1)
    ax.set_xlim(0,len(nested_iters))
    plt.annotate('',xy=(.9,famed_obj.numax,),xycoords=transforms.blended_transform_factory(ax.transAxes,ax.transData),xytext=(1,famed_obj.numax),textcoords=transforms.blended_transform_factory(ax.transAxes,ax.transData),arrowprops=dict(color=famed_obj.cp.numax_arrow, lw=3, arrowstyle='-|>'),clip_on=True)


def psd_plot(famed_obj,ax=None,chunk=None):
    """
    Plot the PSD and identified modes from the GLOBAL or CHUNK module of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if chunk is not None:
        freq, psd, spsd, bg_level,low_cut = famed_obj.freq[chunk], famed_obj.psd[chunk], famed_obj.spsd[chunk], famed_obj.bg_level[chunk], famed_obj.low_cut_frequency[chunk]
        modes,orders,degrees,sigs = famed_obj.freqs[chunk], famed_obj.orders[chunk], famed_obj.degrees[chunk], famed_obj.freqs_sig[chunk]
    else:
        freq, psd, spsd, bg_level = famed_obj.freq, famed_obj.psd, famed_obj.spsd, famed_obj.bg_level
        modes,orders,degrees,sigs = famed_obj.freqs, famed_obj.orders, famed_obj.degrees, famed_obj.freqs_sig
    
    if ax is None:
        plt.clf()
        ax = plt.axes()
        ax.set_xlabel(r'Frequency ($\mu$Hz)')
    ax.set_ylabel(r'PSD (ppm$^2/\mu$Hz)')
    ax.semilogy(freq,psd,'-',c=famed_obj.cp.psd_psd)
    ax.semilogy(freq,spsd,'-',c=famed_obj.cp.psd_spsd,lw=2)
    ax.semilogy(freq,bg_level,'--',c=famed_obj.cp.psd_bg,lw=2)
    ax.set_xlim(min(freq),max(freq))
    ax.set_ylim(min(bg_level)*.85,max(spsd)*100)
    
    if chunk is None:
        # nu_max arrow
        ann = ax.annotate('',xy=(famed_obj.numax,.92),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(famed_obj.numax,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.numax_arrow, lw=3, arrowstyle='-|>'))
        ann.arrow_patch.set_clip_box(ax.bbox)

        # Shading for global regions
        for i in range(0,len(famed_obj.separations)-1):
            if i%2 == 0:
                ax.axvspan(famed_obj.separations[i],famed_obj.separations[i+1],color=famed_obj.cp.psd_chunk1,alpha=1,ec='None')
                ax.text((famed_obj.separations[i]+famed_obj.separations[i+1])/2,.88,r'$%i$'%i,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),fontweight='heavy',fontsize='medium',color=famed_obj.cp.psd_chunkN,zorder=4,clip_on=True)
            else:
                ax.axvspan(famed_obj.separations[i],famed_obj.separations[i+1],color=famed_obj.cp.psd_chunk2,alpha=1,ec='None')
                ax.text((famed_obj.separations[i]+famed_obj.separations[i+1])/2,.88,r'$%i$'%i,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),fontweight='heavy',fontsize='medium',color=famed_obj.cp.psd_chunkN,zorder=4,clip_on=True)
    else:
        ## Lower cutoff for frequencies searched:
        if low_cut is not None:
            plt.axvline(low_cut,ls='--',color=famed_obj.cp.asef_bar)
        #### Fade-away shading of regions for l=0,1,2,3  at back
        colors = ['b','r','g','grey']
        intervals = np.linspace(.1,1,50)#**3
        if modes is not None:
            for mode,order,degree,sig in zip(modes,orders,degrees,sigs):
                for i in range(0,len(intervals)):
                    plt.axvspan(mode-intervals[i]*3*sig,mode+intervals[i]*3*sig,facecolor=colors[degree],edgecolor=colors[degree],alpha=.01,zorder=1)
        
        ### v0-dnu/2 line  on very top
        plt.axvline(famed_obj.freqs_radial_chunk[chunk]-famed_obj.best_dnu/2,ls='--',color=famed_obj.cp.text2,zorder=5)
        ax.text(famed_obj.freqs_radial_chunk[chunk]-famed_obj.best_dnu/2,.53,r'$\nu_0-\Delta\nu/2$',rotation='vertical',ha='right',fontsize='x-small',color=famed_obj.cp.text2,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),clip_on=True)

        # nu_max arrow
        ann = ax.annotate('',xy=(famed_obj.numax,.90),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(famed_obj.numax,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.numax_arrow, lw=3, arrowstyle='-|>'))
        ann.arrow_patch.set_clip_box(ax.bbox)
 
    # Mode lines, arrows, and id (n,l) 
    for mode,order,degree,sig in zip(modes,orders,degrees,sigs):
        ax.axvline(mode,ls=':',color=famed_obj.cp.psd_line,zorder=1)
        if degree== 0:
            if chunk is None:
                mask = np.where((freq>=mode-2*sig) & (freq<=mode+2*sig))[0]
                plt.plot(freq[mask],spsd[mask],lw=2,c=famed_obj.cp.psd_spsd0)
                ann = plt.annotate('',xy=(mode,.9),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(mode,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.psd_line, lw=2, arrowstyle='-|>'))
                ann.arrow_patch.set_clip_box(ax.bbox)
        ax.text(mode,.73,'(%i,%i)'%(order,degree),rotation='vertical',ha='right',fontsize='x-small',color=famed_obj.cp.psd_modeid,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),clip_on=True)


def psd_inset_plot(famed_obj,ax=None,chunk=None):
    """
    Plot a small inset of the PSD centered around nuMax

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
    mask =  (famed_obj.freq >= famed_obj.numax-famed_obj.acf_dnu/4.0*3) & (famed_obj.freq <= famed_obj.numax+famed_obj.acf_dnu/4.0*3)
    ax.semilogy(famed_obj.freq[mask],famed_obj.psd[mask],'-',lw=1,c=famed_obj.cp.psd_psd,alpha=.9)
    ax.semilogy(famed_obj.freq[mask],famed_obj.spsd[mask],'-',lw=1,c=famed_obj.cp.inset_spsd)
    ax.set_xlim(famed_obj.numax-famed_obj.acf_dnu/4.0*3,famed_obj.numax+famed_obj.acf_dnu/4.0*3)
    for mode,degree in zip(famed_obj.freqs,famed_obj.degrees):
        if (mode > min(famed_obj.freq[mask])) and (mode < max(famed_obj.freq[mask])):
            ax.text(mode,.8,'%i'%degree,color=famed_obj.cp.inset_id,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes))
    plt.ylim(min(famed_obj.spsd[mask]),max(famed_obj.spsd[mask])*15)
    y_major = matplotlib.ticker.LogLocator(base = 10.0, numticks=10)
    ax.yaxis.set_major_locator(y_major)
    y_minor = matplotlib.ticker.LogLocator(base = 10.0, subs = np.arange(1.0, 10.0) * 0.1, numticks = 10)
    ax.yaxis.set_minor_locator(y_minor)
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    plt.setp(ax.get_yticklabels(), visible=False)


def psd_total_plot(famed_obj,ax=None):
    """
    Plot the total PSD of the oscillating region and the corresponding identified modes from the CHUNK module of FAMED.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    freq_total = np.array([])
    bg_level_total = np.array([])
    psd_total = np.array([])
    spsd_total = np.array([])
    modes_total = np.array([])
    orders_total = np.array([])
    degrees_total = np.array([])
    sigs_total = np.array([])

    for j in range(0,famed_obj.n_chunks-1):
        freq, psd, spsd, bg_level = famed_obj.freq[j], famed_obj.psd[j], famed_obj.spsd[j], famed_obj.bg_level[j]
        modes,orders,degrees,sigs = famed_obj.freqs[j], famed_obj.orders[j], famed_obj.degrees[j], famed_obj.freqs_sig[j]
     
        freq_total = np.append(freq_total,freq)
        psd_total = np.append(psd_total,psd)
        spsd_total = np.append(spsd_total,spsd)
        bg_level_total = np.append(bg_level_total,bg_level)

        if modes is not None:
            modes_total = np.append(modes_total,modes)
            orders_total = np.append(orders_total,orders)
            degrees_total = np.append(degrees_total,degrees)
            sigs_total = np.append(sigs_total,sigs)
        else:
            modes_total = np.append(modes_total,[])
            orders_total = np.append(orders_total,[])
            degrees_total = np.append(degrees_total,[])
            sigs_total = np.append(sigs_total,[])

    freq_total,indices = np.unique(freq_total,return_index=True)
    psd_total = psd_total[indices]
    spsd_total = spsd_total[indices]
    bg_level_total = bg_level_total[indices]

    modes_total,indices = np.unique(modes_total,return_index=True)
    orders_total = orders_total[indices]
    degrees_total = degrees_total[indices]
    sigs_total = sigs_total[indices]
    orders_total = orders_total.astype(int)
    degrees_total = degrees_total.astype(int)

    if ax is None:
        plt.clf()
        ax = plt.axes()
    
    ax.set_ylabel(r'PSD (ppm$^2/\mu$Hz)')
    ax.set_xlabel(r'Frequency ($\mu$Hz)')

    min_freq = max([min(modes_total)-famed_obj.best_dnu/2.0,min(freq_total)])
    max_freq = min([max(modes_total)+famed_obj.best_dnu/2.0,max(freq_total)])

    ax.semilogy(freq_total,psd_total,'-',c=famed_obj.cp.psd_psd)
    ax.semilogy(freq_total,spsd_total,'-',c=famed_obj.cp.psd_spsd,lw=2)
    ax.semilogy(freq_total,bg_level_total,'--',c=famed_obj.cp.psd_bg,lw=2)
    ax.set_xlim(min_freq,max_freq)
    ax.set_ylim(min(bg_level_total)*.85,max(spsd_total)*100)

    
    # nu_max arrow
    ann = ax.annotate('',xy=(famed_obj.numax,.92),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(famed_obj.numax,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.numax_arrow, lw=3, arrowstyle='-|>'))
    ann.arrow_patch.set_clip_box(ax.bbox)

    # Shading for global regions
    for i in range(0,len(famed_obj.freq_left)-1):
        if i%2 == 0:
            ax.axvspan(famed_obj.freq_left[i],famed_obj.freq_right[i],color=famed_obj.cp.psd_chunk3,alpha=1,ec='None')
        else:
            ax.axvspan(famed_obj.freq_left[i],famed_obj.freq_right[i],color=famed_obj.cp.psd_chunk4,alpha=1,ec='None')
    
    #### Fade-away shading of regions for l=0,1,2,3  at back
    colors = ['b','r','g','silver']
    intervals = np.linspace(.1,1,50)#**3
    mode_number = 0
    shift_step = 0.1
    shift_count = 0

    if modes_total is not None:
        for mode,order,degree,sig in zip(modes_total,orders_total,degrees_total,sigs_total):
            for i in range(0,len(intervals)):
                plt.axvspan(mode-intervals[i]*3*sig,mode+intervals[i]*3*sig,facecolor=colors[degree],edgecolor=colors[degree],alpha=.01,zorder=1)

            # Mode lines, arrows, and id (n,l) 
            ax.axvline(mode,ls=':',color=famed_obj.cp.psd_line,zorder=1)
            if mode_number > 0:
                if degrees_total[mode_number] != degrees_total[mode_number-1]:
                    if degrees_total[mode_number] > degrees_total[mode_number-1]:
                        shift_count +=1
                    else:
                        shift_count = 0
                    ax.text(mode,.86-shift_step*shift_count,'(%i,%i)'%(order,degree),rotation='vertical',ha='right',fontsize='x-small',color=famed_obj.cp.psd_modeid,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),clip_on=True)
            else:
                ax.text(mode,.86,'(%i,%i)'%(order,degree),rotation='vertical',ha='right',fontsize='x-small',color=famed_obj.cp.psd_modeid,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),clip_on=True)
            
            mode_number += 1


def psd_fit_plot(famed_obj,chunk,ax=None):
    """
    Plot the PSD of a specified chunk with the high-dimensional fit 
    obtained from the COMPLETE modality overlaid on top of the PSD.
    The mode identification, with radial order and angular degree as obtained 
    from the CHUNK modality is also indicated.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    chunk : float (or int)
        The identifier of the chunk for which the plot is requested. The identifier
        must match one of those available from the execution of the CHUNK modality.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """

    peakbagging_data_dir = famed_obj.cp.diamonds_path/'PeakBagging'/'data'
    freq, psd = np.loadtxt(peakbagging_data_dir/(famed_obj.catalog_id + famed_obj.star_id + '.txt'), unpack=True)
    bg_level = np.loadtxt(famed_obj.star_dir/'backgroundLevel.txt', usecols=(1,)) 
    nyq = np.loadtxt(famed_obj.star_dir/'NyquistFrequency.txt')
    zeta = 2.0*np.sqrt(2.0)/np.pi
    r = (np.sinc(0.5 * freq/nyq))**2

    chunk = int(chunk)
    index = np.where(np.array(famed_obj.chunk_number_complete) == chunk)[0]
    index = int(index)

    mode_freq, mode_amp, mode_fwhm, enn, ell, emm = famed_obj.mode_freq[index], famed_obj.mode_amp[index], famed_obj.mode_fwhm[index], famed_obj.enn[index], famed_obj.ell[index], famed_obj.emm[index]
    freq_left_margin, freq_right_margin = famed_obj.freq_left_margin[index], famed_obj.freq_right_margin[index]
    mode_freq_sig_low, mode_freq_sig_up = famed_obj.mode_freq_sig_low[index], famed_obj.mode_freq_sig_up[index]

    ell = np.array(ell,dtype=int)
    enn = np.array(enn,dtype=int)
 
    mode_sig = np.sqrt(np.square(mode_freq_sig_low) + np.square(mode_freq_sig_up))/np.sqrt(2)

    f_temp_index = np.where((freq <= freq_right_margin) & (freq >= freq_left_margin))[0]
    freq = freq[f_temp_index]
    psd = psd[f_temp_index]
    bg_level = bg_level[f_temp_index]
    pkb_profile = np.zeros(len(freq))

    for i in range(0,len(mode_freq)):
        profile = lorentzian_profile(freq,mode_freq[i],mode_amp[i],mode_fwhm[i])
        pkb_profile += profile

    pkb_profile += bg_level

    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_xlabel(r'Frequency ($\mu$Hz)')
    ax.set_ylabel(r'PSD (ppm$^2/\mu$Hz)')
    ax.semilogy(freq,psd,'-',c=famed_obj.cp.psd_psd)
    ax.semilogy(freq,pkb_profile,'-',c=famed_obj.cp.acf_pos1,lw=2)
    ax.semilogy(freq,bg_level,'--',c=famed_obj.cp.psd_bg,lw=2)
    ax.set_xlim(min(freq),max(freq))
    ax.set_ylim(min(bg_level)*.85,max(pkb_profile)*100)
    
    #### Fade-away shading of regions for l=0,1,2,3  at back
    colors = ['b','r','g','grey']
    intervals = np.linspace(.1,1,50)#**3
    if mode_freq is not None:
        for mode,order,degree,sig in zip(mode_freq,enn,ell,mode_sig):
            for i in range(0,len(intervals)):
                plt.axvspan(mode-intervals[i]*3*sig,mode+intervals[i]*3*sig,facecolor=colors[degree],edgecolor=colors[degree],alpha=.01,zorder=1)
        
    # nu_max arrow
    ann = ax.annotate('',xy=(famed_obj.numax,.90),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(famed_obj.numax,1),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.numax_arrow, lw=3, arrowstyle='-|>'))
    ann.arrow_patch.set_clip_box(ax.bbox)
 
    # Mode lines, arrows, and id (n,l) 
    for mode,order,degree,sig in zip(mode_freq,enn,ell,mode_sig):
        ax.axvline(mode,ls=':',color=famed_obj.cp.psd_line,zorder=1)
        ax.text(mode,.73,'(%i,%i)'%(order,degree),rotation='vertical',ha='right',fontsize='x-small',color=famed_obj.cp.psd_modeid,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),clip_on=True)    

def epsilon_plot(famed_obj,ax=None):
    """
    Plot either the Epsilon-Dnu or Epsilon-Teff relation.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    epsi_variation = (famed_obj.epsilon - famed_obj.epsi_fit)/famed_obj.epsi_fit * 100.0

    if ax is None:
        plt.clf()
        ax = plt.axes()
    if famed_obj.acf_dnu > famed_obj.cp.dnu_threshold:
        ax.set_ylabel(r'$\epsilon$')
        ax.set_xlabel(r'$T_{\mathrm{eff}}$')
        ax.plot(famed_obj.epsi_fit_teff_arr,famed_obj.epsi_fit_epsi_arr,'o',mfc=famed_obj.cp.epsi_dots, mec=famed_obj.cp.epsi_edge,ms=3)
        ax.plot(famed_obj.epsi_fit_teff_arr,famed_obj.epsi_fit_arr,'-',c=famed_obj.cp.epsi_line)
        
        ax.axhline(famed_obj.epsi_fit,ls='--',color=famed_obj.cp.epsi_mark)
        ax.axvline(famed_obj.teff,ls='--',color=famed_obj.cp.epsi_mark)
        ax.plot([famed_obj.teff],[famed_obj.epsi_fit],'s',ms=8,mfc=famed_obj.cp.epsi_mark,mec=famed_obj.cp.epsi_edge)

        ax.axhline(famed_obj.epsilon,ls='--',color=famed_obj.cp.epsi_mark2)
        ax.axvline(famed_obj.teff,ls='--',color=famed_obj.cp.epsi_mark2)
        ax.plot([famed_obj.teff],[famed_obj.epsilon],'o',ms=8,mfc=famed_obj.cp.epsi_mark2,mec=famed_obj.cp.epsi_edge)
        ax.invert_xaxis()
        ax.invert_yaxis()
        ax.text(.605,.8,r'$\epsilon_{\mathrm{int}} = %.3f$'%famed_obj.epsi_fit,transform=ax.transAxes,color=famed_obj.cp.epsi_mark,fontsize='small')
        ax.text(.595,.7,r'$\epsilon_{\mathrm{ech}} = %.3f$'%famed_obj.epsilon,transform=ax.transAxes,color=famed_obj.cp.epsi_mark2,fontsize='small')
        ax.text(.640,.6,r'$(%.2f \,\%%)$'%epsi_variation,transform=ax.transAxes,color=famed_obj.cp.epsi_mark2,fontsize='small')
    else:
        ax.set_xlabel(r'$\epsilon$')
        ax.set_ylabel(r'$\Delta\nu$ ($\mu$Hz)')
        ax.plot(famed_obj.epsi_fit_epsi_arr,famed_obj.epsi_fit_dnu_arr,'-',c=famed_obj.cp.epsi_line)

        ax.axvline(famed_obj.epsi_fit,ls='--',color=famed_obj.cp.epsi_mark)
        ax.axhline(famed_obj.acf_dnu,ls='--',color=famed_obj.cp.epsi_mark)
        ax.plot([famed_obj.epsi_fit],[famed_obj.acf_dnu],'s',ms=8,mfc=famed_obj.cp.epsi_mark,mec=famed_obj.cp.epsi_edge)

        ax.axvline(famed_obj.epsilon,ls='--',color=famed_obj.cp.epsi_mark2)
        ax.axhline(famed_obj.dnu,ls='--',color=famed_obj.cp.epsi_mark2)
        ax.plot([famed_obj.epsilon],[famed_obj.dnu],'o',ms=8,mfc=famed_obj.cp.epsi_mark2,mec=famed_obj.cp.epsi_edge)

        ax.text(.205,.8,r'$\epsilon_{\mathrm{int}} = %.3f$'%famed_obj.epsi_fit,transform=ax.transAxes,color=famed_obj.cp.epsi_mark,fontsize='small')
        ax.text(.2,.7,r'$\epsilon_{\mathrm{ech}} = %.3f$'%famed_obj.epsilon,transform=ax.transAxes,color=famed_obj.cp.epsi_mark2,fontsize='small')
        ax.text(.230,.6,r'$(%.2f \,\%%)$'%epsi_variation,transform=ax.transAxes,color=famed_obj.cp.epsi_mark2,fontsize='small')
        plt.xlim(min(famed_obj.epsi_fit_epsi_arr),max(famed_obj.epsi_fit_epsi_arr))
        plt.ylim(min(famed_obj.epsi_fit_dnu_arr),max(famed_obj.epsi_fit_dnu_arr))


def acf_plot(famed_obj,ax=None,background=False):
    """
    Plot the results of the autocorrelation to find `dnu` in either the BACKGROUND or GLOBAL module of FAMED. 
    
    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    background: bool
        A boolean to specify whether the plot has to be included in the BACKGROUND module plot of the pipeline.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel(r'ACF$^2$')
    ax.set_xlabel(r'$\Delta\nu$ ($\mu$Hz)')

    if background:
        ax.plot(famed_obj.interpolated_dnu_bkg,famed_obj.interpolated_acf_bkg**2,'-',color=famed_obj.cp.acf_line,lw=1)
        ax.plot(famed_obj.interpolated_dnu_bkg,famed_obj.gaussian_fit_dnu_bkg,'-',color=famed_obj.cp.acf_line_fit,lw=2)
        ax.axvline(famed_obj.scaling_dnu,ls=':',color=famed_obj.cp.acf_pos2,zorder=1)
        ax.axvline(famed_obj.acf_dnu_bkg,ls='--',color=famed_obj.cp.acf_pos1,zorder=1)

        ax.errorbar(famed_obj.acf_dnu_bkg,np.max(famed_obj.gaussian_fit_dnu_bkg),xerr=famed_obj.acf_dnu_bkg_sig,ecolor='deepskyblue',marker='o',mfc='deepskyblue',ms=5)
        plt.ylim(0,np.max(famed_obj.interpolated_acf_bkg**2)*1.15)
    else:
        ax.plot(famed_obj.interpolated_dnu,famed_obj.interpolated_acf**2,'-',color=famed_obj.cp.acf_line,zorder=1)
        ax.axvline(famed_obj.scaling_dnu,ls=':',color=famed_obj.cp.acf_pos2,zorder=3)
        ax.axvline(famed_obj.acf_dnu,ls='--',color=famed_obj.cp.acf_pos1,zorder=2)
        plt.ylim(0,max(famed_obj.interpolated_acf**2)*1.15)


def asef_histogram(famed_obj,ax=None,chunk=None):
    """
    Plot the ASEF histogram and associated regions identified as modes.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if chunk is not None:
        par_hist,asef_hist,maxima,ranges = famed_obj.par_hist[chunk],famed_obj.asef_hist[chunk],famed_obj.maxima[chunk],famed_obj.ranges[chunk]
        modes,errs,degrees = famed_obj.freqs[chunk],famed_obj.freqs_sig[chunk],famed_obj.degrees[chunk]
    else:
        par_hist,asef_hist,maxima,ranges = famed_obj.par_hist,famed_obj.asef_hist,famed_obj.maxima,famed_obj.ranges
        modes,errs,degrees = famed_obj.freqs,famed_obj.freqs_sig,famed_obj.degrees
                
    if ax is None:
        plt.clf()
        ax = plt.axes()
    ax.set_ylabel('ASEF (Nested iteration)')
    ax.set_xlabel(r'Frequency ($\mu$Hz)')
    #ax.semilogy([np.min(par_hist),np.max(par_hist)],[,famed_obj.threshold_asef],'--',c='white',lw=2)

    # Plot histogram.

    patches = ax.bar(par_hist,asef_hist,width=np.diff(par_hist)[0],color=famed_obj.cp.asef_bar,zorder=1)
    upper_edge = plt.step(par_hist,asef_hist,color=famed_obj.cp.asef_edge,where='mid',zorder=4,lw=2)
    step_interp = interp1d(par_hist,asef_hist,'nearest')
    step_x = np.linspace(min(par_hist),max(par_hist),5000)
    step_y = step_interp(step_x)
    cm = plt.cm.get_cmap('RdYlBu')
    cm_min = min(maxima)
    cm_range = max(maxima)-cm_min
    for maximum, range_maximum in zip(maxima,ranges.T):
        lower,upper = range_maximum
        plt.axvline(maximum,ls=':',color=famed_obj.cp.asef_line,zorder=1)
        plt.fill_between(step_x,step_y,where=(step_x>lower) & (step_x<upper),color=cm((maximum-cm_min)/cm_range),zorder=2)

    patches = ax.bar(par_hist,asef_hist,width=np.diff(par_hist)[0],fill=False,edgecolor=famed_obj.cp.asef_sep,zorder=3)

    y1,y2=plt.ylim()
    plt.ylim(y1,y2*1.2)
    

    # Errorbars and modes.

    for mode,err,degree in zip(modes,errs,degrees):
        plt.errorbar(mode,.86,xerr=err,capthick=2,capsize=7,marker='o',ms=5,mfc=famed_obj.cp.asef_mark,mec=famed_obj.cp.asef_mec,ecolor=famed_obj.cp.asef_err,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes))
        plt.text(mode,.92,'%i'%degree,fontweight='heavy',size='small',color=famed_obj.cp.asef_degree,transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),zorder=4,clip_on=True)

    if chunk is not None:
        for mode in famed_obj.freqs_global[chunk]:
            plt.axvline(mode,ls='dashed',color=famed_obj.cp.vline1)

        update_freq_radial_global = famed_obj.freqs_radial_global[chunk]
        if update_freq_radial_global is not None:
            plt.axvline(update_freq_radial_global,ls='dashed',color=famed_obj.cp.vline2)
        
        # Bracket showing location of octupole modes

        octu,octu_lower,octu_upper = famed_obj.octupole_freq_asymp[chunk],famed_obj.octupole_freq_lower[chunk],famed_obj.octupole_freq_upper[chunk]
        plt.axvline(octu_lower,.5,.55,zorder=5,color=famed_obj.cp.text4,lw=2)
        plt.axvline(octu_upper,.5,.55,zorder=5,color=famed_obj.cp.text4,lw=2)
        plt.plot([octu_lower,octu_upper],[.55,.55],transform=transforms.blended_transform_factory(ax.transData,ax.transAxes),zorder=5,color=famed_obj.cp.text4,lw=2)
        ann=plt.annotate('',xy=(octu,.58),xycoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),xytext=(octu,.68),textcoords=transforms.blended_transform_factory(ax.transData,ax.transAxes),arrowprops=dict(color=famed_obj.cp.text4, lw=1, arrowstyle='-|>'),clip_on=True)
        
    plt.axhline(y=famed_obj.threshold_asef*np.max(asef_hist), color='white', linestyle='--')
  

def text_panel_bkg(famed_obj,ax=None):
    """
    Print a text summary of BACKGROUND results as text over and empty axes.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
  
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['bottom'].set_visible(False)

    # Logo
    logo=Image.open(famed_obj.cp.famed_path/famed_obj.cp.logo_filename)
    ax.imshow(logo,extent=[0.78,.98,0,.45],aspect='auto')
    ax.set_xlim(0,1)
    ax.set_ylim(0,1)

    dnu_deviance = (famed_obj.acf_dnu_bkg-famed_obj.scaling_dnu)/famed_obj.scaling_dnu * 100.
    # Text 1
    ax.text(-0.07,-0.05,r'$\mathbf{%s %s}$''\n Data folder: %s\n Run: %s\n Best model: %s\n Modality: %s'%(famed_obj.catalog_id,famed_obj.star_id,famed_obj.cp.lc_subdir,famed_obj.bkg_fit_subdir,famed_obj.bkg_model_name,famed_obj.modality),fontsize='small',color=famed_obj.cp.text1)

    # Text 2
    if famed_obj.flag_input_numax_guess:
        ax.text(0.15,-0.05,r' $\nu_{\mathrm{max, IG}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, 2DACF}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, CoV}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, guess}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max,fit}}$ = %.2f $\pm$ %.2f $\mu$Hz'%(famed_obj.numax_scaling,famed_obj.numax_2DACF,famed_obj.numax_CoV,famed_obj.numax_guess,famed_obj.numax,famed_obj.numax_sig),fontsize='small',color=famed_obj.cp.text2)
    elif famed_obj.flag_input_numax_fit:
        ax.text(0.15,-0.05,r' $\nu_{\mathrm{max, SR}}$ = Not computed''\n'r' $\nu_{\mathrm{max, 2DACF}}$ = Not computed''\n'r' $\nu_{\mathrm{max, CoV}}$ = Not computed''\n'r' $\nu_{\mathrm{max, guess}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max,fit}}$ = %.2f $\pm$ %.2f $\mu$Hz'%(famed_obj.numax_guess,famed_obj.numax,famed_obj.numax_sig),fontsize='small',color=famed_obj.cp.text2)
    else:
        ax.text(0.15,-0.05,r' $\nu_{\mathrm{max, SR}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, 2DACF}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, CoV}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max, guess}}$ = %.2f $\mu$Hz''\n'r' $\nu_{\mathrm{max,fit}}$ = %.2f $\pm$ %.2f $\mu$Hz'%(famed_obj.numax_scaling,famed_obj.numax_2DACF,famed_obj.numax_CoV,famed_obj.numax_guess,famed_obj.numax,famed_obj.numax_sig),fontsize='small',color=famed_obj.cp.text2)

    # Text 3
    ax.text(0.37,0.05,r' $\Delta\nu_\mathrm{SR}$ = %.2f $\mu$Hz''\n'r' $\Delta\nu_\mathrm{ACF^2}$ = %.2f $\pm$ %.2f $\mu$Hz''\n'r' $\Delta\nu_\mathrm{deviance}$ = %.2f \%%''\n'r' $A_\mathrm{max}$ = %.2f $\pm$ %.2f ppm'%(famed_obj.scaling_dnu,famed_obj.acf_dnu_bkg,famed_obj.acf_dnu_bkg_sig,dnu_deviance,famed_obj.amax,famed_obj.amax_sig),fontsize='small',color='orange')

    # Text 4
    ax.text(0.59,-0.05,r' p$_{\mathrm{detection}}$ = %.2f \%%''\n'r' Gran. visible = %s''\n'r' Meso-gran. visible = %s''\n'r' $N_\mathrm{chunks}$ = %i,\, SNR$_\mathrm{osc}$ = %.2f''\n'r'Avg. PSD used = %s'%(100*famed_obj.envelope_detection_probability,famed_obj.flag_gran_detected,famed_obj.flag_meso_detected,famed_obj.n_lc_chunks,famed_obj.snr_oscillations,famed_obj.flag_averaged_psd),fontsize='small',color=famed_obj.cp.text4)
    

def text_panel(famed_obj,ax=None,chunk=None):
    """
    Print a text summary of either GLOBAL or CHUNK module results as text over and empty axes.

    Parameters
    ----------
    famed_obj : FamedStar object
        A FamedStar class object that has been processed through the GLOBAL 
        module of FAMED.
    ax : matplotlib.pyplot.axes object, default: None
        Axes to plot this figure to. If None, the current axes are cleared and
        the plot is created on the full figure.
    chunk : bool
        A boolean to specify whether the displayed text is that of a CHUNK or a GLOBAL module of the pipeline
    """
    if ax is None:
        plt.clf()
        ax = plt.axes()
  
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['bottom'].set_visible(False)

    # Logo
    logo=Image.open(famed_obj.cp.famed_path/famed_obj.cp.logo_filename)
    ax.imshow(logo,extent=[0.78,.98,0,.45],aspect='auto')
    ax.set_xlim(0,1)
    ax.set_ylim(0,1)

    if chunk is None:
        # Text 1
        ax.text(0.0,.05,r'$\mathbf{%s %s}$''\n Folder:%s\n Run:%s\n Modality:%s'%(famed_obj.catalog_id,famed_obj.star_id,famed_obj.cp.isla_subdir,famed_obj.cp.global_subdir,famed_obj.modality),fontsize='small',color=famed_obj.cp.text1)

        # Text 2 global
        if famed_obj.bad_epsi:
            ax.text(0.25,.05,r' $\epsilon_{\mathrm{ech}}$ = %.3f'%(famed_obj.epsilon),fontsize='small',color='orange')
            ax.text(0.14,.05,r' $\nu_{\mathrm{max}}$ = %.3f $\mu$Hz''\n'r' $\Delta\nu_{\mathrm{fit}}$ = %.3f $\mu$Hz \, $\alpha$ = %.3f''\n'r' $\Delta\nu_{\mathrm{ACF}}$ = %.3f $\mu$Hz''\n'r' SNR = %.1f'%(famed_obj.numax,famed_obj.dnu,famed_obj.alpha,famed_obj.acf_dnu,famed_obj.snr),fontsize='small',color=famed_obj.cp.text2)
        else:
            ax.text(0.25,.05,r' $\epsilon_{\mathrm{ech}}$ = %.3f'%(famed_obj.epsilon),fontsize='small',color=famed_obj.cp.text2)
            ax.text(0.14,.05,r' $\nu_{\mathrm{max}}$ = %.3f $\mu$Hz''\n'r' $\Delta\nu_{\mathrm{fit}}$ = %.3f $\mu$Hz \, $\alpha$ = %.3f''\n'r' $\Delta\nu_{\mathrm{ACF}}$ = %.3f $\mu$Hz''\n'r' SNR = %.1f'%(famed_obj.numax,famed_obj.dnu,famed_obj.alpha,famed_obj.acf_dnu,famed_obj.snr),fontsize='small',color=famed_obj.cp.text2)

        # Text 3 global
        if famed_obj.input_radial:
            ax.text(0.38,.05,'\n''\n'r' Ref. Radial = %.2f $\mu$Hz''\n'%(famed_obj.ref_radial),fontsize='small',color='orange')
            ax.text(0.38,.05,r' $\Gamma_{\mathrm{fit}}$ = %.3f $\mu$Hz''\n'r' $\Gamma_{\nu\mathrm{max}}$ = %.3f $\mu$Hz''\n''\n'r' $T_{\mathrm{eff}}$ = %i K\,\,\, ES$_{\mathrm{\epsilon}}$ = %s'%(famed_obj.linewidth_numax,famed_obj.linewidth_numax,famed_obj.teff,famed_obj.evolutionary_stage_label),fontsize='small',color=famed_obj.cp.text3)
        else:
            ax.text(0.38,.05,r' $\Gamma_{\mathrm{fit}}$ = %.3f $\mu$Hz''\n'r' $\Gamma_{\nu\mathrm{max}}$ = %.3f $\mu$Hz''\n'r' Ref. Radial = %.2f $\mu$Hz''\n'r' $T_{\mathrm{eff}}$ = %i K\,\,\, ES$_{\mathrm{\epsilon}}$ = %s'%(famed_obj.linewidth_numax,famed_obj.linewidth_numax,famed_obj.ref_radial,famed_obj.teff,famed_obj.evolutionary_stage_label),fontsize='small',color=famed_obj.cp.text3)

        # Text 4
        ax.text(0.61,.05,r' ASEF$_{\mathrm{threshold}}$ = %.2f \%%''\n'r' ASEF$_{\mathrm{bins}}$ = %i''\n'r' $\Delta\nu_{\mathrm{tolerance}}$ = %.2f \%%''\n'r' N$_{\mathrm{freq}}$ = %i \,\,\,  N$_{\mathrm{orders}}$ = %i'%(100*famed_obj.cp.threshold_asef_global,famed_obj.asef_bins,100*famed_obj.dnu_tol,famed_obj.n_freq,famed_obj.n_chunks),fontsize='small',color=famed_obj.cp.text4)
    
    else:
        # Text 1
        ax.text(0.0,.05,r'$\mathbf{%s %s}$''\n Folder:%s\n Run:%s\n Modality:%s'%(famed_obj.catalog_id,famed_obj.star_id,famed_obj.cp.isla_subdir,famed_obj.chunk_number[chunk],famed_obj.modality),fontsize='small',color=famed_obj.cp.text1)

        # Text 2 chunk
        ax.text(0.14,.05,r' $\nu_{\mathrm{max}}$ = %.3f $\mu$Hz''\n'r' $\Delta\nu_{\mathrm{fit}}$ = %.3f $\mu$Hz''\n'r' $\epsilon$ = %.2f\, $\delta\nu_{02}$ = %.2f $\mu$Hz''\n'r' SNR = %.1f\, $\Delta P_1 = %.1f s$'%(famed_obj.numax,famed_obj.best_dnu,famed_obj.local_epsi[chunk],famed_obj.local_d02[chunk],famed_obj.snr[chunk],famed_obj.local_dp[chunk]),fontsize='small',color=famed_obj.cp.text2)

        # Text 3 chunk
        if famed_obj.n_radial_chunk[chunk] == 1:
            ax.text(0.34,.05,r' $\Gamma_{\mathrm{fit}}$ = %.3f $\mu$Hz''\n'r' $\Gamma_{radial}$ = %.3f $\mu$Hz''\n'r' H$_{\mathrm{max,prior}}$ = %.1e ppm$^2/\mu$Hz''\n'r'  $\alpha$ = %.3f\, $T_{\mathrm{eff}}$ = %i K\,\,\, ES$_{\mathrm{\epsilon}}$ = %s'%(famed_obj.fit_linewidth[chunk],famed_obj.fwhm_radial_fit[chunk],famed_obj.upper_height[chunk],famed_obj.best_alpha,famed_obj.teff,famed_obj.evolutionary_stage_label),fontsize='small',color=famed_obj.cp.text3)
        else:
            ax.text(0.34,.05,r' $\Gamma_{\mathrm{fit}}$ = %.3f $\mu$Hz''\n'r' $\Gamma_{radial}$ = %.3f $\mu$Hz''\n'r' H$_{\mathrm{max,prior}}$ = %.1e ppm$^2/\mu$Hz''\n'r'  $\alpha$ = %.3f\, $T_{\mathrm{eff}}$ = %i K\,\,\, ES$_{\mathrm{\epsilon}}$ = %s'%(famed_obj.fit_linewidth[chunk],famed_obj.avg_fwhm[chunk],famed_obj.upper_height[chunk],famed_obj.best_alpha,famed_obj.teff,famed_obj.evolutionary_stage_label),fontsize='small',color=famed_obj.cp.text3)
            
        # Text 4
        ax.text(0.62,.05,r' ASEF$_{\mathrm{threshold}}$ = %.2f \%%''\n'r' ASEF$_{\mathrm{bins}}$ = %i''\n'r' N$_{\mathrm{freq}}$ = %i \,\,\,  N$_{\mathrm{orders}}$ = %i'%(100*famed_obj.threshold_asef,famed_obj.asef_bins[chunk],famed_obj.n_freqs[chunk],famed_obj.n_chunks),fontsize='small',color=famed_obj.cp.text4)