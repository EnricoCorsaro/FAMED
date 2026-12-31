from .configuring_parameters import ConfiguringParameters
from .star_object import *
from .background_object import *
from .global_object import *
from .chunk_object import *
from .complete_object import *
from .utils import *
from matplotlib.backends.backend_pdf import PdfPages
from colorama import init as colorama_init
from colorama import Fore
from colorama import Style

__all__ = ['BACKGROUND','GLOBAL','CHUNK','ECHELLE','COMPLETE']
def BACKGROUND(catalog_id, star_id, teff=None, logg=None, numax_guess=None, numax_fit=None, force=True, clean=True):
    """
    Helper function to run all steps, including plotting, of BACKGROUND modality.

    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    teff : float
        Effective temperature of the star in Kelvin.
    numax_guess: float
        An estimate of nuMax to be used as a guideline to identify the region of the power excess.
        If provided, the estimation of the numax guess will take this value into account.
    numax_fit: float
        The value of nuMax to be used for the fitting. If provided, the estimation of the numax guess
        will not be executed
    force : bool
        Flag to force the computation of the priors and background fits.
    """
    famed_obj = Background(catalog_id,star_id)

    if numax_fit == None:
        famed_obj.make_guess(teff,logg,numax_guess,force=force)

    famed_obj.make_sampling(numax=numax_fit, force=force, clean=clean)
    famed_obj.make_background_plots()

    return famed_obj

def GLOBAL(catalog_id, star_id, teff, background_run_number=None, force=True, fit=True):
    """
    Helper function to run all steps, including plotting, of GLOBAL modality.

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
    force : bool
        Flag to force the computation of the sliding pattern fit.
    fit: bool
        Flag to force execution of the multi-modal sampling done by DIAMONDS.
    """
    famed_obj = Global(catalog_id,star_id,teff,background_run_number)

    famed_obj.make_islands(force=force,fit=fit)
    famed_obj.find_islands(force=force)
    famed_obj.make_global_plots()
    return famed_obj

def CHUNK(catalog_id, star_id, chunk_id=-1, background_run_number=None, force=True, fit=True):
    """
    Helper function to run all steps, including plotting, of CHUNK modality.

    Parameters
    ----------
    catalog_id : str
        Catalogue ID of the star (e.g. 'KIC' for Kepler).
    star_id : str
        ID of the star as a string (e.g. '0012008916' or '7037405').
    chunk_id : int
        The Chunk identifier number to analyze. If all the chunks must be processed, 
        leave this input set to default -1.
    background_run_number : str or int
        Number of the background subfolder that contains the results of
        the background fit.
    force : bool
        Flag to force the computation of the peak tests.
    fit: bool
        Flag to force execution of the multi-modal sampling done by DIAMONDS.
    """
    famed_obj = Chunk(catalog_id,star_id,background_run_number=background_run_number)
    result = famed_obj.make_islands(chunk_id,fit=fit)

    if result:
        if chunk_id != -1:
            print(f'\n\n Now analyzing only CHUNK {Fore.LIGHTGREEN_EX}',chunk_id,f'{Style.RESET_ALL}\n\n')
            result = famed_obj.find_islands(chunk_id,force=force)
            if result:
                famed_obj.make_chunk_plots(chunk_id)
            else:
                print(f'CHUNK {Fore.LIGHTRED_EX}{chunk}{Style.RESET_ALL} did not run.')
        else:
            snr,chunks=result
            chunks = chunks[np.argsort(snr)]
            snr = snr[np.argsort(snr)]
            print(' Sorted chunks:\n #, SNR')
            
            for i in range(0,len(snr))[::-1]:
                print(f' {Fore.LIGHTGREEN_EX}{chunks[i]}{Style.RESET_ALL}, {Fore.LIGHTRED_EX}{snr[i]}{Style.RESET_ALL}')
            
            pdf = PdfPages(famed_obj.star_dir/famed_obj.cp.figs_subdir/(famed_obj.catalog_id+famed_obj.star_id+'_'+famed_obj.cp.isla_subdir+'_all_CHUNK.pdf'))
            
            for chunk in chunks[::-1]:
                print(f'\n\n Now analyzing CHUNK {Fore.LIGHTGREEN_EX}{chunk}{Style.RESET_ALL}\n')

                result = famed_obj.find_islands(chunk,force=force)
                if result:
                    famed_obj.make_chunk_plots(chunk)
                    pdf.savefig()
                else:
                    print(f'CHUNK {Fore.LIGHTRED_EX}{chunk}{Style.RESET_ALL} did not run.')
            pdf.close()
    
    if famed_obj.cp.plot_total_solution and chunk_id == -1:
        famed_obj.make_chunk_plots()

    return famed_obj

def ECHELLE():
    print('This function is not yet implemented')

def COMPLETE(catalog_id, star_id, chunk_id=-1, background_run_number=None, prior=True,fit=True):

    famed_obj = Complete(catalog_id,star_id,background_run_number=background_run_number)
    
    chunk_id = int(chunk_id)
    n_chunks, chunk_number_complete = famed_obj.make_complete(chunk_id,prior=prior,fit=fit)

    if (chunk_id < 0):
        for i in range(0,n_chunks):
            actual_chunk_index = chunk_number_complete[i]
            actual_chunk_index = int(actual_chunk_index)
            result = famed_obj.prepare_results(actual_chunk_index)
            famed_obj.make_complete_plots(actual_chunk_index)
    else:
        result = famed_obj.prepare_results(chunk_id)
        famed_obj.make_complete_plots(chunk_id)

    famed_obj.concatenate_results()
    
    return famed_obj



