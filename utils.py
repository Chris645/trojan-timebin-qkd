import numpy as np
from scipy.signal import savgol_filter

def get_correlation_parameters(TRoundtrip, NDim):
    """
    Compute number of modulations influencing and skipped by a probe.

    Parameters:
        TRoundtrip (int): The round-trip delay in units of qudit modulations.
        NDim (int): Dimensionality of the modulation protocol.

    Returns:
        tuple: (NQuditInfluence, NQuditSkip)
    """
    
    #Confirming Input Correctness
    if TRoundtrip <= 0:
        raise ValueError("Error in get_correlation_parameters : non-valid TRoundtrip, must be bigger than 0")
        
    #Number of NDim-bits that influence the pattern 
    if TRoundtrip <= NDim:
        NQuditInfluence = 2
    else:
        if TRoundtrip%NDim == 0:
            NQuditInfluence = 2
        else:
            NQuditInfluence = 3
            
    #Number of NDim-bits after each NDim-bit which do not influence its pattern
    NQuditSkip = int((TRoundtrip-NDim)//(NDim)) 
    
    # For TRoundtrip = [0,NDim[ the above formula outputs a negative skip value, which must be corrected
    if NQuditSkip < 0:
        NQuditSkip = 0 
    
    return NQuditInfluence, NQuditSkip

#=============================================================
#=============================================================


def find_baseline(pattern, percentile = 10, single = True):
    """
    Estimate the signal baseline using a percentile filter.

    Parameters:
        - pattern (ndarray or dict): The input signal(s).
        - percentile (float): Percentile used to identify baseline.
        - single (bool): If True, assumes `pattern` is a single signal (1D array).

    Returns:
        float: Estimated baseline value.
    """
    
    if isinstance(pattern, dict):
        return max(np.percentile(v, percentile) for v in pattern.values())

    if isinstance(pattern, np.ndarray) and single:
        return np.percentile(pattern, percentile)

    if isinstance(pattern, np.ndarray) and not single:
        return max(np.percentile(row, percentile) for row in pattern)

    raise TypeError("Unsupported input type for `pattern`.")

#=============================================================
#=============================================================
