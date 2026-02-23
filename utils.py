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

def filter_signal(signal, window_length=11, polyorder=3):
    """
    Filter a signal using Savitzky–Golay filter.
    
    Parameters:
    - signal: 1D array-like, input signal
    - window_length: int, must be odd, typical ~9–13 if pulses ~30–40 samples wide
    - polyorder: int < window_length
    
    Returns:
    - filtered_signal: array, same length as input
    """
    
    # Input checks
    if window_length % 2 == 0:
        raise ValueError("window_length must be odd.")
    if window_length > len(signal):
        raise ValueError("window_length cannot be larger than signal length.")
    if polyorder >= window_length:
        raise ValueError("polyorder must be less than window_length.")
    
    # Apply filter
    filtered_signal = savgol_filter(signal, window_length, polyorder)
    
    return filtered_signal


#=============================================================
#=============================================================

def predict_varying_initial_time_stamp(PD, signal, string, initial_sample, final_sample, samplesqudit, quditsperseq, 
                                       allowerrorcorrection, correctiondegree, forceprediction, allowmistakes, FilterSignal = False):
    
        """
        Find the ideal time instance to predict the qudit sequence corresponding to an optical signal 
        
        Parameters:
            -PD: prediction class object
            -signal: 1D array-like, input optical signal
            -initial_sample: initial array sample where it tries to predict
            -final_sample: final array sample where it tries to predict
            -samplesqudit: number of array samples per qudit
            -allowerrrorcorrection: boolean, for the prediction algorithm. activates the error correction mode of the algorithm
            -correctiondegree: int, for the prediction algorithm. only valid if allowerrrorcorrection is true
            -forceprediction: boolean, for the prediction algorithm. activates the forcing of predictions in the algorithm
            -allowmistakes: boolean, for the prediction algorithm. activates the algorithm setting that allows it to make mistakes
            -FilerSignal: boolean, activates the filtering of signal with a Savitzky–Golay filter.
        """
    
        print("FilterSignal = ",FilterSignal)
    
        j = initial_sample
        FoundStart = False
        Start = initial_sample
        CorrectComplexPredictions = 0
        
        while j <= final_sample and not FoundStart:
            signal_excision = signal[j:j+quditsperseq*samplesqudit]
            
            if FilterSignal:
                signal_excision = filter_signal(signal_excision)
            
            CorrectComplexPredictions, ResultingOptions, KeyAccuracy = PD.predict(signal_excision, string, quditsperseq,
                                                                           allowerrorcorrection, correctiondegree, forceprediction, 
                                                                           allowmistakes)
            
            if CorrectComplexPredictions == None:
                j+=1
            else:
                FoundStart = True
                Start = j
                
        if FoundStart:
            return CorrectComplexPredictions, KeyAccuracy, Start
        else:
            return None, None, None


