import numpy as np
from scipy.signal import savgol_filter


def get_correlation_parameters(TRoundtrip, NDim):
    """
    Compute number of modulations influencing and skipped by a probe.
    """
    if TRoundtrip <= 0:
        raise ValueError(
            "Error in get_correlation_parameters: TRoundtrip must be > 0"
        )
    if TRoundtrip <= NDim:
        NQuditInfluence = 2

    else:
        if TRoundtrip % NDim == 0:
            NQuditInfluence = 2
        else:
            NQuditInfluence = 3

    NQuditSkip = int((TRoundtrip - NDim) // NDim)

    if NQuditSkip < 0:
        NQuditSkip = 0

    return NQuditInfluence, NQuditSkip

def find_baseline(pattern, percentile=10, single=True):
    if isinstance(pattern, dict):
        return max(np.percentile(v, percentile) for v in pattern.values())

    if isinstance(pattern, np.ndarray) and single:
        return np.percentile(pattern, percentile)

    if isinstance(pattern, np.ndarray) and not single:
        return max(np.percentile(row, percentile) for row in pattern)

    raise TypeError("Unsupported input type for `pattern`.")

def ER_bckr_type2(INJECTED_POWER, TOTAL_LOSS, NOISE_FLOOR, SNR, CONVERSION_GAIN):
    """
    Computes the ER at which type 2 backreflections are no longer detectable by Eve
    """
    LowER = True
    FinalER = None

    er = 0 # dB. 
    print("Total loss in the system = ", TOTAL_LOSS, "dB")
    print("INJECTED_POWER*10**(-(TOTAL_LOSS)/10)* CONVERSION_GAIN",INJECTED_POWER*10**(-(TOTAL_LOSS)/10)* CONVERSION_GAIN)
    print("NOISE_FLOOR * SNR",NOISE_FLOOR * SNR)

    while LowER:
        PEAK_BCKR_TYPE2 = (INJECTED_POWER*10**(-(TOTAL_LOSS + er)/10))* CONVERSION_GAIN
        if PEAK_BCKR_TYPE2 < NOISE_FLOOR * SNR:
            LowER = False
            FinalER = er
        else:
            er += 1
    return FinalER
    

