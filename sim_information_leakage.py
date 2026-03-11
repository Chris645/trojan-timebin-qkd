# =============================================================================
# Simulates the information leakage for the input experimental parameters and 
# saves the results in a pkl file. Please define the normalized round-trip delay,
# the dimension of the qubits (2 or 4) and the key sizes below
# =============================================================================

from config import VPI_IM, VPP_IM, PHI_IM, VBIAS_IM, IL_IM, LASER_POWER, LOSS_AT_INSERTION, REFLECTION_LOSS, OTHER_LOSS, NOISE_FLOOR, SNR, CONVERSION_GAIN
import numpy as np
from sim import sim
from prediction import prediction
from utils import get_correlation_parameters, find_baseline, ER_bckr_type2
import itertools as it
from multiprocessing import Pool, cpu_count
from tqdm import tqdm
import pickle


def simulate_and_predict(args):
    (raw_sequence, added_sequence, TRoundtrip, VPI_IM, VPP_IM, VBIAS_IM, ER, PeriodQudit, 
     IL_IM, PHI_IM, DISCRETIZATION, LASER_POWER, NDim, KeySize, SamplesQudit, PD) = args

    sequence = raw_sequence + list(added_sequence)
    QuditsInSeq = len(sequence)

    bit_string, bits_dictionary = sim(
        QuditsInSeq,
        TRoundtrip,
        VPI_IM,
        VPP_IM,
        VBIAS_IM,
        ER,
        PeriodQudit * 1e9,
        IL_IM,
        PHI_IM,
        DISCRETIZATION,
        LASER_POWER,
        input_bitstr=sequence,
        NDim=NDim
    )

    OpticalSignal = np.empty(int((PeriodQudit * 1e9 * KeySize) / DISCRETIZATION))

    for bits in range(KeySize):
        OpticalSignal[
            bits * SamplesQudit:(bits + 1) * SamplesQudit
        ] = np.array(bits_dictionary[bits].get_power())

    CorrectComplexPredictions, _, _ = PD.predict(
        OpticalSignal, raw_sequence, KeySize,
        AllowErrorCorrection=False, CorrectionDegree=1,
        ForcePrediction=False, AllowMistakes=False
    )

    if CorrectComplexPredictions is None:
        raise ValueError("Could not find key")

    return CorrectComplexPredictions


def expected_value_for_key_size(
    NDim, TRoundtrip, SamplesQudit, VPI_IM, VPP_IM, VBIAS_IM, PeriodQudit,
    IL_IM, PHI_IM, DISCRETIZATION, LASER_POWER, HighExtinctionRatio,
    Initial_Key_Size, Final_Key_Size
):

    # =============================================================================
    # ============================ MEMORY ALLOCATION =============================
    # =============================================================================
    NQuditInfluence, NQuditSkip = get_correlation_parameters(TRoundtrip, NDim)

    pattern = {}
    SimulatedOpticalPulses = np.empty([NDim ** NQuditInfluence, SamplesQudit])

    PossibleQuditValues = [i for i in range(0, NDim)]
    print("PossibleQuditValues = ", PossibleQuditValues)

    seqs = list(it.product(PossibleQuditValues, repeat=NQuditInfluence))
    Nseqs = len(seqs)

    TOTAL_LOSS = LOSS_AT_INSERTION*2 + REFLECTION_LOSS + OTHER_LOSS + 2*IL_IM
    ER_HighER = ER_bckr_type2(LASER_POWER, TOTAL_LOSS, NOISE_FLOOR, SNR, CONVERSION_GAIN)

    print("ER separation line for type-2 backreflections = ", ER_HighER, "dB")

    if HighExtinctionRatio:
        ER = ER_HighER + 1 #increase 1dB to be comfortably above the separation line
    else:
        ER = ER_HighER - 1 #decrease 1dB to be comfortably below the separation line

    
    # =============================================================================
    # ============================== SIMULATION ==================================
    # =============================================================================
    for j in range(Nseqs):
        seqlist = list(seqs[j])
        for h in range(NQuditSkip):
            seqlist.insert(h + 1, 0)

        QuditsInSeq = NQuditInfluence + NQuditSkip

        bit_string, bit_dictionary = sim(
            QuditsInSeq,
            TRoundtrip,
            VPI_IM,
            VPP_IM,
            VBIAS_IM,
            ER,
            PeriodQudit * 1e9,
            IL_IM,
            PHI_IM,
            DISCRETIZATION,
            LASER_POWER,
            input_bitstr=seqlist,
            NDim=NDim
        )

        if bit_string != seqlist:
            raise ValueError("Simulation Error - Input bit string differs from output bit string")

        pattern[seqs[j]] = np.array(bit_dictionary[0].get_power())

    if len(pattern.values()) != NDim ** NQuditInfluence:
        print("Retrieving wrong pattern for ER ", ER)
    else:
        SimulatedOpticalPulses[:] = np.array(list(pattern.values()))

    ResolutionThreshold = NOISE_FLOOR * SNR 

    PD = prediction(
        NDim,
        SimulatedOpticalPulses,
        ResolutionThreshold,
        seqs,
        NQuditInfluence,
        NQuditSkip,
        SamplesQudit
    )

    print("-> Number of distinguishible optical patterns = ", len(PD.get_same_pattern_dictionary()))

    # =============================================================================
    # ================== PREDICTING SIMULATED OPTICAL SIGNALS ====================
    # =============================================================================

    AveragePredictions = {}

    for i in range(Initial_Key_Size, Final_Key_Size):
        KeySize = i
        PossibleSequences = list(it.product(PossibleQuditValues, repeat=KeySize))

        N_AddedSequences = NQuditInfluence - 1 + NQuditSkip
        all_added_sequences = list(it.product(PossibleQuditValues, repeat=N_AddedSequences))

        TotalPrediction_KeySize = len(PossibleSequences) * len(all_added_sequences)

        print(f"Key size {KeySize} - predicting {TotalPrediction_KeySize} optical pulses.")
        args_list = []

        for combination in PossibleSequences:
            for added_sequence in all_added_sequences:

                args_list.append((
                    list(combination), added_sequence,
                    TRoundtrip, VPI_IM, VPP_IM, VBIAS_IM, ER, PeriodQudit,
                    IL_IM, PHI_IM, DISCRETIZATION, LASER_POWER,
                    NDim, KeySize, SamplesQudit, PD
                ))

        with Pool(cpu_count()) as pool:
            results = list(tqdm(pool.imap_unordered(simulate_and_predict, args_list), total=len(args_list)))

        Predictions_KeySize = sum(results)

        AveragePredictions[KeySize] = Predictions_KeySize / (TotalPrediction_KeySize * KeySize)

        print("Average Prediction Probability = ", AveragePredictions[KeySize])

    return AveragePredictions


# -----------------------------------------------------------------------------
# Main script entry point
# -----------------------------------------------------------------------------

if __name__ == "__main__":
    NDim = 4 # Dimension of the qubits (2 or 4)

    TRoundtrip_i = 8.5
    TRoundtrip_f = 9

    DISCRETIZATION = 1
    PeriodQudit = 28e-9
    SamplesQudit = int(PeriodQudit * 1e9 / DISCRETIZATION)

    Initial_Key_Size = 1
    Final_Key_Size = 8 #exclusive

    HighExtinctionRatio = True  # Analyse the results for when type-2 backreflections are/aren't detectable

    if HighExtinctionRatio:
        name_file = "AveragePredictions_HighER_nu="
    else:
        name_file = "AveragePredictions_LowER_nu=" 

    t = TRoundtrip_i

    while t < TRoundtrip_f:

        print("Calculating average prediction values for nu = ", t)

        AveragePredictions = expected_value_for_key_size(
            NDim,
            t,
            SamplesQudit,
            VPI_IM,
            VPP_IM,
            VBIAS_IM,
            PeriodQudit,
            IL_IM,
            PHI_IM,
            DISCRETIZATION,
            LASER_POWER,
            HighExtinctionRatio,
            Initial_Key_Size,
            Final_Key_Size
        )

        print("\nDone! Average predictions per key size:")
        print(AveragePredictions)

        with open(name_file + str(t) + "NDim" + str(NDim) + ".pkl", "wb") as f:
            pickle.dump(AveragePredictions, f)

        print("Saved AveragePredictions to " + name_file + str(t) + "NDim" + str(NDim) + ".pkl")

        t += 0.5

            
              
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    







