from config import FSAMP, VPI_IM, VPP_IM, PHI_IM, VBIAS_IM, IL_IM, DISCRETIZATION, LASER_POWER, CONVERSION_GAIN, VERTICAL_RESOLUTION, INTERNAL_NOISE_STD, IL_CIRC
import numpy as np
from sim import sim
from prediction import prediction
from dataanalysis_characterizingIM import ER_Dictionary, NoiseFloor_Dictionary
from utils import get_correlation_parameters, find_baseline
import itertools as it


def expected_value_for_key_size(NDim, TRoundtrip, SamplesQudit, VPI_IM, VPP_IM, VBIAS_IM, PeriodQudit,
                                IL_IM,PHI_IM,DISCRETIZATION, LASER_POWER, SinglePassDiscernibility, Initial_Key_Size,
                                Final_Key_Size):
    
    print("Simulating information leakage for nu = ",TRoundtrip)
    if SinglePassDiscernibility:
        print("Single Pass Discernibility regime")
    else:
        print("No Attenuation Discernibility regime")
    # =============================================================================
    # ============================ MEMORY ALLOCATION =============================
    # =============================================================================
    NQuditInfluence, NQuditSkip =  get_correlation_parameters(TRoundtrip, NDim) # Correlation parameters
    
    pattern = {} #Saves pattern for all possible NDim-bit string configuration
    SimulatedOpticalPulses = np.empty([NDim**NQuditInfluence,SamplesQudit])
    
    PossibleQuditValues = [i for i in range(0,NDim)]
    print("PossibleQuditValues = ",PossibleQuditValues)
    
    seqs = list(it.product(PossibleQuditValues,repeat = NQuditInfluence)) # All different NDim-bit sequences that may lead to different patterns
    Nseqs = len(seqs)
    
    if SinglePassDiscernibility:
        ER = 8
    else:
        ER = 30

    # =============================================================================
    # ============================== SIMULATION  ==================================
    # =============================================================================
        
    for j in range(Nseqs):
        seqlist = list(seqs[j])
        
        #Inserting skipped NDim-bits next to the NDim-bit being analysed
        for h in range(NQuditSkip):
            seqlist.insert(h+1,0)
            
        QuditsInSeq = NQuditInfluence + NQuditSkip
        bit_string, bit_dictionary = sim(QuditsInSeq,TRoundtrip,VPI_IM,VPP_IM,VBIAS_IM,ER,PeriodQudit * 1e9,
                                          IL_IM,PHI_IM,DISCRETIZATION,0,LASER_POWER,seqlist,NDim)
        
        if bit_string != seqlist:
            raise ValueError("Simulation Error - Input bit string differs from output bit string")
            
        pattern[seqs[j]] = np.array(bit_dictionary[0].get_power())

    if len(pattern.values()) != NDim ** NQuditInfluence:
        print("Retrieving wrong pattern for ER ", ER)
    else:
        SimulatedOpticalPulses[:] = np.array(list(pattern.values()))
        
    if SinglePassDiscernibility:
        ResolutionThreshold = find_baseline(pattern, percentile = 10)
    else:
        ResolutionThreshold =  0.0014 #find_baseline(pattern, percentile = 10)
        
    PD = prediction(NDim, SimulatedOpticalPulses, ResolutionThreshold, seqs, NQuditInfluence, NQuditSkip, SamplesQudit)
    print("-> Number of distinguishible optical patterns = ",len(PD.get_same_pattern_dictionary()))

    # =============================================================================
    # ================== PREDICTING SIMULATED OPTICAL SIGNALS  ====================
    # =============================================================================
    AveragePredictions = {} #Will store average prediction for each key size
    
    for i in range(Initial_Key_Size,Final_Key_Size):
        KeySize = i
        PossibleSequences = it.product(PossibleQuditValues, repeat = KeySize)  #Number of possible sequences with KeySize number of qudits
        
        N_AddedSequences =  NQuditInfluence -1 + NQuditSkip
        TotalPrediction_KeySize = NDim**KeySize * (NDim ** N_AddedSequences)  #Total number of optical signals which are predicted in order to calculate the final average prediction
        Predictions_KeySize = 0 #Will output the total number of guessed qudits for this key size
        
        print("Key size ",KeySize," - predicting ",TotalPrediction_KeySize," optical pulses.")
    
        # P_acc = [0 for i in range(NDim**KeySize)]
        # p = 0;
        for combination in PossibleSequences:
            raw_sequence = list(combination)  #sequence for which we want to calculate the prediction result
            
            print("-----------------")
            print("Guessing sequence",raw_sequence)
            
            all_added_sequences = it.product(PossibleQuditValues, repeat = N_AddedSequences) # Qudit sequences after the raw_sequence which affect its prediction result

            for added_sequence in all_added_sequences:
                sequence = raw_sequence + list(added_sequence)
                # print("- Subsequence",sequence)
                
                QuditsInSeq = len(sequence)
                
                bit_string, bits_dictionary = sim(QuditsInSeq,TRoundtrip,VPI_IM,VPP_IM,VBIAS_IM,ER,PeriodQudit * 1e9,
                                                  IL_IM,PHI_IM,DISCRETIZATION,0,LASER_POWER,sequence,NDim)
                
                OpticalSignal = np.empty(int((PeriodQudit * 1e9*KeySize)/DISCRETIZATION))
            
                for bits in range(KeySize):
                    OpticalSignal[bits*SamplesQudit:(bits+1)*SamplesQudit] =  np.array(bits_dictionary[bits].get_power())
                
                # ========================== COMPLEX PREDICTION ================================            
                CorrectComplexPredictions, ResultingOptions, KeyAccuracy = PD.predict(OpticalSignal, raw_sequence, KeySize,
                                                                               AllowErrorCorrection = False, CorrectionDegree = 1,
                                                                               ForcePrediction = False, AllowMistakes = False)
                
                if CorrectComplexPredictions == None:
                    raise ValueError("Could not find key")
                else:
                    Predictions_KeySize += CorrectComplexPredictions
                    print(sequence,"-  N_Guessed = ",CorrectComplexPredictions)
            
            # P_acc[p] = P_acc[p]/(NDim ** N_AddedSequences)
            # p +=1                    

        AveragePredictions[KeySize] = Predictions_KeySize/(TotalPrediction_KeySize * KeySize)
        print("AveragePredictions[",KeySize,"] = ",AveragePredictions[KeySize])
                    
    return AveragePredictions
    

# =============================================================================
# ========================= SIMULATION PARAMETERS =============================
# =============================================================================

NDim = 4 #dimension of the qudits

TRoundtrip = 4 # normalized roundtrip delay. Time it takes for the pulses to go from the IM back to the IM again in units of pulse period

PeriodQudit = 28e-9 #Period of a single NDim-bit
SamplesQudit = int(PeriodQudit * FSAMP) # Number of signal samples corresponding to a single NDim-bit

Initial_Key_Size = 1 #Smallest number of key size considered (included)
Final_Key_Size = 3 #Largest number of key size considered (excluded)

SinglePassDiscernibility = False

AveragePredictions = expected_value_for_key_size(NDim, TRoundtrip, SamplesQudit, VPI_IM, VPP_IM, VBIAS_IM, PeriodQudit,
                                IL_IM,PHI_IM,DISCRETIZATION, LASER_POWER, SinglePassDiscernibility, Initial_Key_Size,
                                Final_Key_Size)

print("Average Predictions: ", AveragePredictions)




            
              
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    
    


