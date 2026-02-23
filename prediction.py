import numpy as np
import copy
import itertools as it
from collections import defaultdict

class prediction:
    
    def __init__(self, NDim, TheoryPulses, ResolutionTreshold, Seqs, NQuditInfuence, NQuditSkip, SamplesQudit):
        
        self.NDim = NDim # Dimension of the protocol 
        self.TheoryPulses = TheoryPulses # Optical patterns from simulation
        self.ResolutionTreshold =  ResolutionTreshold # Voltage threshold bellow which pulses are no longer visible
        self.seqs = Seqs # Set of Sequences which might output different optical patterns
        self.NQuditInfuence = NQuditInfuence # Number of qudits that influence a given optical pattern
        self.NQuditSkip = NQuditSkip # Number of qudits following the first qudit whose moduation is skipped by the probe light
        self.SamplesQudit = SamplesQudit # Number of signal samples per qudit
        
        #Confirming Input Correctness            
        if len(TheoryPulses) != len(Seqs):
            raise ValueError("Error in prediction class initialization : the number of optical patterns doesn't correspond to the number of possible sequences")
            
        self.same_pattern_dictionary()

    # Function which analyses the optical patterns output by the simulation and the sequences they correspond to and organizes
    # which sequences correspond to identical patterns, and which sequences correspond to patterns which are not visible to Eve
    
    def same_pattern_dictionary(self):
        """ Analyses the optical patterns output by the simulation and the sequences they correspond to and organizes
        which sequences correspond to identical patterns, and which sequences correspond to patterns which are not visible to Eve """
        
        CurrentPatternNumber = 0 # Keeps track of the current pattern number
        NoPulsePattern = [] # Will store the sequences for which the pattern is not visible
        
        SamePattern = {} #Function output -> dictionary.values = sequences which correspond to the same pattern / dictionary.keys -> pattern number
        
        for i in range(len(self.TheoryPulses)):
            # If the maximum value of the pattern does not surprass the threshold value, the pattern is considered non-visible
            if np.max(self.TheoryPulses[i]) < self.ResolutionTreshold:
                NoPulsePattern.append(i)
            else:
                j = 0 
                FoundIdenticalPattern = False
                
                # Only correlating pulse partes above the threshold -> acq. system is insensity to differences bellow            
                while j < len(SamePattern) and not FoundIdenticalPattern:
                    if self.zero_lag_normalized_correlation(self.TheoryPulses[SamePattern[j][0]], self.TheoryPulses[i], self.ResolutionTreshold, True) >= 0.999999:
                        FoundIdenticalPattern = True
                    else:
                        j += 1
                        
                if FoundIdenticalPattern:
                    SamePattern[j].append(i)
                else:
                    SamePattern[CurrentPatternNumber] = [i]
                    CurrentPatternNumber += 1
               
        # TheoryPulsesUpdated only contains the optical pulse patterns which are visible and correspond to the N-1 first entries of the 
        # same pattern dicitonary
        TheoryPulsesUpdated = np.empty([len(SamePattern),len(self.TheoryPulses[0])])
        
        for i in range(len(SamePattern)):
            TheoryPulsesUpdated[i] = np.array(self.TheoryPulses[int(SamePattern[i][0])])
        
        CurrentPatternNumber = list(SamePattern.keys())[-1] + 1
        
        # The sequences which correspond to non-visible optical pulses are left to the last entrie of the dictionary! 
        if NoPulsePattern != []:
            SamePattern[CurrentPatternNumber] = NoPulsePattern
            CurrentPatternNumber = list(SamePattern.keys())[-1] + 1
                    
        same_pattern = {}
        for i in SamePattern.keys():
            r = []
            for j in SamePattern[i]:
                r.append(list(self.seqs[j]))
            same_pattern[i] = r
            
        self.same_pattern = same_pattern
        self.TheoryPulsesUpdated = TheoryPulsesUpdated                 
            

    def mask_signal(self, s,threshold):
        """ masks parts of a signal which are bellow a given threshold """
        signal_length = len(s)
        mask = (s >= threshold)
        
        return np.array([s[i] if mask[i] else threshold for i in range(signal_length)])
      
    
    def zero_lag_normalized_correlation(self, s1, s2, threshold, mask_signals = False):
        """
        Computes the zero-lag cosine similarity between two signals,
        using only the parts where both are above a threshold.
        """
        s1 = np.asarray(s1)
        s2 = np.asarray(s2)

        if len(s1) != len(s2):
            raise ValueError("Signals must have the same length for zero-lag correlation.")

        # Mask where both signals are above threshold
        if mask_signals:
            s1_masked = self.mask_signal(s1, threshold)
            s2_masked = self.mask_signal(s2, threshold)
            
            dot_product = np.sum(s1_masked * s2_masked)
            norm_factor = np.sqrt(np.sum(s1_masked**2) * np.sum(s2_masked**2))
        else:
            dot_product = np.sum(s1 * s2)        
            norm_factor = np.sqrt(np.sum(s1**2) * np.sum(s2**2))

        return dot_product / norm_factor if norm_factor != 0 else 0.0
    
                        
    
    def predict(self, SequenceTrace, String, NQudit, AllowErrorCorrection, CorrectionDegree,
                ForcePrediction, AllowMistakes):
        
        self.SequenceTrace = SequenceTrace # Optical signal we want to predict
        self.String = String # Qudit String the signal actually corresponds to
        self.NQudit = NQudit # Number of qudits in the string
        
        self.AllowErrorCorrection = AllowErrorCorrection # Boolean. Defines whether the prediction algorithms tries to self-correct
        self.CorrectionDegree = CorrectionDegree # If AllowErrorCorrection = True, defines how many correction iterations the algorithm goes through
        
        self.ForcePrediction = ForcePrediction 
        self.AllowMistakes = AllowMistakes
        
        #Confirming Input Correctness
        if len(self.String) != self.NQudit:
            raise ValueError("Error in predict() : the string doesn't encode the expected number of qudits")
            
        if len(self.SequenceTrace)//self.SamplesQudit != self.NQudit:
            raise ValueError("Error in predict() : input signal does not encode the expected number of qudits")
            
        if AllowErrorCorrection and CorrectionDegree == 1:
            raise ValueError("Error in predict() :  to perform error correction, correction degree must be larger than 1")
            
        if not AllowErrorCorrection and CorrectionDegree > 1:
            raise ValueError("Error in predict() :  to perform error correction with degree ",CorrectionDegree," AllowErrorCorrection must be set to True")

        # Corresponding each qudit to the set of possible values it can have apriori 
        s = {i for i in range(0, self.NDim)}
        PredictionDictionary =  {i: s for i in range(self.NQudit)}   
        
        # Initialization
        CollumnSetDictionary = {}  # Stores, for each qudit, which qudits in the key can influence its value
        PattDictionary = {} # Stores, for each qudit, the pattern numbers which yielded the highest correlations
        
        
        for i in range(0,len(self.SequenceTrace),self.SamplesQudit):
            QuditNumber = i//self.SamplesQudit  # Position of the qudit in the string (0 for the first qudit, and so forth)
            QuditSignal = self.SequenceTrace[i:i+self.SamplesQudit]   # Optical signal corresponding to the qudit
            CollumnSetDictionary[QuditNumber] = self.make_qudit_collumn_set(QuditNumber) # Set of qudits which influence the value 
                                                                                      #of the considered qudit
            Pat = self.predict_qudit(QuditSignal, QuditNumber)  # list of correction-degree number of pattern numbers (qudit sequences) 
                                                  #whose corresponding optical signals yielded the higest correlations
            #print("-Qudit Nº ", QuditNumber," , Pat ", Pat)
            PattDictionary[QuditNumber] = Pat
            
            # =============================================================================================================
            # Going left in the qudit string and checking what previous predictions can be solved by the current prediction
            # =============================================================================================================
            
            if QuditNumber - self.NQuditSkip > 0:
                delta_n = 1 # nearest neighbour comparison -> applies to all qudits in the string except for the initial one. 
                BSetBackwards = self.are_patterns_compatible(PattDictionary[QuditNumber-delta_n-self.NQuditSkip][0],
                                                             PattDictionary[QuditNumber][0],delta_n)  #Must compare consecutive qudits seperated by NSkip
                PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] = PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] & BSetBackwards
                
                # If the final set is None and the user doesn't wish to correct data, algorithm outputs None
                if not PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] and not self.AllowErrorCorrection:
                    return None, PredictionDictionary, 0
                
                if self.NQuditInfuence == 3 and QuditNumber - self.NQuditSkip > 1:
                    delta_n = 2 # case where neighboors seperated by two qudits can be compared
                    
                    BSetBackwards = self.are_patterns_compatible(PattDictionary[QuditNumber-delta_n-self.NQuditSkip][0],
                                                                 PattDictionary[QuditNumber][0],delta_n)
                    PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] = PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] & BSetBackwards
                    
                    # If the final set is None and the user doesn't wish to correct data, algorithm outputs None
                    if not PredictionDictionary[QuditNumber - delta_n - self.NQuditSkip] and not self.AllowErrorCorrection:
                        return None, PredictionDictionary, 0
                    
            # =========================================
            # Qudit Prediction without error correction
            # =========================================
            
            if not self.AllowErrorCorrection:
                
                for h in CollumnSetDictionary[QuditNumber]: #Cicle tat goes through the predictions 1 qudit can do in the string
                    if h==QuditNumber: #Predicts itself
                        QSet = self.extract_set_from_pattern(Pat[0], h-QuditNumber)
                    else: #predicting other qudits in the string
                        QSet = self.extract_set_from_pattern(Pat[0], h-QuditNumber-self.NQuditSkip)
                        
                    PredictionDictionary[h] = PredictionDictionary[h] & QSet
                    
                    # If PredictionDictionary[h] is None it means the algorithm contradicted itself (an error was found)
                    # Since the use doesn't want error correction it will output None
                    if not PredictionDictionary[h]:
                        return None, PredictionDictionary, 0
                    
            # =========================================
            # Qudit Prediction with error correction
            # =========================================     
            
            elif self.AllowErrorCorrection:
                if QuditNumber == 0:
                    SavePredictionDictionaries = [0 for i in range(NQudit)] #List to Save PredictionDictionaries (the previous 
                    #estimations are saved so that the code can go back when a mistake is found)
                    SavePredictionDictionaries[0] = copy.deepcopy(PredictionDictionary)
                else:
                    SavePredictionDictionaries[QuditNumber] = copy.deepcopy(SavePredictionDictionaries[QuditNumber-1])
                    
                for h in CollumnSetDictionary[QuditNumber]:
                    if h==QuditNumber: #Predicts itself
                        QSet = self.extract_set_from_pattern(Pat[0], h-QuditNumber)
                    else: #predicting other qudits in the string
                        QSet = self.extract_set_from_pattern(Pat[0], h-QuditNumber-self.NQuditSkip)
                        
                    SavePredictionDictionaries[QuditNumber][h] = SavePredictionDictionaries[QuditNumber][h] & QSet
                    
                    if not SavePredictionDictionaries[QuditNumber][h]: # a mistake was found -> time for error correction
                        ImpactfulQuditValues = set()  # Find what qudit values influenced the mistake found (only near-neighbours considered)
                        
                        for qd in CollumnSetDictionary[QuditNumber]:
                            imp = self.find_keys_containing_number(CollumnSetDictionary, qd)
                            ImpactfulQuditValues = ImpactfulQuditValues.union(imp) 
                        
                        ImpactfulQuditValues = list(ImpactfulQuditValues)
                        
                        # Tuples of all the possible correction combinations that might work for the impactful bit values
                        PossiblePredictionCombinations = list(it.product([cd for cd in range(self.CorrectionDegree)], repeat = len(ImpactfulQuditValues)))[1:] #take away 0,0,0,... since we know it's a mistake
                        
                        #Loop that tries to find any combination that works
                        CombinationsThatWork = []
                        SaveMOREMOREPredictions = []
                        
                        for tup in PossiblePredictionCombinations:
                            CorrChoices = list(tup)
                            
                            if ImpactfulQuditValues[0] != 0:
                                # If there are past values which influenced the mistake, it will get the last prediction dictionary which is was not influenced by their predictions
                                NewPredictionDictionary = copy.deepcopy(SavePredictionDictionaries[ImpactfulQuditValues[0]-1]) 
                            else:
                                # If there are no past values which influenced the mistake, it mean we are in one of the initial qudits of the string -> we start the prediction dictionary from the start
                                s = {v for v in range(0, self.NDim)}
                                NewPredictionDictionary =  {q: s for q in range(self.NQudit)} 
                                
                            Works = True
                            SaveMOREPredictions = [i for i in range(self.NQudit)]
                            
                            for bn in range(ImpactfulQuditValues[0],QuditNumber + 1): 
                                try:
                                    index = ImpactfulQuditValues.index(bn)
                                    NewPattern = PattDictionary[bn][CorrChoices[index]]
                                    
                                except ValueError:
                                    index = None
                                    NewPattern = PattDictionary[bn][0]
                                    
                                for w in CollumnSetDictionary[bn]:
                                    if w == bn:
                                        QSet = self.extract_set_from_pattern(NewPattern, w - bn)
                                    else:
                                        QSet = self.extract_set_from_pattern(NewPattern, w - bn - self.NQuditSkip)
                                
                                    NewPredictionDictionary[w] = NewPredictionDictionary[w] & QSet
                                
                                    if not NewPredictionDictionary[w]:
                                        Works = False
                                        continue
                                    
                                if Works:
                                    SaveMOREPredictions[bn] = copy.deepcopy(NewPredictionDictionary)
                                    
                            if Works:
                                CombinationsThatWork.append(CorrChoices)
                                SaveMOREMOREPredictions.append(SaveMOREPredictions)
                                
                        # Only one pair of combination works
                        if len(CombinationsThatWork) == 1:
                            SavePredictionDictionaries[ImpactfulQuditValues[0]:QuditNumber + 1] = copy.deepcopy(SaveMOREMOREPredictions[0][ImpactfulQuditValues[0]:QuditNumber + 1])                           
                            del SaveMOREMOREPredictions
                            break    
                        # No combination worked
                        elif len(CombinationsThatWork) == 0:
                            return None, None, 0
                        # Could not find only one combination that worked
                        else:
                            if self.ForcePrediction: # User wants to force this uncertainty
                                # Iterate over relevant qudit values
                                for nfb in range(ImpactfulQuditValues[0], QuditNumber + 1):
                                    UnionDictionary = defaultdict(set)  # Keeps track of merged sets

                                    # Extract relevant dictionaries from each sublist
                                    relevant_dicts = [sublist[nfb] for sublist in SaveMOREMOREPredictions]
                                
                                    # Merge the sets for each key
                                    for d in relevant_dicts:
                                        for key, value_set in d.items():
                                            UnionDictionary[key] |= value_set  # Union operation
                                
                                    SavePredictionDictionaries[nfb] = dict(UnionDictionary)
                            else:
                                return None, None, 0
                        break
                    
        # =============================================================================
        # ======================= CALCULATING PREDICTION ACCURACY =====================   
        # =============================================================================
        
        if not self.AllowErrorCorrection:    
            PerfectPredictions = 0
                
            for i in range(0,self.NQudit):
                if len(PredictionDictionary[i]) == 1:
                    BitPrediction = next(iter(PredictionDictionary[i]))
                    if BitPrediction == self.String[i]:
                        PerfectPredictions += 1
                    else:
                        return None, PredictionDictionary,0                    
                    
            return PerfectPredictions, PredictionDictionary, 1
        
        elif self.AllowErrorCorrection:            
            PerfectPredictions = 0
            PredictionDictionary = SavePredictionDictionaries[self.NQudit-1]
            PredictedValuesAccuracy = []
            
            for i in range(0,self.NQudit):
                if len(PredictionDictionary[i]) == 1:
                    BitPrediction = next(iter(PredictionDictionary[i]))
                    if BitPrediction == self.String[i]:
                        PerfectPredictions += 1
                        PredictedValuesAccuracy += [1]
                    else:
                        if not AllowMistakes:
                            # print("Prediction for Bit ",i," has 100% accuracy but differs from it's actual value. Returning None")
                            return None, PredictionDictionary, 0
                        else:
                            PredictedValuesAccuracy += [0]
              
            if PredictedValuesAccuracy != []:
                KeyAccuracy = PredictedValuesAccuracy.count(1)/len(PredictedValuesAccuracy)
            else:
                PerfectPredictions = None
                KeyAccuracy = 0
            
            return PerfectPredictions, PredictionDictionary, KeyAccuracy

        
    def find_keys_containing_number(self, setdict, quditnumber):
        skeys = set()
        
        for key,values in setdict.items():
            if quditnumber in values:
                skeys.add(key)
        return skeys
            
                
    def extract_set_from_pattern(self, pattern, relative_pos):
        
        if pattern not in self.same_pattern:
            raise KeyError(f"Error in extract_set_from_pattern - Pattern key {pattern} not found in signal dictionary.")
        else:
            pattern_list = self.same_pattern[pattern]  #list of sequences which yields the same optical pattern
            
            # Ensure sequence list exists and the qudit position is part of these sequences
            if not pattern_list or relative_pos >= len(pattern_list[0]):
                raise IndexError(f"Error in extract_set_from_pattern - Position {relative_pos} is out of range for pattern {pattern}.")
            else:
                # Extract numbers from the specified position in each sub-list
                result_set = {entry[relative_pos] for entry in pattern_list}
                
                return result_set
            
    def make_qudit_collumn_set(self, QuditNumber):
        """ Creates the set of qudits whose value affects the value 
        of the qudit in the quditnumber position of the string """
        
        bit_set = set()
        bit_set.add(QuditNumber)  # Always add the base number
            
        if self.NQuditInfuence > 1:
            Next_bit = QuditNumber + self.NQuditSkip + 1
            
            if Next_bit < self.NQudit:
                bit_set.add(Next_bit)

                if self.NQuditInfuence == 3:
                    Extra_bit = QuditNumber + self.NQuditSkip + 2  
                    
                    if Extra_bit < self.NQudit:
                        bit_set.add(Extra_bit)

        return bit_set
        
        
    def predict_qudit(self, QuditSignal, QuditNumber):
        """ Receives a signal corresponding to a time length of a qudit and correlates it
        with the simulated signals with length of a qudit. Returns the pattern values which yielded 
        the highest correlations."""
        
        #Confirming Input Correctness
        if len(QuditSignal) != len(self.TheoryPulsesUpdated[0]):
            raise ValueError("Error in predict_qudit. Input signal doesn't have the correct size")
            
        if len(self.TheoryPulsesUpdated) == len(self.same_pattern)-1:
            # If there are sequences corresponding to patterns with no pulses, get the index of the pattern corresponding to no pulses
            NoPulsePattern = len(self.TheoryPulsesUpdated)  
        elif len(self.TheoryPulsesUpdated) == len(self.same_pattern):
            # If there are no sequences corresponding to patterns with no pulses, no index corresponds to this no pulse pattern
            NoPulsePattern = None
        else:
            raise ValueError("Error in predict_qudit. Number of simulated signals with pulses and doesn't coincide with the pattern organization")
            
        
        seq_numbers = None
        
        if np.max(QuditSignal) > self.ResolutionTreshold:
            """ signal has a pulse discernabile by Eve """
            corrs = np.empty(len(self.TheoryPulsesUpdated))  # stores the zero-lag correlation values 
            #between QuditSignal and all simulated signals with a pulse
            
            
            for i in range(0,len(self.TheoryPulsesUpdated)):
                simulatedsignal = self.TheoryPulsesUpdated[i]                
                c = self.zero_lag_normalized_correlation(QuditSignal, simulatedsignal, self.ResolutionTreshold)
                corrs[i] = c
            
            # Extracting the highest correlation values obtained.
            seq_numbers = np.flip(np.argsort(corrs)[-self.CorrectionDegree:])  #the number of correlation values extracted equals the correction degree.
    
        else:
            """ signal does not have any pulse discernabile by Eve"""
            
            if NoPulsePattern == None:
                """ according to the simulated pulses, signal SHOULD have pulses discernabile by Eve, because all signals do"""
                raise ValueError("Error in predict_qudit. Threshold is too high")
                return None
            else:
                seq_numbers = np.array([NoPulsePattern])
                
        if seq_numbers is None:
            raise ValueError("Error in predict_qudit. Could not predict the Qudit")
        else:
            return seq_numbers
        
    def are_patterns_compatible(self, pattern_before, pattern_after, delta_n):
        """ Receives two patterns indexes : pattern_before and pattern_after, corresponding to the predictions over two
        qudits, one (before) placed in the string before the other , i.e. qudit before - qudit x - qudit y - qudit after.
        Both qudits must be in correlation rango of each other, i.e. there distances cannot be higher than
        NQuditInfluence + NQuditSkip.
        
        Calculates whether the pattern of qudit after is compatible with the one of qudit before. Outputs a set of all compatible 
        qudit values for the qudit before"""
        
        bit_set = set() # Sotres all compatible qudit sequences
        
        sequence_list_before = self.same_pattern[pattern_before] 
        sequence_list_after = self.same_pattern[pattern_after]
        
        for i in range(len(sequence_list_after)): #Goes through all the possible sequences in the "qudit after" pattern
            for j in range(len(sequence_list_before)): #Goes through all the possible sequences in the "qudit before" pattern
                nsymb = len(sequence_list_before[j]) #Number of qudits in each possible sequence
                
                # Compares the sequence taking into consideration which qudit values should match depending on NQuditSkip
                if sequence_list_before[j][delta_n : nsymb-self.NQuditSkip] == sequence_list_after[i][0:-delta_n-self.NQuditSkip]:
                    bit_set.add(sequence_list_before[j][0])
                    
        return bit_set  

    def predict_simple(self, SequenceTrace, String, NQudit, SamplesQudit):
        
        #Confirming Input Correctness
        if len(self.String) != self.NQudit:
            raise ValueError("Error in predict() : the string doesn't encode the expected number of qudits")
            
        if len(self.SequenceTrace)//self.SamplesQudit != self.NQudit:
            raise ValueError("Error in predict() : input signal does not encode the expected number of qudits") 
            
        self.SequenceTrace = SequenceTrace
        self.SamplesQudit = SamplesQudit
        
        NGuessed = 0
        CorrectPredictions = 0
            
        for i in range(0,len(self.SequenceTrace),self.SamplesQudit):
            QuditNumber = i//self.SamplesQudit  # Position of the qudit in the string (0 for the first qudit, and so forth)
            QuditSignal = self.SequenceTrace[i:i+self.SamplesQudit]   # Optical signal corresponding to the qudit
            
            Pat = self.predict_qudit(QuditSignal,QuditNumber)  # simulated optical signals that yielded the highest correlations
            PossibleQuditValues = list(set([val[0] for val in self.same_pattern[Pat[0]]]))
            
            if len(PossibleQuditValues) == 1:
                NGuessed += 1
                
                if PossibleQuditValues[0] == String[QuditNumber]:
                    CorrectPredictions +=1
                    
        return CorrectPredictions, CorrectPredictions/NGuessed
                
    
    # =============================================================================
    # =============================== GET METHODS =================================
    # =============================================================================
    
    def get_same_pattern_dictionary(self):
        return self.same_pattern 
    
    def get_TheoryPulsesUpdated(self):
        return np.copy(self.TheoryPulsesUpdated)
  