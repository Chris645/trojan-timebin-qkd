# =============================================================================
# ========================= Experimental parameters ===========================
# =============================================================================
# ---PHOTORECEIVER---
CONVERSION_GAIN = 19  #V/W. Conversion Gain of the photoreceiver

# ---INPUT PROBE-SIGNAL---
LASER_POWER = 20e-3 #W. Probe light initial power.

# ---LOSSES---
LOSSATINSERTION = 4 #dB. Loss at the insertion of the probe-light in the setup.
REFLECTIONLOSS = 8 #dB. Loss at the reflection point.
OTHERLOSS = 0 #dB. Other possible losses occuring in the setup after the second passing at the IM, i.e. VOA.

# ---IM VALUES------
IL_IM = 3.5 #dB. 
VPI_IM = 6  #V. Device's half-wave voltage
VPP_IM = 6 #V. Amplitude of the RF Voltage applied to the IM
PHI_IM = 1.3  #rad. Phase mismatch between the interferometer arms
VBIAS_IM = 2.4 #V. 

# InfiniiVision 3000G X-Series Oscilloscopes Values
FSAMP = 5e9 #Hz. Sampling Frequency.
DISCRETIZATION = 1/FSAMP*1e9 #ns. Time discretization in ns units.
VERTICAL_RESOLUTION = 8 #bits
INTERNAL_NOISE_STD = 1e-3 


    






