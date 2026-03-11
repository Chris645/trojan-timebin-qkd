import numpy as np

# =============================================================================
# ========================= Experimental parameters ===========================
# =============================================================================

# --- PHOTORECEIVER ---
CONVERSION_GAIN = 19  # V/W. Conversion Gain of the photoreceiver

# --- INPUT PROBE-SIGNAL ---
LASER_POWER = 20e-3  # W. Probe light initial power.

# --- LOSSES ---
LOSS_AT_INSERTION = 4  # dB. Loss at insertion of the probe-light. Assumes the same loss at retrieval.
REFLECTION_LOSS = 8  # dB. Loss at the reflection point.
OTHER_LOSS = 0  # dB. Other losses occurring in the setup.

# --- INTENSITY MODULATOR ---
IL_IM = 3.5  # dB. Insertion loss of the IM
VPI_IM = 6  # V. Device half-wave voltage
VPP_IM = 6  # V. RF voltage amplitude applied to IM
PHI_IM = 1.3  # rad. Phase mismatch between interferometer arms
VBIAS_IM = 2.4  # V. Bias voltage

# --- SIGNAL SNR @ OSCILLOSCOPE ---
SNR = 6.5 # Minimum Number Of Standard Deviations Of The Oscilloscope's Noise Floor Above Which A Signal Must Reach For Eve To Consider It Detectable


# --- OSCILLOSCOPE PARAMETERS ---
VERTICAL_BITS = 8
VERTICAL_DIVISIONS = 8
VOLTS_PER_DIVISION = 1e-3
INTERNAL_NOISE_STD = 0.1e-3

FULL_SCALE = VOLTS_PER_DIVISION * VERTICAL_DIVISIONS
VOLTAGE_RESOLUTION = FULL_SCALE / (2**VERTICAL_BITS)
QUANTIZATION_STD = VOLTAGE_RESOLUTION / np.sqrt(12)

NOISE_FLOOR = np.sqrt(QUANTIZATION_STD**2 + INTERNAL_NOISE_STD**2)








