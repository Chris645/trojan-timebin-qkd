# High-Dimensional Trojan-Horse Attack Simulation for Time-Bin Quantum Key Distribution

This repository contains Python scripts for simulating a Trojan-horse attack on the Z-states of a high-dimensional time-bin quantum key distribution (QKD) protocol. The simulations model the information leakage that can occur when an eavesdropper (Eve) injects probe light into the quantum channel and analyzes the reflected signals to extract information about the quantum keys.

## Background

Quantum Key Distribution (QKD) allows two parties (Alice and Bob) to securely share encryption keys using quantum mechanics. Time-bin QKD encodes information in the temporal domain, using different time slots for quantum bits (qubits) or higher-dimensional quantum systems (qudits).

A Trojan-horse attack involves Eve sending bright probe pulses into Alice's or Bob's apparatus, exploiting imperfections in optical isolators. By analyzing the backscattered light, Eve can potentially deduce information about the quantum states being prepared or measured.

This simulation focuses on high-dimensional time-bin QKD (using qudits with dimensions 2 or 4) and investigates how parameters like round-trip delay, extinction ratio, and system losses affect the detectability and success of such attacks.

## Features

- Simulation of optical probe signals through intensity modulators and round-trip propagation
- Modeling of losses, noise, and detection thresholds
- Prediction algorithms to correlate optical patterns with qudit sequences
- Multiprocessing support for efficient computation of large parameter spaces
- Analysis of information leakage for different key sizes and system configurations

## Installation

### Prerequisites

- Python 3.7 or higher
- Required Python packages: `numpy`, `scipy`, `tqdm`, `multiprocessing` (built-in)

### Setup

1. Clone the repository:
   ```bash
   git clone https://github.com/your-username/trojan-timebin-qkd.git
   cd trojan-timebin-qkd
   ```

2. Install dependencies:
   ```bash
   pip install numpy scipy tqdm
   ```

## Usage

### Main Simulation Script

The primary simulation is run via `sim_information_leakage.py`. This script simulates information leakage for specified parameters and saves results to a pickle file.

#### Key Parameters

- `NDim`: Dimension of the qudits (2 for qubits, 4 for ququarts)
- `TRoundtrip`: Normalized round-trip delay (integer)
- `Initial_Key_Size` and `Final_Key_Size`: Range of key sizes to simulate
- `HighExtinctionRatio`: Boolean flag for analyzing high vs. low extinction ratio scenarios

#### Example Usage

1. Open `sim_information_leakage.py` and modify the parameters at the bottom of the file:
   ```python
   NDim = 4  # Use 4-dimensional qudits
   TRoundtrip_i = 1
   TRoundtrip_f = 3  # Simulate delays from 1 to 2
   Initial_Key_Size = 1
   Final_Key_Size = 5  # Simulate key sizes 1 to 4
   HighExtinctionRatio = True  # Analyze high extinction ratio case
   ```

2. Run the simulation:
   ```bash
   python sim_information_leakage.py
   ```

The script will output progress information and save results to a `.pkl` file (filename based on parameters).

### Other Scripts

- `sim.py`: Core simulation function for generating optical signals
- `prediction.py`: Classes for analyzing and predicting qudit values from optical traces
- `utils.py`: Utility functions for correlation parameters and baseline calculations

### Configuration

Experimental parameters can be adjusted in `config.py`:
- Laser power, losses, modulator settings
- Photoreceiver gain, oscilloscope parameters
- Signal-to-noise ratio thresholds

## File Structure

```
trojan-timebin-qkd/
├── config.py              # Experimental parameters and constants
├── sim_classes.py         # Simulation classes (Event, Qudit, IM, etc.)
├── sim.py                 # Main simulation function
├── prediction.py          # Prediction and analysis classes
├── sim_information_leakage.py  # Main script for information leakage simulation
├── utils.py               # Utility functions
├── README.md              # This file
└── LICENSE.txt            # License information
```

## Dependencies

- `numpy`: Numerical computations and array operations
- `scipy`: Signal processing (Savitzky-Golay filter)
- `tqdm`: Progress bars for long-running simulations
- `multiprocessing`: Parallel processing support
- `itertools`: Combinatorial utilities
- `collections`: Data structures (defaultdict)

## Output and Analysis

The simulation outputs include:
- Optical power traces for different qudit sequences
- Prediction accuracy for different key sizes
- Analysis of detectable vs. undetectable backreflection patterns

Results are saved as Python pickle files for further analysis. You can load and analyze them using standard Python tools.

## Citation

If you use this code in your research, please cite the original paper:

> Lopes da Costa, B., Burger, K., Melo Luna, C. A., Steinlechner, F. and Spiess, C. (Year). Trojan-horse attack on high-dimensional time-bin quantum key distribution. *Journal Name*, Volume(Issue), Page-Page.

## License

This work is licensed under the Creative Commons Attribution-ShareAlike 4.0 International License (CC BY-SA 4.0). See [LICENSE.txt](LICENSE.txt) for details.

## Contributing

Contributions are welcome! Please open an issue or submit a pull request for bug fixes, improvements, or new features.

## Contact

For questions or issues, please contact the script author.
---

**Note**: This code is provided for research purposes. Ensure compliance with ethical guidelines and legal requirements when conducting security analyses of quantum communication systems.
