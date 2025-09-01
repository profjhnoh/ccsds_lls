# CCSDS O3K Optical Communication System Simulator

## Overview

This project implements a simulator for the CCSDS (Consultative Committee for Space Data Systems) O3K standard-based optical communication system. It evaluates the performance of optical communication links using OOK (On-Off Keying) modulation in environments with atmospheric turbulence and pointing errors.

### Key Features

- **CCSDS O3K Standard Implementation**: Implementation of CCSDS standard protocol for space-to-ground optical communications
- **LDPC Encoding/Decoding**: Support for Rate 1/2 and 9/10 LDPC codes
- **Atmospheric Channel Modeling**: 
  - Atmospheric turbulence effects (log-normal distribution)
  - Pointing error effects
  - AWGN noise
- **OOK Modulation**: On-Off Keying modulation/demodulation
- **Parallel Processing**: High-speed simulation using OpenMP

## System Requirements

- C++ Compiler (C++11 or higher)
- CMake 3.28.0 or higher
- OpenMP support

## Build Instructions

```bash
# Clone the repository
git clone [repository-url]
cd ccsds_lls

# Create build directory
mkdir build
cd build

# Configure and build with CMake
cmake ..
make
```

## Usage

```bash
./ccsds_lls
```

The simulation performs:
- SNR range: 0dB to 15dB (1dB steps)
- BER/FER measurement at each SNR
- Results saved to `turbulence_pointing_ook_bitwise.csv`

## Project Structure

```
ccsds_lls/
├── CMakeLists.txt           # CMake build configuration
├── h/                       # Header files
│   ├── LdpcCode.h          # LDPC code class
│   ├── ccsdsO3KTransmitter.h
│   ├── ccsdsO3KReceiver.h
│   ├── AtmosphericChannel.h
│   ├── PointingError.h
│   ├── GoldCode.h
│   └── ...
├── src/                     # Source files
│   ├── main.cpp            # Main simulation loop
│   ├── LdpcCode.cpp        # LDPC encoder/decoder
│   ├── ccsdsO3KTransmitter.cpp
│   ├── ccsdsO3KReceiver.cpp
│   ├── AtmosphericChannel.cpp
│   └── PointingError.cpp
└── README.md
```

## Main Components

### 1. LDPC Code (LdpcCode)
- CCSDS standard LDPC code implementation
- Support for Rate 1/2 (15360/33280) and Rate 9/10 (27648/32256)
- Belief Propagation based decoding

### 2. Transmitter (ccsdsO3KTransmitter)
- Data slicing
- LDPC encoding
- Interleaving
- ASM (Attached Sync Marker) insertion
- Gold code based synchronization

### 3. Atmospheric Channel (AtmosphericChannel)
- Atmospheric turbulence modeling (Rytov variance based)
- Attenuation calculation considering frequency, elevation angle, temperature, etc.
- AWGN noise addition
- OOK signal processing

### 4. Pointing Error (PointingError)
- Time-correlated pointing error generation
- Consideration of beam width and jitter standard deviation
- Coherence time based fading

### 5. Receiver (ccsdsO3KReceiver)
- Soft bit demodulation
- De-interleaving
- LDPC decoding
- BER/FER measurement

## Simulation Parameters

### Default Settings
- **Data Rate**: 100 Mbps
- **Frequency**: 193 THz (optical communication)
- **Elevation Angle**: 40 degrees
- **Coherence Time**: 10 ms
- **Number of Frames**: 240 Transfer Frames

### LDPC Parameters
- **Rate 1/2**: 15360 information bits, 33280 coded bits
- **Rate 9/10**: 27648 information bits, 32256 coded bits
- **Puncturing**: 2560 and 1536 bits respectively

### Channel Parameters
- **Atmospheric Structure Constant (C0)**: 1.7e-14
- **Beam Width (FWHM)**: 113 μrad
- **Pointing Jitter**: 1 arcsec

## Output Files

### 1. Simulation Results (turbulence_pointing_ook_bitwise.csv)
```csv
SNR_dB,BER,FER,BitErrors,TotalBits,FrameErrors,TotalFrames,CoherenceTime_ms,Iterations,TotalTime_ms
```

### 2. Channel Coefficient Files (Optional)
- `channel_coeffs_awgn.bin`: AWGN samples
- `channel_coeffs_h_pointing.bin`: Pointing fading coefficients
- `channel_coeffs_h_atmos.bin`: Atmospheric turbulence coefficients

## Performance Optimization

- **OpenMP Parallelization**: LDPC decoding and channel simulation
- **Batch Processing**: Memory-efficient large data processing
- **Dynamic Memory Management**: Optimized memory usage

## References

1. CCSDS 142.0-B-1: Optical Communications Physical Layer
2. CCSDS 231.0-B-3: Low-Density Parity Check Codes for use in Near-Earth and Deep Space
3. Andrews, L. C., & Phillips, R. L. (2005). Laser beam propagation through random media

## License

This project is provided **for research and educational use only**.

* **Commercial use is strictly prohibited.**
* Redistribution and modification are permitted under the same non-commercial terms.

If you wish to use this code for commercial purposes, please contact the author for permission.

## Contributors

**Authors**: Seung Woo Sun and Jung Hoon Noh*

**Affiliation**: School of Semiconductor Engineering, Chungbuk National University, Cheongju 28644, Korea

**Contact**: 
- Seung Woo Sun: sunsunsw@chungbuk.ac.kr
- Jung Hoon Noh: jh.noh@chungbuk.ac.kr (Corresponding author)
- Tel: +82-43-261-3157

## Citation

If you use this code in your research, please cite:
```
Sun, S.W.; Noh, J.H. CCSDS O3K Optical Communication System Simulator. 
School of Semiconductor Engineering, Chungbuk National University, 2025.
```
