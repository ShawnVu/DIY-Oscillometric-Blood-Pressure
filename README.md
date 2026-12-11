# DIY Oscillometric Blood Pressure Monitor

A breadboarded oscillometric blood pressure monitor built for UCLA **BE 121 (Biomedical Instrumentation)** using an **Omron 2SMPP-02** MEMS piezoresistive pressure sensor, a single-supply **3.3 V INA826 / TLV274** analog front end (~127× total gain), a **Raspberry Pi Pico 2** with live **Processing** visualization, and a **Python (NumPy/SciPy)** bandpass envelope pipeline for systolic and diastolic extraction.

> **Disclaimer:** Educational hardware prototype — not calibrated or cleared for clinical or diagnostic use.

![Breadboarded oscillometric blood pressure prototype](assets/prototype.jpg)

---

## Signal Chain & Hardware

1. **Constant-Current Bridge Drive (`TLV274`)**: `47 kΩ / 3.3 kΩ` divider into a `2.2 kΩ` sense resistor supplies **~100 µA** to the Omron 2SMPP-02 Wheatstone bridge.
2. **Stage 1 Instrumentation Amp (`INA826`)**: With `V_REF = 0 V` on a single 3.3 V supply, the INA826 diamond plot restricts linear output swing at the bridge's low common-mode voltage (~0.45 V). Capping Stage 1 at `R_G = 4.7 kΩ` (**G₁ ≈ 11.5×**) keeps all internal nodes inside the linear operating envelope.
3. **Stage 2 Non-Inverting Amp (`TLV274`)**: `100 kΩ / 10 kΩ` feedback adds **G₂ = 11×** for **~127× total analog gain** into the Pico 2's 12-bit ADC.
4. **Digitization & Calibration (`Raspberry Pi Pico 2`)**: Averages 1,000 consecutive 12-bit ADC readings per output sample (~60 Hz effective rate) and applies a 4-point linear calibration against the analog cuff gauge (`50–204 mmHg` → `P = 73.5·V + 12.6 mmHg`).
5. **Live GUI & Logging (`Processing`)**: Scrolling 0–200 mmHg trace with 60–140 mmHg reference lines and single-key export to `.txt`.

| Analog Front-End Schematic | INA826 Single-Supply Diamond Plot |
| :---: | :---: |
| ![Annotated AFE schematic](assets/schematic.jpg) | ![INA826 diamond plot](assets/diamond_plot.png) |

---

## Signal Processing & Results

The Python pipeline (`analysis/oscillometric_bp.py`) replaces the original spreadsheet cubic-polynomial fit (which left a curved residual baseline) with:
- **Zero-phase 4th-order Butterworth bandpass filter** (`0.5–5.0 Hz`) to isolate arterial pulsations cleanly
- **Beat-by-beat peak-to-peak amplitude extraction** and Gaussian-smoothed oscillometric waveform envelope (OMWE)
- **Maximum Amplitude Algorithm (MAA)**: MAP at peak oscillation amplitude ($A_{\max}$), **Systolic (SBP)** at `0.50 × A_max` (pre-MAP), and **Diastolic (DBP)** at `0.80 × A_max` (post-MAP)

| Subject (N = 3) | Original Manual (Cubic Fit) | Python Bandpass + Envelope | MAP / HR |
| :--- | :--- | :--- | :--- |
| **Subject 1 (SV)** | 116.9 / 61.4 mmHg (DBP SD ±11.7) | **105.7 ± 4.3 / 58.8 ± 0.6 mmHg** | 68.4 mmHg · 64 bpm |
| **Subject 2 (JP)** | 109.3 / 70.0 mmHg (DBP SD ±1.9) | **109.3 ± 2.9 / 69.0 ± 1.9 mmHg** | 79.1 mmHg · 80 bpm |

*Note: Two of Subject 2's trimmed recordings (`JP1`, `JP2`) begin near ~113 mmHg (already above 0.5× of peak amplitude), so their SBP acts as a lower bound compared to `JP3` (which starts at 143 mmHg). Fixed 0.5× / 0.8× ratios are a textbook empirical approximation; commercial monitors use proprietary, clinically calibrated algorithms.*

![Oscillometric bandpass and envelope extraction](assets/oscillations.png)
![Raw cuff deflation curves across all six trials](assets/deflation.png)

---

## Repository Structure

```text
├── firmware/
│   └── pico_pressure_reader.ino   # Raspberry Pi Pico 2 Arduino firmware (1000x oversampling + calibration)
├── gui/
│   └── bp_live_plotter.pde        # Processing real-time mmHg scrolling GUI & keypress logger
├── analysis/
│   └── oscillometric_bp.py        # NumPy/SciPy bandpass detrending & SBP/MAP/DBP extraction
├── data/
│   ├── sv1_deflation.csv          # Calibrated cuff deflation trials (Subject 1, N=3)
│   ├── sv2_deflation.csv
│   ├── sv3_deflation.csv
│   ├── jp1_deflation.csv          # Calibrated cuff deflation trials (Subject 2, N=3)
│   ├── jp2_deflation.csv
│   └── jp3_deflation.csv
└── assets/                        # Prototype photo, schematic, diamond plot, and output figures
```

## Quick Start

```bash
pip install -r requirements.txt

# Run on all 6 recorded deflation trials
python analysis/oscillometric_bp.py

# Regenerate the PNG plots in assets/
python analysis/oscillometric_bp.py --plots

# Run on a custom single-column mmHg recording
python analysis/oscillometric_bp.py data/sv1_deflation.csv
```

## License

MIT — see [LICENSE](LICENSE).
