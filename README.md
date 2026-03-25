# Human Kinematics Analysis

This repository contains a MATLAB project to analyze and discuss the gait kinematics and muscle activations of two pathological subjects (S1 and S2), comparing them with the patterns of healthy subjects.

## Project Description

The codebase performs a complete analysis starting from kinematic data (marker trajectories) and electromyographic (EMG) signals. The processing pipeline is divided into five main steps:

1. **Joint Angles Calculation:** Estimation of hip, knee, and ankle angles (both left and right) based on the spatial positions of markers and anthropometric measurements.
2. **Gait Cycle Identification:** Filtering of the vertical component of the heel marker (e.g., RHEE) and detection of heel strikes to segment the gait cycles.
3. **Gait Characteristics Evaluation:** Extraction of spatio-temporal metrics and quantitative analysis of classic gait parameters.
4. **Joint Angles Variability:** Calculation of the spatial mean trend of the joint angles, their standard deviation, and coefficient of variation (CV) mapped over the normalized gait cycle (0-100%).
5. **Muscle Activations (EMG) Analysis:** Pre-processing of EMG signals (high-pass filtering, notch filter for powerline interference, rectification, and low-pass envelope) and extraction of the mean and variability of muscle activations throughout the gait cycle.

## Repository Structure

- `main.m`: Main script orchestrating the entire processing flow by calling the various functions.
- `analisi_cammino.m`: Analyzes gait cycle metrics.
- `calc_references.m`: Estimates anthropometric variables and joint centers starting from 3D kinematic marker data.
- `calcolo_angoli.m`: Computes the relative joint angle between two adjacent segments (e.g., Pelvis, Femur, Tibia).
- `calcola_variabilita_angoli.m`: Computes inter-trial mean, std dev, and CV of the joint angles.
- `identifica_ciclo_passi.m`: Algorithm identifying key gait events (heel strike) from the post-filtered heel marker trajectories.
- `S1/` and `S2/`: Folders containing the input `.mat` files for the two subjects (`traj` trajectories and `sd_sig` EMG signals for the various trials).

*Note on Folder Structure*: The `main.m` script expects to be located inside a `scripts/` subfolder, as it dynamically computes paths to fetch datasets from a parallel `signals/` folder and save outputs to a `results/` folder. To run the script "out of the box", ensure you organize the folder structure properly or adjust the `main_path` variable directly inside the script.

## System Requirements

- **MATLAB** (tested on recent versions).
- **Signal Processing Toolbox**: Required for the signal filtering steps within the pipeline (functions like `butter`, `filtfilt`, `cheb1ord`, `cheby1`, `iirnotch` are used extensively).

## Usage

1. Clone the repository locally:
   ```bash
   git clone https://github.com/YourUsername/human-kinematics-analysis.git
   ```
2. Open MATLAB and navigate into the repository directory.
3. Make sure the input `.mat` data files inside `S1` and `S2` are placed in the directory structure expected by `main.m`.
4. Run the `main.m` script.
   - *Note*: The saving commands (e.g., `save` or `saveas` functions) inside the script are currently commented out to prevent overwriting existing offline results used for reporting. If you need to re-export the data and plots, uncomment the lines containing `% save(...)` and `% saveas(...)` as needed.
