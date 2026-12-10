# Respiratory Synchronization and Body–Brain Dynamics in Schizophrenia

## Overview

This repository contains the MATLAB and R code used to preprocess physiological recordings (EEG, ECG, and respiration), derive body–brain measures, estimate transfer entropy, and perform the statistical analyses reported in the study of respiratory synchronization and body–brain dynamics in schizophrenia spectrum disorders.

Supplementary analyses assess whether the behavioral and body–brain findings are sensitive to individual stimulus properties and antipsychotic dosage.

## Related Resources

- **Data repository (Zenodo):** https://doi.org/10.5281/zenodo.20606074

## Repository Structure

- **PreprocessingData.m**: Preprocessing of EEG, ECG, and respiration signals.

- **BodyBrain_TimeSeries_Processing.m**: Extraction of RR intervals, respiratory measures, and EEG band-power time series.

- **TransferEntropy_Analysis.m**: Computation of transfer entropy between heart, respiration, and EEG-derived signals, including cluster-based permutation testing and result export.

- **RespiratorySynchronization_Analysis.m**: Computation and analysis of respiratory synchronization measures, including extraction of individual stimulus respiratory frequency and variability.

- **RespiratorySync_Analysis.R**: Creation of the final respiratory synchronization dataset, sample characteristics, and statistical analyses of behavioral and questionnaire outcomes, including multiple-testing corrections across complementary behavioral indices.

- **BehaviouralAndSurvey_Plotting.R**: Plotting and statistical summaries for behavioral and questionnaire data.

- **BodyBrain_Analysis.R**: Main R script for statistical analyses linking body–brain measures with behavioral outcomes.

- **BodyBrain_Analysis_Functions.R**: Helper functions used by the main and supplementary body–brain analyses.

- **ControlAnalyses_RespiratorySync.R**: Supplementary analyses of individual stimulus properties, stimulus-adjusted behavioral models, and patient-only sensitivity analyses of chlorpromazine-equivalent antipsychotic dosage.

- **ControlAnalyses_BodyBrain.R**: Supplementary stimulus-adjusted analyses of global transfer entropy and its associations with behavioral and questionnaire outcomes, together with patient-only analyses of antipsychotic dosage and selected global transfer-entropy features.

- **Functions/**: Custom MATLAB functions used throughout the preprocessing and analysis pipeline.

## Requirements

The analyses were developed and tested using:

### MATLAB

- MATLAB R2024a
- FieldTrip (tested with version 20250106)
- EEGLAB (tested with version 2022.0)
- ITS Toolbox v2.1

Some scripts may require additional MATLAB toolboxes depending on the analysis being performed.

All custom MATLAB functions developed for this project are included in the `Functions/` directory.

### R

The R scripts specify all required packages at the beginning of each file. Users should install the listed packages before running the analyses.

### Data

The datasets required to reproduce the analyses are available in the associated Zenodo repository.

The supplementary analyses additionally require:

- **Data/chlorpromazine.xlsx**: Participant-level antipsychotic dosage data, with columns `ID` and `CPZ (mg/day)`. Dosage is expressed as chlorpromazine equivalents in milligrams per day. Participant identifiers must match those used in the behavioral and body–brain datasets.

- **Data/Final datasets/RespiratorySync_dataset.csv**: The respiratory synchronization summary dataset, including the additional columns `stimulus_frequency_bpm` and `stimulus_frequency_variability_bpm`.

- **Data/Final datasets/RespSync_FinalDataset.xlsx**: The merged respiratory synchronization and participant/survey dataset, including the same stimulus-property columns.

`stimulus_frequency_bpm` is the mean cycle-by-cycle stimulus respiratory frequency in breaths per minute. `stimulus_frequency_variability_bpm` is the standard deviation of those cycle frequencies, also in breaths per minute. Both measures are calculated from the stimulus phase series and sampling rate by `RespiratorySynchronization_Analysis.m`.

For the social-bias experiment, the same stimulus was used in the healthy-bias and patient-bias conditions within each participant. The corresponding stimulus-property values are therefore expected to be identical across these two conditions.

## Analysis Workflow

Before running the scripts, update the local file paths to match the locations of the code, data, toolboxes, and output folders on your computer.

To reproduce the R statistical analyses using the supplied final datasets, the MATLAB preprocessing and transfer entropy estimation steps do not need to be repeated.

### Behavioral analyses

1. Compute respiratory synchronization measures and stimulus properties (`RespiratorySynchronization_Analysis.m`).
2. Merge the respiratory synchronization data with participant and survey information, save `RespSync_FinalDataset.xlsx`, and perform the main behavioral analyses (`RespiratorySync_Analysis.R`).
3. Generate behavioral and questionnaire plots (`BehaviouralAndSurvey_Plotting.R`).
4. Perform supplementary stimulus-property and antipsychotic-dosage sensitivity analyses (`ControlAnalyses_RespiratorySync.R`).

### Body–brain analyses

1. Physiological signal preprocessing (`PreprocessingData.m`).
2. Extraction of body–brain time series (`BodyBrain_TimeSeries_Processing.m`).
3. Transfer entropy estimation and cluster-based permutation analyses (`TransferEntropy_Analysis.m`).
4. Statistical analyses linking body–brain measures with behavioral outcomes (`BodyBrain_Analysis.R`).
5. Supplementary stimulus-property and antipsychotic-dosage sensitivity analyses (`ControlAnalyses_BodyBrain.R`).

The body–brain R analyses require the merged respiratory synchronization dataset produced by `RespiratorySync_Analysis.R`.

The transfer-entropy comparisons must be performed separately for the high- versus low-predictability conditions and the healthy-bias versus patient-bias conditions, selecting the corresponding input files in `TransferEntropy_Analysis.m`.

The supplementary R scripts display statistical results in the R console.

## Citation

If you use this code, please cite the associated article:

Bubbico F et al. 2026 Predicting others through the body: respiratory synchronization and body–brain dynamics in schizophrenia. Phil. Trans. R. Soc. B 382: 20250564. https://doi.org/10.1098/rstb.2025.0564

If you use the accompanying data, please also cite the Zenodo dataset:
https://doi.org/10.5281/zenodo.20606074

## License

Except where otherwise noted, the code in this repository is Copyright (c) 2026 Francesco Bubbico and is released under the MIT License.

Third-party files retain their original licenses.

## Third-party Code

This repository includes the following third-party MATLAB functions:

### plot_topography.m

Copyright (c) 2020, Víctor Martínez-Cagigal

Distributed under the BSD 3-Clause License.

Licence text: `LICENSES/plot_topography.txt`

Original source:
https://www.mathworks.com/matlabcentral/fileexchange/72729-topographic-eeg-meg-plot

The original copyright notice and license are retained in the source file and in the accompanying license document.

### pan_tompkin.m

Copyright (c) 2018 Hooman Sedghamiz

Distributed under the MIT License.

Licence text: `LICENSES/pan_tompkin.txt`

Original source:
https://www.mathworks.com/matlabcentral/fileexchange/45840-complete-pan-tompkins-implementation-ecg-qrs-detector

The original copyright notice and licence are retained in the source file and in the accompanying licence document.

