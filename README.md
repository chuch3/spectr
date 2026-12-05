<div align="center">

# spectr 

![logo](img/tempura.png) 

This project analyzes the ESP-Fi HAR dataset using amplitude CSI from ESP32 packets. It covers raw packet parsing, signal quality checks, preprocessing, trial-level feature extraction, and spectral analysis for seven human activities.

</div>

## Dataset

| Item | Value |
|---|---|
| Environment | Office, `EnvironmentNo.2` |
| Trials | 560, 80 per activity |
| Activities | 7 |
| Participants | 8 |
| Subcarriers | 52 |
| Packets per trial | 950 |


## Data paths 

Raw files are under:

```text
dataset/ESP-Fi_dataset/EnvironmentNo.2（Office）/csv/
```

File names follow:

```text
scenario-participant-activity-trial.csv
```


| Part | Meaning |
|---|---|
| `scenario` | Environment ID. `2` is Office. |
| `participant` | Participant ID, `1` to `8`. |
| `activity` | Activity ID, `1` to `7`. |
| `trial` | Trial number. |


Activity IDs: `1` run, `2` walk, `3` jump, `4` squat, `5` arm_wave, `6` turn, `7` fall.

Each CSV row is one CSI packet. The `data` field contains 104 I/Q values. The parser converts them to 52 amplitude values.

## Project layout

```text
.
├── dataset/
│   ├── ESP-Fi_dataset/        raw CSV packets
│   └── manifest.csv           file manifest and labels
├── src/
│   ├── dataset.R              raw CSV to amplitude data
│   ├── preprocess.R           quality checks, filtering, features
│   ├── spectral.R             PSD, band ratios, spectrograms
│   ├── install.R              package installation helper
│   └── output/                generated RDS files and plots
├── uvr.toml
└── README.md
```

> The project layout is still in progress as new analysis is added from contributions.

### TODO

- [x] Briefly describe the dataset and its context, including the type of data collected, observations, variables/features, and measurement characteristics.  

- [x] Data loading

- Preprocessing: 
    - [x] Data validation
    - [x] Dropout/saturated signals check
        - <10%, maintain hardware glitches

    - [x] \[DEEMED USELESS\] Resampled to a uniform 100 Hz grid
        - Fixing jitter and occasional dropouts
        - 100 Hz (a 10ms interval) is a widely adopted standard in WiFi HAR research as
        it is fast enough to capture human motion, but not so fast that it wastes bandwidth.
        - 100 Hz sampling rate satisfies Nyquist criterion, captures essential dynamics 
        without aliasing.
        - State in your methodology that the dataset's fixed-length time series (950 steps per trial) provides the uniform temporal grid required for computing features like mean absolute difference and autocorrelation, which would be biased if computed on raw, irregularly spaced packets.

    - [x] Check if the resampled is good to the other pipelines
        - NOPE, cause major negative MAD, removing lots of data 

    - [x] Local (median + MAD) Hampel filtering outliers
        - since hampel is pointless for lower outliers rate and the flagged outliers
        aren't isolated signal spikes
        
    - [x] Window descriptive statistics
        - 1s (100 samples) 50% overlap (50 stride)

    - [x] Static background subtraction ****
        - Acts as a normalization that handles global offset / trial-wide 
        (per trial per subcarrier) baseline removal before windowing by separating static 
        environment from dynamic motion. 

    - [x] \[DEEMED HARMFUL\] Smoothing  *****
        - Mild Savitzky–Golay for smoothing jitter while maintaining peak shapes
        - Low-degree polynomial over a sliding window, preserves the shape of peaks 
        better than a moving average
        - Based on past IEEE paper, the amplitude is robust against filter so we 
        just use a smoothing filter to reduce high-frequency jitter to better 
        analyze the shape

    - [ ] Normalization for modeling of course
    - [ ] CSI Scaling 

- EDA: 
    - [ ] Lag-1 autocorrelation / autoregressive models
    - [x] Trial level features, 
    - [x] class activity balance

- Feature Extraction: 
    - [x] Spectral analysis 
        - 0.1-0.2 cycles/sample band power

- Feature Reduction:
    - [ ] Feature reduction: Subcarrier redundancy  
         - PC1 explain 91%
         - PCA to 3-8 after per-trial normalization
    - [ ] Cross subcarrier correlation

- Descriptive:
    - [x] Per-window mean, median, variance, skewness, and kurtosis of amplitude. 
    - [ ] Distribution of trial lengths and class balance across the seven activities. 
    - [ ] Domain-specific indicator, subcarrier correlation matrix—highly correlated subcarriers may be redundant, while weakly correlated ones may carry motion-specific information. 

    - [ ] Compute RSSI variance as coarse proxy for signal disturbance, 
    since RSSI is available alongside CSI metadata 

### Dataset Requirements

- Dataset Requirements: 
    - Raw/semi-raw with documentation 
    - Small enough to fit in R's tight hole
    - Raw packet-level or frame-level data where packet loss is meaningful.
    - Time-series or raw signal data, not only feature matrix
    - Feature extraction for hypo testing
    - Regressions analysis, logit linearity checks and decision boundaries

### Dataset Chosen

- ESP-Fi HAR
    - Subset of scenarios first, then include all of it.  
    - Larger (7x4x8 features space, 7 activities (walking, running, falling, jumping, squatting, arm swinging, turning), blah blah
    - Comparison of activites so can yap 50-60 pages with ANOVA or pairwise t-tests
    - Have github docmentation
    - Need to convert .mat format to .csv for analysis
    - Raw noise, raw dick, packet-level

