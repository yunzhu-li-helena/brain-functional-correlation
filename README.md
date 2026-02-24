# brain-functional-correlation
Implementation of various methods for correlation calculation for functional brain connectivity analysis in R.

This repository contains R code for computing and evaluating brain functional connectivity (region–region correlation) using two approaches:

1. **Traditional correlation** (baseline methods)
2. **ACAT-based aggregation** (Aggregated Cauchy Association Test) to combine correlation evidence in a way that can improve signal detection in noisy time-series settings.
---

## Repository Structure

### `ACAT/`
Implements correlation aggregation using **ACAT**. Each subfolder corresponds to a specific weighting/thresholding strategy used before/while aggregating correlation evidence.

- **`No Threshold/`**  
  ACAT aggregation without soft thresholding.

- **`With Distance kNN/`**  
  ACAT aggregation with **distance-based k-nearest-neighbors (kNN)** weighting/selection.

- **`With Soft Thresholding/`**  
  ACAT aggregation with **soft thresholding**.

Each subfolder contains scripts to:
- compute correlation/association statistics for ROI pairs,
- apply the folder’s specific weighting/thresholding rule,
- aggregate evidence using ACAT,
- output summary results for evaluation/comparison.

---

### `Traditional Correlation/`
Contains baseline correlation workflows (e.g., Pearson/Spearman or other traditional connectivity estimates), organized into subfolders for specific tests or experimental conditions.

- **`No Thresholding/`**  
  Traditional correlation measures without thresholding, including both test and retest scripts.

- **`With Thresholding/`**  
  Traditional correlation measures with thresholding, including both test and retest scripts.
---

## How to Run (Typical Workflow)
These scripts are designed to be executed on a **high-performance computing (HPC) / supercomputing environment** rather than a local machine.  
The analyses use high-resolution fMRI time-series data from the **Human Connectome Project (HCP)**, and both memory usage and runtime are too large for typical personal computers.
