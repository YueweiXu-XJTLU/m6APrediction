# m6APrediction - Predicting m6A Sites Status with Machine Learning Model

## Purpose

**Predicting N6-methyladenosine (m6A) sites** from sequence-level and transcript-level features using a trained machine-learning model (Random Forest).

---

## Overview

`m6APrediction` provides two exported helpers:

- `prediction_multiple()` — batch-samples prediction on a data frame of features.
- `prediction_single()` — single-sample prediction from scalar features.

Both return the **positive-class probability** and a **binary status** **(“Positive” / “Negative”)**.  

> Note: An internal helper - `dna_encoding()` is not exported by design, but basic information of the function is still available through `?dna_encoding`.

---

## Installation

You can install the package from GitHub with either `devtools`, `remotes`, or local package archive.

```R
# Use remotes
install.packages("remotes")
remotes::install_github("YueweiXu-XJTLU/m6APrediction")

# Use devtools
install.packages("devtools")
devtools::install_github("YueweiXu-XJTLU/m6APrediction")

# Use local package archive (tar.gz)
install.packages("m6APrediction_1.0.0.tar.gz", repos = NULL, type = "source")
```
>  Note:
>
> 
>
> - System requirements: R (>= 3.5.0)
> - The package imports randomForest

---

## Quick start

1. Batch-samples prediction with `prediction_multiple()`: 

   ```R
   library(m6APrediction)
   
   # Load a trained model and an example feature table bundled with the package
   rf_fit <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
   feature_df <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
   
   # Run batched samples prediction
   results <- prediction_multiple(rf_fit, feature_df, positive_threshold = 0.5)
   
   # Inspect the first rows
   head(results)
   ```

   

2. Single-sample prediction with `prediction_single()`: 

   ```R
   library(m6APrediction)
      
   # Load a trained model bundled with the package
   rf_fit <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
      
   # Run single sample prediction
   results <- prediction_single(
     ml_fit                     = rf_fit,
     gc_content                 = 0.50,
     RNA_type                   = "mRNA",
     RNA_region                 = "CDS",
     exon_length                = 10,
     distance_to_junction       = 8,
     evolutionary_conservation  = 0.5,
     DNA_5mer                   = "GGACA",
     positive_threshold         = 0.5
   )
      
   # Inspect the named vector
   results
   ```

   

---

## Model performance (ROC/PRC)

Two plots are provided to demonstrate the robustness of the Random Forest classifier trained for m6A site prediction: ROC (left) and PRC (right).

<img src="inst/img/curves.png"> 

The model achieves an **AUC ROC at 0.88** and **AUC PRC at 0.70**, indicating that the model could reliably distinguishes m6A-positive from m6A-negative sites with high confidence across well selected probability thresholds.

---

## License

MIT © Yuewei Xu

---

## Citation

If you use this package in articles, please cite:

`Yuewei Xu. (2025)  m6APrediction - Predicting m6A Sites Status with Machine Learning Model. GitHub: YueweiXu-XJTLU/m6APrediction`

---

## Contact

Issues and feature requests: https://github.com/YueweiXu-XJTLU/m6APrediction/issues￼

