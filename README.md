# MTM-3m: Annual Mangrove Mapping Workflow

This repository contains the code used to produce annual 3 m land cover maps and estimate mangrove area at seven coastal sites in Indonesia, Vietnam, and the Philippines from 2018 to 2025.

We trained annual random forest models using 40 predictors derived from PlanetScope time series, Sentinel-2 SWIR1 reflectance, and FABDEM elevation. Each model estimated pixel-level probabilities for six land cover classes: mangrove, terrestrial vegetation, cropland, built-up and bare land, deep water, and shallow water. We applied a hidden Markov model (HMM) to the annual class probabilities to produce the final maps. We trained separate models for Bali, Hung Yen, and Taklong and applied the Bali-trained models to Banda Aceh.

## Repository structure

| Path | Purpose |
|---|---|
| `input/PlanetScope_download.py` | Download PlanetScope imagery |
| `input/main_process/` | Preprocess imagery, derive time-series predictors, train and apply classification models, and run HMM post-processing |
| `input/training_reference/` | Generate and screen candidate training points, prepare materials for visual interpretation, evaluate map accuracy, and estimate class areas |

## Workflow

All script paths below are relative to `input/`.

1. **Prepare imagery and time-series predictors.** Download imagery with `PlanetScope_download.py`. In `main_process/`, run `01_img_process.R`, `02_make_chunks.R`, and `03_get_features.R` in order to preprocess the imagery, divide the study area into processing chunks, and derive annual predictors.

2. **Prepare training samples.** In `training_reference/`, run `01_generate_random_points.R` and `02_split_points_by_site.R` to generate candidate points and group them by site. Use `03_filter_stable_points.R` to identify points with stable time series and `04_prepare_labeling_data.R` to prepare the visual interpretation materials. After manually assigning land cover labels, run `05_create_training_classes.R` to create the training files for each class.

3. **Train and apply the annual models.** Run `main_process/04_make_rf.R` to train the random forest models using the labeled samples and annual predictors. Run `main_process/05_fit_model.R` to generate pixel-level class probabilities for the target region and year.

4. **Generate the final annual maps.** Once the class probability rasters are available for all years, run `main_process/06_HMM.R`. The script reads the annual probability rasters (`01_prob_all_classes_YYYY.tif`) and writes the final land cover maps (`02_hmm_map_YYYY.tif`).

5. **Assess accuracy and estimate area.** Run `training_reference/06_evaluate_accuracy_area.R` using the final maps and independently labeled validation samples. The validation workbook must contain a `labeling` worksheet with the columns `reference_id`, `year`, `predicted_class`, and `reference_class`. The script writes Excel workbooks containing confusion matrices and annual error-adjusted area estimates.

## Before running the scripts

- To download PlanetScope imagery, prepare a Planet API key and a boundary file for the area of interest.
- Update the input and output paths, study site, and analysis years in `main_process/PLCM_Parameters.json` and the relevant scripts. Some scripts contain absolute paths from the original computing environment or default to a specific site and year.
- Prepare the Sentinel-2 SWIR1 and FABDEM elevation inputs and specify their file paths in the model training and prediction scripts.
