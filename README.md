# Cardiac MR Image Segmentation and Analysis

A collection of Python-based workflows for cardiac MR image preparation, segmentation post-processing, and quantitative analysis.

This repository brings together tools for preparing medical images for manual segmentation, processing segmentation masks, performing regional myocardial analysis, and calculating extracellular volume (ECV) maps from pre- and post-contrast T1-weighted images.

The code is intended to demonstrate practical medical image processing and scientific programming workflows. It is provided as a research-oriented code collection, not as a clinically validated or production-ready software package.

## Repository Structure

```text
CardiacMR_Segmentation_Analysis/
│
├── Labeling_ITKSNAP/
│   ├── prepare_ITKready_files.py
│   ├── split_validate_segmentations.py
│   ├── apply_segmentations.py
│   └── raw2nifti.m
│
├── Analysis/
│   ├── MYO_AHA6/
│   │   ├── main.py
│   │   ├── utils.py
│   │   ├── main_analyze_myocardium.py
│   │   └── analyze_myocardium_6segs.py
│   │
│   └── ECV/
│       ├── ECV.py
│       └── utils.py
│
└── README.md
```

### Main Components

| Component | Description |
|---|---|
| `Labeling_ITKSNAP` | DICOM-to-NIfTI preparation, segmentation organization, and basic mask validation for ITK-SNAP workflows. |
| `Analysis/MYO_AHA6` | Geometric myocardial segmentation into circumferential AHA regions and calculation of regional image intensity statistics. |
| `Analysis/ECV` | Slice matching, blood-pool ROI selection, and pixel-wise ECV map calculation using pre- and post-contrast T1 images and hematocrit values. |


## 1. Image Preparation and Segmentation

The `Labeling_ITKSNAP` module prepares image data for manual segmentation using ITK-SNAP.

Main operations include:

- Converting DICOM images into NIfTI files.
- Organizing converted images and associated metadata.
- Preparing image volumes for manual segmentation.
- Splitting segmented volumes into individual slices.
- Performing basic segmentation mask checks, including connected-component and contour-hole checks.
- Matching existing segmentation masks to another image protocol based on slice position.

### Main Scripts

- `prepare_ITKready_files.py`: prepares DICOM data and converts image slices into a NIfTI volume.
- `split_validate_segmentations.py`: organizes segmentation files, splits segmentation volumes into slices, and performs basic mask validation.
- `apply_segmentations.py`: transfers existing segmentation masks to another dataset by matching slice positions.
- `raw2nifti.m`: MATLAB utility for converting supported raw-data structures into NIfTI files.

Manual segmentation is performed externally using ITK-SNAP.

## 2. Myocardial AHA Segment Analysis

The `Analysis/MYO_AHA6` module performs geometric myocardial segmentation based on a manually labeled myocardial mask and two insertion-point annotations.

The main workflow includes:

1. Loading the original image and corresponding segmentation mask.
2. Identifying the myocardial region and insertion points.
3. Calculating the myocardial centroid and insertion-point angles.
4. Dividing the myocardium into circumferential regions.
5. Calculating regional image intensity statistics.
6. Generating segmentation labelmaps and visualization plots.

The input mask uses the following label convention:

| Label | Meaning |
|---|---|
| 0 | Background |
| 1 | Myocardium |
| 2 | Insertion point 1 |
| 3 | Insertion point 2 |

The analysis script supports a user-specified number of segments. The default use case is six circumferential segments.

### Main Script

`Analysis/MYO_AHA6/main.py`

Expected outputs are saved under the input data root in:

```text
results/
└── myoAHA-<number_of_segments>/
    ├── AHAseg_*.nii.gz
    ├── data_*.csv
    └── plots_*.png
```

Saving the labelmaps and CSV files, as well as saving plots, depends on the user's interactive selection.

## 3. Extracellular Volume (ECV) Analysis

The `Analysis/ECV` module calculates pixel-wise ECV maps using pre-contrast and post-contrast T1-weighted images and hematocrit values.

The workflow includes:

1. Loading pre-contrast and post-contrast DICOM metadata.
2. Matching corresponding slices based on their physical Z positions.
3. Reading the matched T1 images.
4. Selecting a blood-pool ROI interactively.
5. Calculating mean blood-pool T1 values.
6. Calculating pixel-wise ECV values.
7. Saving ECV visualization plots.

The calculation uses the pre- and post-contrast T1 values together with the corresponding hematocrit inputs.

The script expects DICOM metadata containing per-frame functional group information for slice-position extraction.

### Main Script

`Analysis/ECV/ECV.py`

Output plots are saved under:

```text
results/
└── ECV/
    └── ECVplot_*.png
```

## Requirements

The Python workflows use the following packages:

- Python 3
- NumPy
- pandas
- Matplotlib
- SimpleITK
- pydicom
- scikit-image
- SciPy

Install the Python dependencies using pip:

```bash
pip install numpy pandas matplotlib SimpleITK pydicom scikit-image scipy
```

Additional software:

- ITK-SNAP for manual image segmentation.
- MATLAB for running `raw2nifti.m`.

The repository does not currently include a pinned dependency file. Package versions may need to be adjusted according to the local Python environment.


### Image Preparation

Before running `prepare_ITKready_files.py`, configure the output root directory in the script and ensure the patient/protocol output-path configuration is valid.

Then run:

```bash
cd Labeling_ITKSNAP
python prepare_ITKready_files.py
```

The script prompts for the input DICOM directory.

After manual segmentation in ITK-SNAP, run:

```bash
python split_validate_segmentations.py
```

Follow the prompts to provide the segmentation directory and its associated `datainfo.json` file.

To transfer existing segmentations to another protocol:

```bash
python apply_segmentations.py
```

Provide the JSON metadata files for the manually segmented dataset and the target dataset when prompted.

### Myocardial AHA Analysis

Run:

```bash
cd Analysis/MYO_AHA6
python main.py
```

The script interactively requests:

- Number of AHA segments.
- Whether to save the analysis results.
- ROI radius for visualization.
- Path to the corresponding `datainfo.json` file.

The JSON metadata must contain the valid segmentation-slice paths and corresponding original-image paths.

### ECV Analysis

Run:

```bash
cd Analysis/ECV
python ECV.py
```

The script interactively requests:

- Pre-contrast hematocrit value.
- Post-contrast hematocrit value.
- JSON metadata file for post-contrast data.
- JSON metadata file for pre-contrast data.

The script then matches slices by physical Z position and prompts the user to select a blood-pool ROI for each matched slice.

## Input Data and Metadata

The workflows operate on medical image data and associated metadata, including:

- DICOM image files.
- NIfTI image volumes and segmentation masks.
- JSON metadata files generated during image preparation and segmentation processing.
- Hematocrit values for ECV calculation.

The segmentation and analysis workflows depend on consistent correspondence between image slices, segmentation masks, and their spatial information.

The expected JSON metadata structure and image organization are determined by the individual scripts. Users should inspect the relevant script and metadata fields before applying the workflows to a new dataset.

## Limitations

- The workflows were developed for research-oriented image processing tasks and may require adaptation for different datasets and acquisition protocols.
- Manual segmentation is performed externally using ITK-SNAP.
- Image matching and processing depend on the availability and consistency of DICOM metadata.
- The segmentation validation routines perform basic geometric checks and do not replace expert review.
- The analysis methods and outputs have not been presented here as clinically validated measurements.

## Data Privacy

No patient data or private imaging datasets are included in this repository.


