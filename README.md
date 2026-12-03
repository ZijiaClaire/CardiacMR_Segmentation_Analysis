# Cardiac MR Segmentation and Quantitative Analysis

## Overview

This repository contains a Python-based workflow for Cardiac MR image preparation, myocardial segmentation, segmentation quality control, and quantitative analysis.

The project was originally developed for research involving dog cardiac MR data acquired using a Siemens MRI scanner.

The workflow integrates:

- DICOM-to-NIfTI image conversion
- Image preparation and visualization using ITK-SNAP
- Myocardial segmentation
- Segmentation mask processing and quality control
- Cross-protocol segmentation application
- Quantitative myocardial analysis, including AHA six-segment analysis and extracellular volume (ECV) analysis

## Workflow

### Step 1. DICOM Preparation and NIfTI Conversion

**Script:** `Labeling_ITKSNAP/prepare_ITKready_files.py`

Prepare cardiac MR images for segmentation.

Main operations:

- Read original cardiac MR images in DICOM format.
- Convert DICOM images into NIfTI format.
- Organize converted images for subsequent segmentation.
- Generate a JSON metadata file (`datainfo.json`) containing dataset information and file associations.

**Input:** DICOM image directory

**Output:** Organized NIfTI image directory and `datainfo.json`

### Step 2. Image Visualization and Segmentation Environment

**Script:** `run_itksnap_dls.py`

Prepare the segmentation environment:

- Launch ITK-SNAP for image visualization and segmentation.
- Initialize the ITK-SNAP deep-learning module.
- Load the prepared NIfTI images.

The ITK-SNAP application and deep-learning module can be launched in either order.

### Step 3. Myocardial Segmentation

Perform myocardial segmentation using ITK-SNAP.

Save both of the following outputs:

- Segmentation volumes (`.nii.gz`)
- ITK-SNAP workspace files (`.itksnap`)

These files are used in subsequent segmentation processing and analysis.

### Step 4. Segmentation Processing and Quality Control

**Script:** `Labeling_ITKSNAP/split_validate_segmentations.py`

Process and validate the segmentation results.

Main operations:

- Organize and relocate segmentation results.
- Split 3D segmentation volumes into individual 2D masks.
- Generate 2D myocardium masks (`Mask2D_fromITK_*`).
- Validate myocardial masks using a closed-ring (donut-shaped) geometric criterion.
- Associate validated segmentation masks with their corresponding original DICOM images.
- Update `datainfo.json` with segmentation and image information.

**Output:**
- Individual 2D myocardial segmentation masks
- Validated segmentation results
- Updated dataset metadata

### Step 5. Cross-Protocol Segmentation Application

**Script:** `Labeling_ITKSNAP/apply_segmentations.py`

Apply existing segmentation information to other cardiac MR protocols.

This step extends the segmentation workflow beyond the original image series.

### Step 6. Quantitative Cardiac MR Analysis

#### 6.1 Myocardial AHA Six-Segment Analysis

**Location:** `Analysis/MYO_AHA6/`

Run the main analysis script:

```bash
cd Analysis/MYO_AHA6
./main
```

Perform myocardial analysis based on the six-segment AHA model.

#### 6.2 Extracellular Volume (ECV) Analysis

**Location:** `Analysis/ECV/`

Run the analysis script:

```bash
cd Analysis/ECV
python ECV.py
```

Perform quantitative extracellular volume (ECV) analysis using cardiac MR data.

## Software and Dependencies

The original workflow was developed using Python and a dedicated virtual environment.

Major software and tools include:

- Python
- NumPy
- SciPy
- ITK-SNAP
- ITK-SNAP deep-learning module
- NIfTI image processing tools

Additional Python packages may be required depending on the individual scripts.

The complete dependency list and installation instructions will be documented after reviewing the original source code.

## Data Organization

The original workflow uses separate directories for source DICOM images, converted NIfTI images, segmentation results, and quantitative analysis.

For portability, users should configure their own input and output directories rather than relying on institution-specific paths.

Example directory organization:

```text
data/
├── DICOM/
│   └── subject_001/
│       └── protocol_001/
│
├── NIFTI/
│   └── subject_001/
│       └── protocol_001/
│
└── Segmentation/
    └── subject_001/
        └── protocol_001/
```

## Data Availability and Privacy

Original research images and institutional datasets are not included in this repository.

Users must provide their own appropriately authorized DICOM or NIfTI data.

Please ensure that all image metadata, configuration files, and local file paths are appropriately anonymized before sharing research data or derived results
