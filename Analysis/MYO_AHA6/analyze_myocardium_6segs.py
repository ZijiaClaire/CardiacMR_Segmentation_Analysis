#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
6-segment myocardium analysis
Inputs:
    DICOM_DIR : folder with the DICOM series (short-axis volume)
    MASK_NIFTI: mask in NIfTI (0=background, 1=myocardium, 2=insertion #1, 3=insertion #2)
Outputs:
    myocardium_6seg.nii.gz   -> labelmap with values 1...6
    segment_means.csv        -> mean intensity per segment
    preview_6seg.png         -> optional visual preview (axial slice)
"""

import os
import sys
sys.path.append('/path_to_your_data/MYO_AHA6')
import json
import SimpleITK as sitk
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from utils import *

pm = '\u00B1'  #plus-minus symbol

#%% configure files
flag_preprocessed = 1  #0-> use the original dicom image; 1-> use pre-processed (interpolation) image
flag_maskinterp = 1  #1-> use the seg. mask obtained by interpolation 

flag_save_data = 0  #0->DO NOT SAVE; 1->SAVE
flag_save_plot = 0

#=========== configure patient-name and protocol =============
patient = 'patient_name'
protocol = 'protocol_name'
id_slice = 8
#=============================================================

jfile = f'/path_to_your_data/labels_itksnap/data_info/{patient}/{protocol}.json'
with open(jfile,'r') as f:
    config_files = json.load(f)
rootpath = config_files['PATH_TO_SAVE']

if not flag_preprocessed:
    print('Use the original dicom image.')
    image_info = f"{rootpath}/files_info.csv"
else:
    print('Use the interpolated dicom image.')
    image_info = f"{rootpath}/files_info_interp.csv"
ls_files = []
with open(image_info, 'r') as f:
    for line in f:
        if line.startswith('/extra_information_in_your_data_path/'):   #get rid of the header line
            ls_files.append(line.split(',')[0])

DICOM_DIR = ls_files[id_slice]     #original DICOM slice
slice_name = DICOM_DIR.split('/')[-1].split('.')[0]
if not flag_preprocessed:
    print('Use the mask without interpolation.')
    MASK_NIFTI = f"{rootpath}/no_interp/masks/{slice_name}.nii.gz"   # myocardium binary mask NIfTI
    
else:
    print('Use the mask with interpolation.')
    if not flag_maskinterp:
        print('Use the segmentation obtained based on interpolated image.')
        MASK_NIFTI = f"{rootpath}/masks/{slice_name}.nii.gz"   # myocardium binary mask NIfTI
    else:
        print('Use the segmentation obtained by interpolation.')
        MASK_NIFTI = f"{rootpath}/masks_interp/{slice_name}.nii.gz"   # myocardium binary mask NIfTI
    

if not flag_preprocessed:
    OUTPUT_DIR = f"{rootpath}/no_interp/{slice_name}"
else:
    OUTPUT_DIR = f"{rootpath}/{slice_name}"
if not os.path.exists(OUTPUT_DIR):
    print('create a data path')
    os.makedirs(OUTPUT_DIR)

#=============== file names to save ==================
OUTPUT_PREFIX = "myoAHA6"
seg_img_out = f"{OUTPUT_DIR}/{OUTPUT_PREFIX}.nii.gz"
seg_data_out = f"{OUTPUT_DIR}/{OUTPUT_PREFIX}_data.csv"
plots_out = f"{OUTPUT_DIR}/plots.png"

    
#%%
if __name__ == "__main__":
    # read files
    if not os.path.exists(MASK_NIFTI):
        raise FileNotFoundError(MASK_NIFTI)
        
    print("Reading myocardium mask...")
    mask = sitk.ReadImage(MASK_NIFTI)
    print("Reading DICOM...")
    img = sitk.ReadImage(DICOM_DIR)
    
    # assure image and mask have the same grids
    # notes: for spacing, only check dx and dy; dz read from nested DICOM header may not be correct
    if (img.GetSize() != mask.GetSize()): #or (img.GetSpacing()[:2] != mask.GetSpacing()[:2]):
        raise ValueError("Original image and mask have different grids!")        

    # read insertion points in indices
    pts1 = get_points_index(mask,'insertion1')
    pts2 = get_points_index(mask,'insertion2')
    # convert points indices to physical unit (mm)
    pts1_phys = convert_points_index2world(pts1,mask)
    pts2_phys = convert_points_index2world(pts2,mask)

    # compute centroid of myocardium (physical coords)
    centroid_idx, centroid_phys = compute_centroid_mask(mask,'myocardium')
    print("Centroid (index):", centroid_idx, " Centroid (phys mm):", centroid_phys)
    centroid_idx_pts1, centroid_phys_pts1 = compute_centroid_mask(mask,'insertion1')
    centroid_idx_pts2, centroid_phys_pts2 = compute_centroid_mask(mask,'insertion2')

    # compute their angles (0..360) relative to centroid    
    angles = []
    angles.append(angle_deg_from_center(centroid_phys, centroid_phys_pts1))
    angles.append(angle_deg_from_center(centroid_phys, centroid_phys_pts2))
    print("Insertion point angles (deg):", angles)

    # order: choose anterior point as starting angle.
    theta0 = angles[0]
    insertion_angles = (theta0, angles[1])

    # assign segments
    print("Creating 6-segment labelmap...")
    seg_img = assign_segments(mask, centroid_phys, insertion_angles, n_segments=6)

    # combine seg only where myocardium present (keep other voxels 0)
    seg_arr = sitk.GetArrayFromImage(seg_img)
    mask_arr = sitk.GetArrayFromImage(mask)
    seg_arr[mask_arr == 0] = 0
    seg_img = sitk.GetImageFromArray(seg_arr)
    seg_img.CopyInformation(mask)

    # =============== CALCULATIONS =================
    print("Computing mean intensities per segment...")
    seg_val = compute_segment_mean(seg_img, img, n_segments=6)
    seg_means = []
    for item in seg_val:
        seg_means.append(item[:4])
    #df = pd.DataFrame(seg_means, columns=["segment","mean",f"{pm} std","voxel_count"])
    #df = pd.DataFrame(seg_means, columns=["segment","mean",f"{pm} std"])
    df = pd.DataFrame(seg_means, columns=["segment","mean",f"{pm}std","COV(%)"])
    print(df)

    # ============ save image & data =============
    if flag_save_data:
        sitk.WriteImage(seg_img, seg_img_out)
        print("Saved segment labelmap:", seg_img_out)
    
        df.to_csv(seg_data_out, index=False)
        print("Saved segment means:", seg_data_out)
    else:
        print('Finish without saving data.')


#%% plot version-2 (CURRENT!)
ROI_phys = 250.0  #in mm

offset = int(round(0.5*ROI_phys/img.GetSpacing()[0]))
centroid = [int(round(c)) for c in centroid_idx]    #order is: x,y,z

img_arr = sitk.GetArrayFromImage(img)[0]
img_clip = img_arr[(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]

mask_arr = sitk.GetArrayFromImage(mask)[0]
mask_arr[mask_arr==2] = 1     #keep only the contour; exclude insertion points
mask_arr[mask_arr==3] = 1
mask_clip = mask_arr[(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]

seg_clip = seg_arr[0,(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]

#****************** START PLOTS *******************#
fig, ax = plt.subplots(1,2,figsize=(10,6),constrained_layout=True)

#=========== plots the overlay of dicom with contour =============
im=ax[0].imshow(img_clip, vmin=0.0,vmax=180.0)

contour_image = sitk.GetArrayFromImage(sitk.BinaryContour(sitk.GetImageFromArray(mask_clip), fullyConnected=True))
#contour_itk = smooth_mask_and_get_contour(sitk.GetImageFromArray(mask_clip),sigma_gaussian=2.0,linewidth_pix=8)
#contour_image = sitk.GetArrayFromImage(contour_itk)

#---------------------------------------------------------------# 
# make the masked area (i.e. the background) transparent,
# so that the original image under the masked area is displayed
#---------------------------------------------------------------#
mask_overlay = np.ma.masked_where(contour_image==0, contour_image)  #mask the background
cmap_contour = plt.get_cmap('tab10', 7)
ct = ax[0].imshow(mask_overlay, cmap='Blues_r', alpha=1, vmin=0, vmax=1)
ax[0].axis('off')


#=========== plot 6-segment with (cov) ============
seg_cov = np.zeros_like(seg_clip,dtype=float)
tick_val = []
for s in seg_means:
    seg_cov[seg_clip==s[0]] = s[3] 
    tick_val.append(s[3])

window_c = 200.0
window_l = 100.0
ax[1].imshow(img_clip,cmap='gray',alpha=0.5,vmin=max(0.0,window_c-window_l),vmax=min(img_clip.max(),window_c+window_l))
mask_overlay = np.ma.masked_where(seg_cov==0, seg_cov)  #mask the background
seg=ax[1].imshow(mask_overlay,cmap='Blues_r',vmin=min(tick_val),vmax=max(tick_val))

#plot background box (a wide line) for the colorbar
if not flag_preprocessed:
    ax[1].plot([105,105],[18, 100],linewidth=70,color="black",alpha=0.5)
else:
    ax[1].plot([211,211],[40, 200],linewidth=70,color="black",alpha=0.5)

cbar = fig.colorbar(seg, ax=ax[1], orientation='vertical', pad=-0.2, shrink=0.7)
cbar.ax.tick_params(colors='yellow',labelsize=12)
cbar.set_label('COV (%)',color='yellow',fontsize=15,labelpad=10)

"""
im_size_pix = (img_clip.shape[0],img_clip.shape[1])
offset_pix = 5
cbar_pos = cbar.ax.get_position()
bg_pos = [cbar_pos.bounds[0]*im_size_pix[0],
          (cbar_pos.bounds[0]+cbar_pos.bounds[2])*im_size_pix[0],
          cbar_pos.bounds[1]*im_size_pix[1],
          (cbar_pos.bounds[1]+cbar_pos.bounds[3])*im_size_pix[1]]
"""
"""
bg_x = cbar_pos.bounds[0]*im_size_pix[0]
#bg_y = [cbar_pos.bounds[1]*im_size_pix[1],(cbar_pos.bounds[1]+cbar_pos.bounds[3])*im_size_pix[1]]
bg_y = [cbar_pos.bounds[1]*im_size_pix[1],(cbar_pos.bounds[1]+cbar_pos.height)*im_size_pix[1]]
ax[1].plot([bg_x-offset_pix,bg_x-offset_pix],[bg_y[0]-offset_pix,bg_y[1]+offset_pix],linewidth=70,color="black",alpha=0.5)
"""

ax[1].axis('off')
 
#plt.tight_layout()

if flag_save_plot:
    print('Save plots.')
    plt.savefig(plots_out, dpi=300, bbox_inches='tight')
else:
    print('Finish without saving figures.')

plt.show()

#****************** END PLOTS *******************#
