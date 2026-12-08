#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
main script for myocardium analysis
Inputs:
    DICOM_DIR : folder with the DICOM series (short-axis volume)
    MASK_NIFTI: mask in NIfTI (0=background, 1=myocardium, 2=insertion #1, 3=insertion #2)
Outputs:
    myocardium_6seg.nii.gz   -> labelmap with values 1...6
    segment_means.csv        -> mean intensity per segment
    preview_6seg.png         -> optional visual preview (axial slice)
"""

import os
import json
import SimpleITK as sitk
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
#from .utils import *
from utils import *

pm = '\u00B1'  #plus-minus symbol

def create_AHA_segments(fn_MASK: str, Nseg: int):
    # read myocardium mask
    mask = sitk.ReadImage(fn_MASK)
    
    # read insertion points in indices
    pts1 = get_points_index(mask,'insertion1')
    pts2 = get_points_index(mask,'insertion2')
    # convert points indices to physical unit (mm)
    pts1_phys = convert_points_index2world(pts1,mask)
    pts2_phys = convert_points_index2world(pts2,mask)

    # compute the centroids of myocardium & insertions in (x,y,z)
    centroid_idx, centroid_phys = compute_centroid_mask(mask,'myocardium')
    print("Centroid (index):", centroid_idx, "\nCentroid (phys mm):", centroid_phys)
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
    print("Creating AHA-segment labelmap...")
    seg_img = assign_segments(mask, centroid_idx, insertion_angles, n_segments=Nseg)

    # combine seg only where myocardium present (keep other voxels 0)
    seg_arr = sitk.GetArrayFromImage(seg_img)
    mask_arr = sitk.GetArrayFromImage(mask)
    seg_arr[mask_arr == 0] = 0
    #plots_test(seg_arr[0])
    
    seg_img = sitk.GetImageFromArray(seg_arr)
    seg_img.CopyInformation(mask)

    return seg_img, centroid_idx


#%%
if __name__ == "__main__":
    
    print("Provide the number of AHA segments for analysis and whether to save the results:")
    Nseg, flag_save_data, ROI_phys = get_args_cli()
    flag_save_plot = flag_save_data

    print("Provide data information by entering the full path of a JSON file:")
    fn_json = get_json_cli()
    with open(fn_json, 'r') as f:
        datainfo = json.load(f)

    patient = datainfo["Patient"]
    protocol = datainfo["Protocol"]
    data_dir = datainfo["Rootpath_data2save"]
    ls_mask = datainfo["Valid_segmentation_slices"]     #data path of the segmentation masks
    ls_org = datainfo["Valid_original_slices"]          #data path of the original images

    OUTPUT_DIR = os.path.join(data_dir,"results",f"myoAHA-{Nseg}")
    os.makedirs(OUTPUT_DIR,exist_ok=True)
    
    for file_id in range(len(ls_mask)):
    
        # ============ configure file names ==============
        MASK_NIFTI = ls_mask[file_id]        
        if not os.path.exists(MASK_NIFTI):
            raise FileNotFoundError(MASK_NIFTI)
            
        IM_ORIGINAL = ls_org[file_id]
        if not os.path.exists(IM_ORIGINAL):
            raise FileNotFoundError(IM_ORIGINAL)
        
        slice_cur = IM_ORIGINAL.rsplit('/',1)[1].split('.')[0]
        seg_img_out = f"{OUTPUT_DIR}/AHAseg_{slice_cur}.nii.gz"
        seg_data_out = f"{OUTPUT_DIR}/data_{slice_cur}.csv"
        plots_out = f"{OUTPUT_DIR}/plots_{slice_cur}.png"
        
        # read images
        print("Reading myocardium mask...")
        mask = sitk.ReadImage(MASK_NIFTI)
        print("Reading oritinal image...")
        img = sitk.ReadImage(IM_ORIGINAL)            
    
        # assure image and mask have the same grids
        if (img.GetSize() != mask.GetSize()): #or (img.GetSpacing()[:2] != mask.GetSpacing()[:2]):
            raise ValueError("Original image and mask have different grids!")        

        # ============ create AHA segmentations =============
        seg_img, centroid_idx = create_AHA_segments(MASK_NIFTI,Nseg)
    
        # =============== CALCULATIONS =================
        print("Computing mean intensities per segment...")
        seg_val = compute_segment_mean(seg_img, img, n_segments=Nseg)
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
            print("Saved segment data:", seg_data_out)
        else:
            print('Finish without saving data.')


        # ================== PLOTS ====================
        offset = int(round(0.5*ROI_phys/img.GetSpacing()[0]))
        centroid = [int(round(c)) for c in centroid_idx]    #order is: x,y,z
        
        #************ Prepare: original image, contours ****************#
        # Clip the original image
        img_arr = sitk.GetArrayFromImage(img)[0]
        img_clip = img_arr[(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]
        #plots_test(img_clip)
        
        # Clip the mask
        mask_arr = sitk.GetArrayFromImage(mask)[0]
        mask_arr[mask_arr==2] = 1     #keep only the contour; exclude insertion points
        mask_arr[mask_arr==3] = 1
        mask_clip = mask_arr[(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]
        #plots_test(mask_clip)
        
        # Extract contours from the mask & make the backgrounod transparent for overlay purpose
        contour_image = sitk.GetArrayFromImage(sitk.BinaryContour(sitk.GetImageFromArray(mask_clip), fullyConnected=True))
        #contour_itk = smooth_mask_and_get_contour(sitk.GetImageFromArray(mask_clip),sigma_gaussian=2.0,linewidth_pix=8)
        #contour_image = sitk.GetArrayFromImage(contour_itk)
        #plots_test(contour_image)
        #---------------------------------------------------------------# 
        # make the masked area (i.e. the background) transparent,
        # so that the original image under the masked area is displayed
        #---------------------------------------------------------------#
        contour_overlay = np.ma.masked_where(contour_image==0, contour_image)  #mask the background of contour image
        
        #************** Prepare: 6-segment data ***************#
        # Clip the 6-segment mask
        seg_clip = sitk.GetArrayFromImage(seg_img)[0,(centroid[1]-offset):(centroid[1]+offset),(centroid[0]-offset):(centroid[0]+offset)]
        #plots_test(seg_clip)
        
        seg_cov = np.zeros_like(seg_clip,dtype=float)
        tick_val = []
        for s in seg_means:
            seg_cov[seg_clip==s[0]] = s[3] 
            tick_val.append(s[3])
        
        seg_overlay = np.ma.masked_where(seg_cov==0, seg_cov)  #mask the background of seg_cov
        
        
        #****************** START PLOTS *******************#
        fig, ax = plt.subplots(1,2,figsize=(10,6),constrained_layout=True)
        
        #=========== plots the overlay of dicom with contour =============
        #im=ax[0].imshow(img_clip, vmin=0.0, vmax=180.0)
        im=ax[0].imshow(img_clip, vmin=0.0)
        #cmap_contour = plt.get_cmap('tab10', 7)
        ct = ax[0].imshow(contour_overlay, cmap='Blues_r', alpha=1, vmin=0, vmax=1)
        ax[0].axis('off')
        
        
        #=========== plot AHA-segment with (cov) ============
        #window_c = 200.0
        #window_l = 100.0
        #ax[1].imshow(img_clip,cmap='gray',alpha=0.5,vmin=max(0.0,window_c-window_l),vmax=min(img_clip.max(),window_c+window_l))
        ax[1].imshow(img_clip,cmap='gray',alpha=0.5)
        seg=ax[1].imshow(seg_overlay,cmap='Blues_r',vmin=min(tick_val),vmax=max(tick_val))
        
        # create colorbar with a background box (a wide line)
        cbar = fig.colorbar(seg, ax=ax[1], orientation='vertical', pad=-0.2, shrink=0.7)
        fig.canvas.draw()  #This is IMPORTANT to match the graph grid!
        cbar.ax.tick_params(colors='yellow',labelsize=12)
        cbar.set_label('COV (%)',color='yellow',fontsize=15,labelpad=10)
        cbar_pos = cbar.ax.get_position()
        shift = 5
        [xmin,xmax] = [cbar_pos.x0*img_clip.shape[1], cbar_pos.x1*img_clip.shape[1]]
        [ymin,ymax] = [cbar_pos.y0*img_clip.shape[0], cbar_pos.y1*img_clip.shape[0]]
        ax[1].plot([xmin-shift,xmin-shift],[ymin-shift,ymax+shift],linewidth=70,color="black",alpha=0.5)
        
        ax[1].axis('off')
         
        #plt.tight_layout()
        
        if flag_save_plot:
            print('Save plots.')
            plt.savefig(plots_out, dpi=300, bbox_inches='tight')
        else:
            print('Finish without saving figures.')
        
        plt.show()
        
        #****************** END PLOTS *******************#

    print(f"Finish {file_id+1} slices.")
