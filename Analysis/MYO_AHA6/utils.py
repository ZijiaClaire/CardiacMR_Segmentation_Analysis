#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import SimpleITK as sitk
import numpy as np
import math
import matplotlib.pyplot as plt
from typing import Tuple


def get_args_cli() -> Tuple[int, bool, float]:
    parser = argparse.ArgumentParser(description="Get arguments from terminal input.")
    parser.add_argument("--Num_AHAseg", type=str, help="Number of AHA segments, e.g. 6.")
    parser.add_argument("--save_data", type=str, help="Whether to save analysis results: yes/y or no/n.") 
    parser.add_argument("--ROI", type=str, help="Radius of the ROI in mm for image plot; e.g, ROI=200.0")
    args = parser.parse_args()
    
    Nseg = args.Num_AHAseg
    while not Nseg:
        Nseg = input("Enter the number for AHA segments; e.g. 6...\n")
    while not isinstance(Nseg, str):
        Nseg = input("Enter a valid number for AHA segments...\n")
    while isinstance(Nseg, str):
        try:
            Nseg = int(Nseg)
            if Nseg<=0:
                Nseg = input("Enter a positive integer for the number of AHA segments...\n")
        except ValueError:
            Nseg = input("Enter an integer for the number of AHA segments...\n")            
    print(f"Number of AHA segments: {Nseg}")
    
    flag_save_data = args.save_data
    while not flag_save_data:
        flag_save_data = input("Whether to save analysis results: yes/y or no/n...\n")
    while not isinstance(flag_save_data, str):
        flag_save_data = input("Choose whether to save analysis results by typing 'y' or 'n'...\n")
    while isinstance(flag_save_data, str):
        if (flag_save_data.lower() == 'yes')|(flag_save_data.lower() == 'y'):
            flag_save_data = True
        elif (flag_save_data.lower() == 'no')|(flag_save_data.lower() == 'n'):
            flag_save_data = False
        else:
            flag_save_data = input("Enter either 'y' or 'n'...\n")        
    print(f"Save results: {str(flag_save_data)}")    
    
    ROI_plot = args.ROI
    while not ROI_plot:
        ROI_plot = input("Enter the radius of ROI in mm for image plot; e.g, ROI=200.0")
    while isinstance(ROI_plot, str):
        try:
            ROI_plot = float(ROI_plot)
            if ROI_plot<=0:
                ROI_plot = input("Enter a positive number for the radius of the ROI in mm...\n")
        except ValueError:
            ROI_plot = input("Enter a valid number for the radius of the ROI in mm...\n")
    print(f"Plots will be created in ROI with the radius of {ROI_plot} /mm.")
    
    return Nseg, flag_save_data, ROI_plot

def get_json_cli() -> str:
    parser = argparse.ArgumentParser(description="Get the full path of the json file which contains data information.")
    parser.add_argument("--file", type=str)
    fn_input = parser.parse_args().file
    
    while not fn_input:
        fn_input = input("""
                        Enter the full path of the file datainfo.json ...\n
                        e.g. /path_to_your_data/datainfo.json\n
                        """)
    while not isinstance(fn_input, str):
        print("Invalid file name.")
        fn_input = input("Enter a valid file name...\n")
    while not os.path.isfile(fn_input):
        print("File not exists.")
        fn_input = input("Enter an existed json file...\n")
        
    return fn_input

def read_dicom_series(folder):
    reader = sitk.ImageSeriesReader()
    series_IDs = reader.GetGDCMSeriesIDs(folder)
    if not series_IDs:
        raise RuntimeError(f"No DICOM series found in {folder}")
    series_file_names = reader.GetGDCMSeriesFileNames(folder, series_IDs[0])
    reader.SetFileNames(series_file_names)
    image = reader.Execute()
    return image

def get_points_index(mask_sitk,points_name):
    pts = []
    mask_arr = sitk.GetArrayFromImage(mask_sitk)  # z,y,x ordering
    if points_name=='insertion1': # for insertion #1
        indices = np.argwhere((mask_arr > 1) & (mask_arr < 3))
    elif points_name=='insertion2': # for insertion #2
        indices = np.argwhere((mask_arr > 2) & (mask_arr < 4))        
    else:
        raise TypeError("Not valid points name!")
    for item in indices.tolist():
        pts.append(item)
    return np.array(pts, dtype=float)

def convert_points_index2world(pts_index,mask_sitk):
    pts_phys = []
    for p in pts_index:
        p_round = np.round(p).astype(int).tolist()  #convert from np.array to list
        _ = mask_sitk.TransformIndexToPhysicalPoint(tuple(p_round))
        # ensure values are inside the mask image size bounds
        size = (mask_sitk.GetSize()[2],mask_sitk.GetSize()[1],mask_sitk.GetSize()[0])       
        valid = True
        for dim in range(3):
            if p_round[dim] < 0 or p_round[dim] >= size[dim]:
                valid = False
        if valid:
            phys = mask_sitk.TransformIndexToPhysicalPoint(tuple(p_round))
            pts_phys.append(phys)
            continue
    return np.array(pts_phys)

def compute_centroid_mask(mask_sitk,flag_mask):
    arr = sitk.GetArrayFromImage(mask_sitk)  # z,y,x ordering
    if flag_mask=='myocardium':
        indices = np.argwhere((arr > 0) & (arr < 2))  #myocardium
    elif flag_mask=='insertion1':
        indices = np.argwhere((arr > 1) & (arr < 3))    #insertion point 1
    elif flag_mask=='insertion2':
        indices = np.argwhere((arr > 2) & (arr < 4))    #insertion point 2
    else:
        raise ValueError('Invalid flag!')
        
    if indices.size == 0:
        raise RuntimeError("Mask contains no positive voxels.")
    # Convert array index: (z,y,x) -> image index: (x,y,z)
    img_indices = np.column_stack([indices[:,2], indices[:,1], indices[:,0]])
    # compute centroid in image index coordinates (i,j,k)
    centroid_idx = img_indices.mean(axis=0)
    # convert to physical coordinates
    centroid_phys = mask_sitk.TransformIndexToPhysicalPoint(tuple(int(round(c)) for c in centroid_idx))
    return np.array(centroid_idx), np.array(centroid_phys)

def angle_deg_from_center(center_phys_idx, point_phys_idx):
#compute angle in degrees on the image plane (x,y) using atan2, so that angle is in range -180 .. 180
#NOTES: either use indices or physical point; unit need to be the same for all the input points
    dx = point_phys_idx[0] - center_phys_idx[0]
    dy = point_phys_idx[1] - center_phys_idx[1]
    theta = math.degrees(math.atan2(dy, dx))
    if theta < 0:
        theta += 360.0
    return theta

def assign_segments(mask_sitk, centroid_idx, insertion_angles, n_segments=6):
#NOTES: the anterior insertion point (insertion_angles[0]) is used as the starting point for AHA segments
    # create numpy arrays in image index space
    mask_arr = sitk.GetArrayFromImage(mask_sitk)  # (z,y,x)
    nz, ny, nx = mask_arr.shape
    seg_arr = np.zeros_like(mask_arr, dtype=np.uint8)       
    seg_width = 360.0 / n_segments
    
    # Prepare meshgrid of coordinates for that z-plane
    it = np.nditer(mask_arr, flags=['multi_index'])    
    while not it.finished:
        val = it[0]              
        if val:
            z, y, x = it.multi_index  # array coords
            # convert array coords (z,y,x) to image index (i,j,k) where i=x, j=y, k=z
            img_idx = (int(x), int(y), int(z))
            # compute angle relative to centroid (project to centroid z plane)
            theta = angle_deg_from_center(centroid_idx, img_idx)
            theta_rel = (theta - insertion_angles[0]) % 360.0                   
            # Map theta to a segment relative to insertion_angles[0] (anterior)                        
            seg_idx = int(np.floor(theta_rel / seg_width))  # 0..n_segments-1
            seg_label = seg_idx + 1
            seg_arr[z,y,x] = seg_label              
        it.iternext()
    # convert back to SimpleITK image (preserve origin/spacing/direction of mask)
    seg_img = sitk.GetImageFromArray(seg_arr)
    seg_img.CopyInformation(mask_sitk)        
    return seg_img



#============== need to work on!!!===================
def draw_aha_overlay(
    image,
    endo_mask,
    epi_mask,
    n_segments=6,
    angle_offset=0        # rotation in degrees
):
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.imshow(image, cmap="gray")
    
    # LV center
    centroid_idx, centroid_phys = compute_centroid_mask(mask,'myocardium')
    cx, cy = centroid_phys[0], centroid_phys[1]
    
    # Radii
    r_endo = np.sqrt((endo_mask.sum() / np.pi))
    r_epi  = np.sqrt((epi_mask.sum() / np.pi))
    
    angles = np.linspace(
        0, 2*np.pi, n_segments + 1
    ) + np.deg2rad(angle_offset)

    # Draw radial lines
    for a in angles:
        x = [cx, cx + r_epi * np.cos(a)]
        y = [cy, cy + r_epi * np.sin(a)]
        ax.plot(x, y, color="yellow", linewidth=2)

    # Draw circles
    theta = np.linspace(0, 2*np.pi, 400)
    ax.plot(
        cx + r_endo * np.cos(theta),
        cy + r_endo * np.sin(theta),
        color="green", linewidth=2
    )
    ax.plot(
        cx + r_epi * np.cos(theta),
        cy + r_epi * np.sin(theta),
        color="red", linewidth=2
    )

    ax.scatter(cx, cy, c="cyan", s=20)
    ax.set_axis_off()
    plt.show()
#================================================


def compute_segment_mean(seg_img, intensity_img, n_segments=6):
    seg_arr = sitk.GetArrayFromImage(seg_img)
    img_arr = sitk.GetArrayFromImage(intensity_img)
    results = []
    for s in range(1, n_segments+1):
        mask = seg_arr == s
        if mask.sum() == 0:
            mean_val = np.nan
            std_val = np.nan
            cov_val = np.nan
            count = 0
        else:
            mean_val = img_arr[mask].mean()
            std_val = img_arr[mask].std()
            cov_val = 100*std_val/mean_val   #coefficient of variance
            count = mask.sum()
        results.append((s,np.round(mean_val,decimals=2),np.round(std_val,decimals=2),np.round(cov_val,decimals=2),int(count)))
    return results


def smooth_mask_and_get_contour(input_img_itk,sigma_gaussian=1.0,linewidth_pix=1):
    """
    Smooth a binary mask and extract a contour image compatible with
    BinaryContourImageFilter.

    Parameters
    ----------
    binary_mask : sitk.Image (UInt8 / UInt16)
    aa_iterations : int
    aa_rms : float

    Returns
    -------
    smooth_mask : sitk.Image (UInt8)
    contour     : sitk.Image (UInt8)
    """

    """
    # Smooth by MorphologicalClosing with Annulus shape
    closing_filter = sitk.BinaryMorphologicalClosingImageFilter()
    closing_filter.SetKernelType(sitk.sitkAnnulus)
    closing_filter.SetKernelRadius([10,10])
    #aa = closing_filter.Execute(input_img_itk)
    smooth_binary = closing_filter.Execute(input_img_itk)
    """
    aa = sitk.SmoothingRecursiveGaussian(input_img_itk, sigma=float(sigma_gaussian))
    
    # Re-binarize (this step FIXES the datatype issue)
    aa_binary = sitk.BinaryThreshold(
        aa,
        lowerThreshold=0.01,
        upperThreshold=10.0,
        insideValue=1,
        outsideValue=0
    )
    
    kernel_radius = [linewidth_pix] * input_img_itk.GetDimension()
    eroded_image = sitk.BinaryErode(
        aa_binary,
        kernelRadius=kernel_radius
    )
    
        
    # Extract contour
    """
    contour = sitk.BinaryContour(
        smooth_binary,
        fullyConnected=True
    )
    """
    thick_contour = sitk.Subtract(input_img_itk, sitk.Cast(eroded_image,sitk.sitkUInt16))
    
    # Preserve spatial metadata
    """
    smooth_binary.CopyInformation(input_img_itk)
    contour.CopyInformation(input_img_itk)
    """
    
    thick_contour.CopyInformation(input_img_itk)
    #return contour, smooth_binary
    return thick_contour


def plots_test(img_test):
    plt.imshow(img_test,cmap='gray')
    plt.axis('off')
    plt.show()
    
    
