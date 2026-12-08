#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
data verification and cleaning; split the segmented volume to slices; make selection
"""

import os
import shutil
import argparse
from pathlib import Path
import SimpleITK as sitk
import json
import numpy as np
from skimage.measure import label
from scipy.ndimage import binary_fill_holes
from typing import Tuple


def get_path_cli() -> Path:
    parser = argparse.ArgumentParser(description="Get the full path of the data folder where segmentation masks are saved.")
    parser.add_argument("--path", type=str)
    path_input = parser.parse_args().path
    
    while not path_input:
        path_input = input("""
                        Enter the full path of the data folder where segmentation masks are saved...\n
                        e.g. /path_to_your_data/img_ready_to_load\n
                        """)
    while not isinstance(path_input, str):
        print("Invalid name.")
        path_input = input("Enter a valid folder path...\n")
    
    path_seg = Path(path_input)
    while not path_seg.exists():
        print(f"Folder {path_input} does not exist.")
        path_input = input("Enter a valid folder...\n")
        path_seg = Path(path_input)

    return path_seg


def get_json_cli() -> str:
    parser = argparse.ArgumentParser(description="Get the full path of the json file which contains data information.")
    parser.add_argument("--file", type=str)
    fn_input = parser.parse_args().file
    
    while not fn_input:
        fn_input = input("""
                        Enter the full path of the JSON file...\n
                        e.g. /path_to_your_data/datainfo.json\n
                        """)
    while not isinstance(fn_input, str):
        print("Invalid file name.")
        fn_input = input("Enter a valid file name...\n")
    while not os.path.isfile(fn_input):
        print("File not exists.")
        fn_input = input("Enter an existed json file...\n")
        
    return fn_input
        

def validate_path_seg(path_seg: Path, fn_json: str) -> Path:
    
    with open(fn_json, 'r') as f:
        datainfo = json.load(f)
    patient = datainfo['Patient']
    protocol = datainfo['Protocol']
    dataroot = datainfo["Rootpath_data2save"]
    assert dataroot.rsplit('/',2)[-1]==protocol, "Check json file: converted NIFTI was not saved under the correct protocol."
    assert dataroot.rsplit('/',2)[-2]==patient, "Check json file: converted NIFTI was not saved under the correct patient."
    valid_path_seg = Path(dataroot+'/segmentation')
    
    if path_seg != valid_path_seg:
        os.makedirs(valid_path_seg,exist_ok=True)
        for fn in os.listdir(path_seg):
            if '.itksnap' in fn:
                shutil.move(f"{os.path.join(path_seg,fn)}",valid_path_seg)
            if ('.nii' in fn and 'Combined' not in fn):
                shutil.move(f"{os.path.join(path_seg,fn)}",valid_path_seg)      
            
    return valid_path_seg


def volume2slices(path_seg: Path, fn_json: str) -> list:
    
    with open(fn_json, 'r') as f:
       datainfo = json.load(f)
    ls_converted_dcm = datainfo["Converted_DICOMslices_dcm2nii"]
    
    fn_prefix = "Mask2D_fromITK"
    
    ls_fn_nii = []
    for fn in os.listdir(path_seg):
        if ('.nii' in fn) and (fn_prefix not in fn):
            ls_fn_nii.append(os.path.join(path_seg,fn))
    
    reader=sitk.ImageSeriesReader()
    reader.SetFileNames(ls_fn_nii)
    image_3d=reader.Execute()
    
    # Get the number of slices along the Z-axis (depth)
    # SimpleITK image dimensions can be accessed by GetSize()
    size = image_3d.GetSize()
    depth = size[2] # Z-axis is typically the last dimension in SimpleITK's Python array view

    ls_fn_slices = []
    if depth > 1:
        # Iterate through each slice along the Z-axis
        for z_slice_idx in range(depth):
            # The slice object will have a size of [X, Y, 1] but is treated as a 2D image by ITK
            image_2d_slice = image_3d[:, :, z_slice_idx]
    
            # Define the output filename
            slice_cur = ls_converted_dcm[z_slice_idx].rsplit('/',1)[1].split('.')[0]
            output_filename = (path_seg / f"{fn_prefix}_{slice_cur}.nii.gz")
            ls_fn_slices.append(str(output_filename))
            
            # Write the 2D slice to a NIfTI file
            if not os.path.exists(output_filename):        
                sitk.WriteImage(image_2d_slice, output_filename)
                print(f"Saved {output_filename}")

    return ls_fn_slices
    

def validate_mask_2D(binary_slice) -> Tuple[bool, str]:
    
    binary_slice = binary_slice.astype(bool)

    # Validate single connected component
    labeled = label(binary_slice)
    num_components = labeled.max()
    if num_components != 1:
        return False, f"{num_components} connected components detected"

    # Validate one hole of the donut shape
    filled = binary_fill_holes(binary_slice)
    holes = filled ^ binary_slice
    hole_labels = label(holes)
    num_holes = hole_labels.max()
    if num_holes != 1:
        return False, f"{num_holes} holes detected"

    return True, "Closed form"


if __name__=='__main__':
    
    print("Data folder of the segmentations:")
    path_seg_input = get_path_cli()
    
    print("Full path of the JSON file which contains data information:")
    fn_json = get_json_cli() 

    # ========= move segmentations to the right folder =============
    valid_path_seg = validate_path_seg(path_seg_input,fn_json)
                          
    # ========= split segmentation volume to slices =============
    ls_fn_seg = volume2slices(valid_path_seg,fn_json)            
           
    # ========= validate each segmentation mask =============
    reader = sitk.ImageSeriesReader()
    reader.SetFileNames(ls_fn_seg)
    img_stack = sitk.GetArrayFromImage(reader.Execute())
    ls_fn_invalidID = []
    for i in range(len(ls_fn_seg)):
        img_slice = img_stack[i]
        
        # Skip empty slices
        if np.sum(img_slice) == 0:
            print(f"Slice {i}: Empty mask.")
            ls_fn_invalidID.append(i)
            continue

        status, message = validate_mask_2D(img_slice)
        if not status:
            print(f"Slice {i}: Contour is NOT closed -- {message}.")
            ls_fn_invalidID.append(i)
     
    # ========= update the list of files =============   
    with open(fn_json, 'r') as f:
       datainfo = json.load(f)
    ls_fn_dcm = datainfo["Converted_DICOMslices_dcm2nii"]
    
    # ========= append new information to the json file =============
    ls_seg_update = []
    ls_dcm_update = []
    for index, element in enumerate(ls_fn_seg):
        if index not in set(ls_fn_invalidID):
            ls_seg_update.append(element)
            ls_dcm_update.append(ls_fn_dcm[index])
     
    datainfo.update({"Valid_segmentation_slices": ls_seg_update})
    datainfo.update({"Valid_original_slices": ls_dcm_update})
    
    # ========= update datainfo.json file =============
    with open(fn_json, 'w', encoding='utf-8') as f:
        json.dump(datainfo, f, ensure_ascii=False, indent=4) 
        print("JSON file updated.")          
    
        
