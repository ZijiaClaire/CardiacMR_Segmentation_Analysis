#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Apply the segmentation masks obtained from one protocol
to the datasets acquired from a different protocol
"""

import os
import sys
import shutil
import argparse
from pathlib import Path
import json
import pydicom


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
        

def validate_path_seg(fn_json: str) -> Path:
    
    with open(fn_json, 'r') as f:
        datainfo = json.load(f)
    patient = datainfo['Patient']
    protocol = datainfo['Protocol']
    dataroot = datainfo["Rootpath_data2save"]
    assert dataroot.rsplit('/',2)[-1]==protocol, "Check json file: converted NIFTI was not saved under the correct protocol."
    assert dataroot.rsplit('/',2)[-2]==patient, "Check json file: converted NIFTI was not saved under the correct patient."
    valid_path_seg = Path(dataroot+'/segmentation')     
            
    return valid_path_seg



def get_slice_position(fn_slice_dcm:str):
    ds = pydicom.dcmread(fn_slice_dcm)
    positionZ = ds.PerFrameFunctionalGroupsSequence[0].PlanePositionSequence[0].ImagePositionPatient
    #center = ds.PerFrameFunctionalGroupsSequence[0].PlaneOrientationSequence[0].ImageOrientationPatient
    #return float(positionZ[2]), center
    return float(positionZ[2])


if __name__=='__main__':
    
    print("Full path of the JSON file from the dataset that manually segmented:")
    fn_json_seg = get_json_cli() 
    print("Full path of the JSON file from the dataset that to be segmented:")
    fn_json_2Bseg = get_json_cli() 
    
    path_2Bseg = validate_path_seg(fn_json_2Bseg)
    os.makedirs(path_2Bseg,exist_ok=True)

    # ========== START COMPARISON slice-by-slice ===========
    with open(fn_json_seg,'r') as f:
        datainfo_seg = json.load(f)
    try:
        ls_dcm_seg = datainfo_seg['Valid_original_slices']   
        ls_nii_seg = datainfo_seg['Valid_segmentation_slices']    
        N_seg = len(ls_dcm_seg)
    except KeyError as e:
        sys.exit(f"Error: Key {e} not found in JSON file.\n Split the combined segmentation result first, using 'split_validate_segmentations.py'.")

    with open(fn_json_2Bseg,'r') as f:
        datainfo_2Bseg = json.load(f)
    ls_dcm_2Bseg = datainfo_2Bseg['Converted_DICOMslices_dcm2nii']
    N_2Bseg = len(ls_dcm_2Bseg)
            
        
    # Check: whether the image slices are positioned the same in Z-axis       
    ls_posZ_seg = []
    for item in range(N_seg):
        ls_posZ_seg.append(get_slice_position(ls_dcm_seg[item]))
        
    ls_posZ_2Bseg = []
    for item in range(N_2Bseg):
        ls_posZ_2Bseg.append(get_slice_position(ls_dcm_2Bseg[item]))
        
    # compare Z position
    threshold = 1e-1
    ls_2Bseg_selected = []
    ls_seg_selected = []
    for i,seg2B in enumerate(ls_posZ_2Bseg):
        for j,seg in enumerate(ls_posZ_seg):
            if abs(seg2B-seg)<threshold:
                ls_2Bseg_selected.append(i)
                ls_seg_selected.append(j)
    
    if not ls_seg_selected:
        print("Can not find any matching slices. The existing segmentation can not be applied.")
        sys.exit()
    else:
        seg2save = []
        for ind in ls_seg_selected:
            seg2save.append(ls_nii_seg[ind]) 
        slices2save = []
        for ind in ls_2Bseg_selected:
            slices2save.append(ls_dcm_2Bseg[ind]) 
    
        seg2save_updated = []
        for i,fn in enumerate(slices2save):
            subname = fn.rsplit('/',1)[1].split('.dcm')[0]
            fn_seg2save = seg2save[i]
            prefix = fn_seg2save.rsplit('/',1)[1].split('IM-')[0]
            slicename = f"{prefix}{subname}.nii.gz"
            seg2save_updated.append(str(path_2Bseg / slicename))
    
        datainfo_2Bseg.update({"Valid_segmentation_slices": seg2save_updated})
        datainfo_2Bseg.update({"Valid_original_slices": slices2save})
    
        # ========= update datainfo.json file & save segmentation =============
        with open(fn_json_2Bseg, 'w', encoding='utf-8') as f:
            json.dump(datainfo_2Bseg, f, ensure_ascii=False, indent=4) 
            print("JSON file updated.")
            
        for i in range(len(seg2save_updated)):        
            shutil.copy(seg2save[i], seg2save_updated[i])       
        print('Selected segmentation masks copied to the desired folder sucessfully!')
        
