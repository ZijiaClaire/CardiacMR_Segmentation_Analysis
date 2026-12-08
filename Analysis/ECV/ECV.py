#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import numpy as np
import json
import matplotlib.pyplot as plt
from utils import *


if __name__=='__main__':   
    
    hct_pre = 0.52
    hct_post = hct_pre
    
    print("Provide the value of hct_pre and hct_post:")
    hct_pre,hct_post = get_args_cli()

    print("Provide data information by entering the full path of a JSON file from the ShortT1 dataset (post-contrast):")
    fn_json = get_json_cli()
    with open(fn_json, 'r') as f:
        datainfo = json.load(f)
        
    patient = datainfo["Patient"]
    protocol = datainfo["Protocol"]
    data_dir = datainfo["Rootpath_data2save"]
    
    print("Provide data information by entering the full path of a JSON file from the LongT1 dataset (pre-contrast):")
    fn_json_pre = get_json_cli()
    with open(fn_json_pre, 'r') as f:
        datainfo_pre = json.load(f)
        
    try:
        ls_dcm_post = datainfo["Valid_original_slices"]
        ls_dcm_pre = datainfo_pre["Valid_original_slices"] 
        print('Using the valid dicom slices.')
    except KeyError:
        ls_dcm_post = datainfo["Converted_DICOMslices_dcm2nii"]
        ls_dcm_pre = datainfo_pre["Converted_DICOMslices_dcm2nii"]
        print('Using the original dicom slices.')
    
    OUTPUT_DIR = os.path.join(data_dir,"results","ECV")
    os.makedirs(OUTPUT_DIR,exist_ok=True)        
    

    # ======= find the paring slices by comparing Z positions =========
    threshold = 1e-1
    ls_posZ_post = []
    for fn in ls_dcm_post:
       ls_posZ_post.append(get_slice_position(fn))
    
    ls_posZ_pre = []
    for fn in ls_dcm_pre:
       ls_posZ_pre.append(get_slice_position(fn))
    
    ls_fn_post = []
    ls_fn_pre = []
    for i, pre in enumerate(ls_posZ_pre):
        for j,post in enumerate(ls_posZ_post):
            if abs(pre-post)<threshold:
                ls_fn_post.append(ls_dcm_post[j])
                ls_fn_pre.append(ls_dcm_pre[i])
                
    ls_T1post = []
    ls_T1pre = []                
    for item in range(len(ls_fn_post)):
        ls_T1post.append(read_dicom(ls_fn_post[item]))
        ls_T1pre.append(read_dicom(ls_fn_pre[item]))
    
    # ---------------------------
    # Process slices
    # ---------------------------
    for k in range(len(ls_T1pre)):
        plots_out = f"{OUTPUT_DIR}/ECVplot_{k+1}.png"
    
        T1pre=ls_T1pre[k]
        T1post=ls_T1post[k]
        
        #========== ROI selection for blood pool ==========
        print("Please click the blood pool ROI")
        mask_bld = select_blood_roi(T1pre, radius=8)
        
        # ---------------------------
        # Blood T1 Means
        # ---------------------------
        T1pre_bld_vals = T1pre[mask_bld & (T1pre > 1)]
        T1pre_bld_mean = np.mean(T1pre_bld_vals)
        
        T1post_bld_vals = T1post[mask_bld & (T1post > 1)]
        T1post_bld_mean = np.mean(T1post_bld_vals)
        
        denom1 = 1.0 / T1post_bld_mean / (1 - hct_post)
        denom2 = 1.0 / T1pre_bld_mean / (1 - hct_pre)
        denom = denom1 - denom2
        #=========== end of blood pool ===========
        
        valid_mask = (T1pre > 0) & (T1post > 0)
        num_img = np.zeros_like(T1pre, dtype=float)
        num_img[valid_mask] = 1.0/T1post[valid_mask] - 1.0/T1pre[valid_mask]
        ecv_img = num_img / denom

        # ---------------------------
        # Display montage
        # ---------------------------    
        plt.imshow(ecv_img, vmin=0.1, vmax=0.7, cmap='viridis')
        plt.colorbar()
        
        print('Save plots.')
        plt.savefig(plots_out, dpi=300, bbox_inches='tight')
        
        #plt.show()
        plt.close()
