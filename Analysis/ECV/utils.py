#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import pydicom
import numpy as np
import matplotlib.pyplot as plt
from typing import Tuple
from skimage.draw import disk


def get_args_cli() -> Tuple[float,float]:
    parser = argparse.ArgumentParser(description="Get the value of hct_pre and hct_post.")
    parser.add_argument("--hct_pre", type=str, help="hct value before contrast, e.g. hct_pre=0.52")
    parser.add_argument("--hct_post", type=str, help="hct value after contrast, e.g. hct_post=0.52")
    args = parser.parse_args()
    
    hct_pre = args.hct_pre
    hct_post = args.hct_post
    
    while not hct_pre:
        hct_pre = input("Enter hct value before contrast, e.g. 0.52 ...\n")
    while not isinstance(hct_pre, str):
        hct_pre = input("Enter a valid number for hct_pre ...\n")
    while isinstance(hct_pre, str):
        try:
            hct_pre = float(hct_pre)
            if hct_pre<=0:
                hct_pre = input("Enter a positive number for hct_pre ...\n")
        except ValueError:
            hct_pre = input("Enter a valid number for hct_pre, e.g. 0.52 ...\n")    
    
    while not hct_post:
        hct_post = input("Enter hct value after contrast, e.g. 0.52 ...\n")
    while not isinstance(hct_post, str):
        hct_post = input("Enter a valid number for hct_post ...\n")
    while isinstance(hct_post, str):
        try:
            hct_post = float(hct_post)
            if hct_post<=0:
                hct_post = input("Enter a positive number for hct_post ...\n")
        except ValueError:
            hct_post = input("Enter a valid number for hct_post, e.g. 0.52 ...\n")
            
    print(f"hct_pre: {hct_pre}, hct_post: {hct_post}")
    
    return hct_pre, hct_post


def get_json_cli() -> str:
    parser = argparse.ArgumentParser(description="Get the full path of the json file which contains data information.")
    parser.add_argument("--file", type=str)
    fn_input = parser.parse_args().file
    
    while not fn_input:
        fn_input = input("""
                        Enter the full path of the file datainfo.json ...\n
                        e.g. /path_to_your_data/datainfo.json\n                    
                        Enter your data path here: 
                        """)
    while not isinstance(fn_input, str):
        print("Invalid file name.")
        fn_input = input("Enter a valid file name...\n")
    while not os.path.isfile(fn_input):
        print("File not exists.")
        fn_input = input("Enter an existed json file...\n")
        
    return fn_input


def read_dicom(fn_dcm:str):
    return pydicom.dcmread(fn_dcm).pixel_array.astype(np.float32)


def get_slice_position(fn_slice_dcm:str):
    ds = pydicom.dcmread(fn_slice_dcm)
    positionZ = ds.PerFrameFunctionalGroupsSequence[0].PlanePositionSequence[0].ImagePositionPatient
    return float(positionZ[2])


def select_blood_roi(image, radius=3):
    """
    User clicks center of blood pool.
    Returns binary mask of circular ROI.
    """
    
    fig, ax = plt.subplots()
    ax.imshow(image, cmap='gray')
    ax.set_title("Click center of blood pool")
    
    pts = plt.ginput(1)  # wait for one click
    plt.close(fig)

    col, row = pts[0]   # matplotlib returns (x,y)

    center = (int(row), int(col))

    rr, cc = disk(center, radius, shape=image.shape)

    mask = np.zeros_like(image, dtype=bool)
    mask[rr, cc] = True

    return mask



def plots_test(img_test):
    plt.imshow(img_test,cmap='gray')
    plt.axis('off')
    plt.show()
    
    
