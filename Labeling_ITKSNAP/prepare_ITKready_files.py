#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
from pathlib import Path
import argparse
import SimpleITK as sitk
import pydicom
from collections import Counter
import subprocess
import json


def get_valid_path_cli() -> Path:
    """
    get the data folder, where data is read from or writen to, from command line prompt
    """
    parser = argparse.ArgumentParser(description="Get the full path of the data folder where DICOM slice(s) is read from or NIFTI data is writen to.")
    parser.add_argument('--path', type=str)
    args = parser.parse_args()
    path_input = args.path
       
    while not path_input:
        path_input = input("""
                           Enter the full path of the DICOM folder with patient and protocol...\n
                           e.g. /path_to_your_data/DicomData/protocol_name\n
                           """)
    while not isinstance(path_input, str):
        print("Invalid name.")
        path_input = input("Enter a valid folder path...\n")
    path_data = Path(path_input)
    while not path_data.exists():
        print(f"Folder {path_input} does not exist.")
        path_input = input("Enter a valid folder path...\n")
        path_data = Path(path_input)
    
    # ========== validate protocol and patient names ============
    path_parts = path_data.parts
    protocol = path_parts[-1]   
    assert (protocol[:2]=='T1') | (protocol[:2]=='T2'), "Need to choose a protocol of T1, T2 or T1p!"
    print(f"Entered protocol: {protocol}")
    
    num = -2
    while num > -6:
        patient = path_parts[num]
        if patient[0]=='P':
            print(f"Entered patient: {patient}")
            break
        elif patient[0]=='D' and patient!='DicomData':
            print(f"Entered patient: {patient}")
            break
        else:
            num -= 1
    assert num > -6, "No valid patient found!"
    
    return path_data


def config_path_data2save(datapath_root: str, path_data2read: Path) -> Path:
    """ 
    configure the root path where data will be saved to
    with the structure of */patient_name/protocol_name/
    """
    
    path_parts = path_data2read.parts
    
    protocol = path_parts[-1]   
    protocol_general = protocol.rsplit('_',1)[0]
    
    num = -2
    while num > -6:
        patient = path_parts[num]
        if patient[0]=='P':
            break
        elif patient[0]=='D' and patient!='DicomData':
            break
        else:
            num -= 1
 
    path_data2save = os.path.join(datapath_root,patient,protocol_general)
    os.makedirs(path_data2save,exist_ok=True)
    
    return Path(path_data2save)


def convert_dcm2nii_slice2slice(path_dcm: Path, path_nii: Path):
    """
    prepare image files for segmentation using ITK-SNAP: DICOM -> NIFTI
    The reason for the format conversion is due to the nested header information
    saved in DICOM files causes errors when loading to ITK-SNAP.
    """
    
    # convert dicom to nifti
    reader = sitk.ImageFileReader()
    for fn_dcm in os.listdir(path_dcm):
        if '.dcm' in fn_dcm and '_IM' not in fn_dcm:   
            reader.SetFileName(os.path.join(path_dcm,fn_dcm))
            #=====Check if the dicom file has image data=====
            try:
                reader.ReadImageInformation()
                fn2save = fn_dcm.split('.')[0]
                output_file = os.path.join(path_nii,f"{fn2save}.nii.gz")
                if not os.path.exists(output_file):
                    image = reader.Execute()                
                    sitk.WriteImage(image, output_file)
                    print(f"Converted image successfully saved as: {output_file}\n")  
                else:
                    print(f"Image file {output_file} already exists\n")  
            except:
                print("No image data in this file.")
                pass

    
def convert_dcm2nii_slices2volume(path_dcm: Path, path_nii: Path) -> list:
   """
   stack multiple DICOM slices to a NIFTI volume
   prepare image files for segmentation using ITK-SNAP: DICOM -> NIFTI
   The reason for the format conversion is due to the nested header information
   saved in DICOM files causes errors when loading to ITK-SNAP.
   """
   
   # get the (parent) directory which contains all the protocol folders
   path_dcm_parent = path_dcm.parent
   
   # get protocol name
   protocol = path_nii.parts[-2]
   if not (protocol[:2]=='T1') | (protocol[:2]=='T2'):
       protocol = path_nii.parts[-1]
   
   # configure output folder  
   fn2save = "Combined.nii.gz"
   output_file = os.path.join(path_nii,fn2save)
   
   # Validate size & spacing through all the slices
   ls_fn = []
   ls_shape = []
   ls_spacing = []
   for fn_pro in os.listdir(path_dcm_parent):
       if fn_pro.startswith(protocol):
           dir_pro_curr = os.path.join(path_dcm_parent,fn_pro)
           for fn_dcm in os.listdir(dir_pro_curr):
               if '.dcm' in fn_dcm and '_IM' not in fn_dcm:   # find the right dicom file
                   fn_cur = os.path.join(dir_pro_curr,fn_dcm)
                   ds = pydicom.dcmread(fn_cur)
                   if 'PixelData' in ds:    # make sure dicom file has image data
                       ls_fn.append(fn_cur)
                       ls_shape.append((ds.Rows,ds.Columns))
                       spacings = ds.PerFrameFunctionalGroupsSequence[0].PixelMeasuresSequence[0]
                       ls_spacing.append((round(float(spacings.SliceThickness),6),
                                       round(spacings.PixelSpacing[0],6),
                                       round(spacings.PixelSpacing[1],6)))  
   id_outlier_shape = find_outlier_indices(ls_shape)
   id_outlier_spacing = find_outlier_indices(ls_spacing)
   if id_outlier_shape or id_outlier_spacing:
       indices_set = set(id_outlier_shape + id_outlier_spacing)
       print("Remove mismatched slice(s) from the file list.")
       for item in indices_set:
           del ls_fn[item]
           del ls_shape[item]
           del ls_spacing[item]
    
   # Combine DICOM slices to one NIFTI volume 
   reader=sitk.ImageSeriesReader()
   reader.SetFileNames(ls_fn)
   img_stack=reader.Execute()   #may give warning due to same patient position in duplicated slices; ignore it. 
   assure_spacing = (ls_spacing[0][1],ls_spacing[0][2],ls_spacing[0][0])
   img_stack.SetSpacing(assure_spacing)
   if not os.path.exists(output_file):
       sitk.WriteImage(img_stack, output_file)  
       print(f"Converted volume successfully saved as: {output_file}\n")
   else: 
       print(f"Image file {output_file} already exists\n")

   """
   ls_test=[]
   for i in range(12):
       ds_test=pydicom.dcmread(ls_fn[i])
       ls_test.append(ds_test.PerFrameFunctionalGroupsSequence[0].PlanePositionSequence[0].ImagePositionPatient)
   
   ds_test=pydicom.dcmread(ls_fn[2])
   test1=ds_test.PerFrameFunctionalGroupsSequence[0].PlanePositionSequence[0].ImagePositionPatient
   ds_test=pydicom.dcmread(ls_fn[3])
   test2=ds_test.PerFrameFunctionalGroupsSequence[0].PlanePositionSequence[0].ImagePositionPatient
   """
   return ls_fn


def find_outlier_indices(ls_of_tuple: list) -> list:
    """
    Given a list of tuples, find out the items that have different values than the most common value in the given list;
    return the indices
    """
    
    if not ls_of_tuple:
        return []
    
    ref_value=Counter(ls_of_tuple).most_common(1)[0][0]
    ind = [i for i,v in enumerate(ls_of_tuple) if v != ref_value]
    if ind:
        print("Outliers found!")
    
    return ind
    

if __name__=='__main__':   
    # configure the directory where NIFTI data will be saved to
    data2save_root = "/your_root_data_path"    
   
    # ======= get the folder where dicom data will be read from ========
    print("DICOM folder:")
    path_dcm = get_valid_path_cli()
    
    # ============ configure the output path ==============
    datapath_root = config_path_data2save(data2save_root,path_dcm)
    dir_ITKready  = datapath_root / "img_ready_to_load"
    os.makedirs(dir_ITKready,exist_ok=True)
    print(f"Converted files will be saved to: {dir_ITKready}")
    
    # ===== convert dicom to nifti; ready to load to ITK-SNAP =====
    """
    # OPTION 1: convert single slice
    try:
        convert_dcm2nii_slice2slice(path_dcm,dir_ITKready)
    except AssertionError as e:
        print(e)
    """
    # OPTION 2: convert multiple slices to a volume
    try:
        ls_dcm_converted = convert_dcm2nii_slices2volume(path_dcm,dir_ITKready)
    except AssertionError as e:
        print(e)
                
    # =========== create json file ===============
    dir_json = dir_ITKready.parent
    protocol = dir_json.parts[-1]
    if not (protocol[:2]=='T1') | (protocol[:2]=='T2'):
        dir_json = dir_ITKready
        protocol = dir_json.parts[-1]
    patient = dir_json.parent.parts[-1]
    
    dic_data = {
    "Entered_DICOM_folder": str(path_dcm),
    "Protocol": protocol,
    "Patient": patient,
    "Rootpath_data2save": str(datapath_root),
    "Converted_DICOMslices_dcm2nii": ls_dcm_converted,
    "NIFTI_ready2segment_ITKSNAP": str(dir_ITKready)
    }
    with open((dir_json / 'datainfo.json'), 'w', encoding='utf-8') as f:
        json.dump(dic_data, f, ensure_ascii=False, indent=4)      
    
    print(f"JSON file is created in: {dir_json}")        
    
    
