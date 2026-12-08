function raw2nifti(fn_data,dir_nifti)
%convert raw data from Jason to nifti format for segmentation using ITK-SNAP
%
%[IN] fn_data: file name of the raw data, which is a struct and contains
%the raw data of T1, T2, T1_Original, T2_Original, and the basic header
%information DataT1, DataT2
%e.g. fn_data='./your_data.mat'
%
%[IN] dir_nifti: the directory where to save the output nifti images
%e.g. dir_nifti='/your_data_path/labels_itksnap/img_ready_to_load'


tmp=split(fn_data,'.');
foldername = tmp{numel(tmp)-1};
dir_nifti = fullfile(dir_nifti,foldername);
if ~isfolder(dir_nifti) mkdir(dir_nifti);end

Slice = importdata(fn_data);
N = numel(Slice);
for k=1:N
    DataT1=Slice(k).DataT1;
    T1    =Slice(k).T1;
    T1_org=Slice(k).T1_Original;
    DataT2=Slice(k).DataT2;
    T2    =Slice(k).T2;
    T2_org=Slice(k).T2_Original;

    %========= write T1 to nifti file =========
    niftiwrite(T1,'tmp.nii');
    info=niftiinfo('tmp.nii');
    info.ImageSize=[info.ImageSize(2),info.ImageSize(1),1];
    info.PixelDimensions=[DataT1.Protocol.PixelResolution(2),...
            DataT1.Protocol.PixelResolution(1),...
            DataT1.Protocol.SliceThickness_mm];
    path2save = fullfile(dir_nifti,'T1');
    if ~isfolder(path2save)
        mkdir(path2save);
        disp('Create a data folder.');
    end
    fn2save = fullfile(path2save,['Slice_',num2str(k),'.nii']);
    niftiwrite(T1',fn2save,info);
    unix('rm tmp.nii');

    %========= write T1_Original to nifti file =========
    niftiwrite(T1_org,'tmp.nii');
    info=niftiinfo('tmp.nii');
    info.ImageSize=[info.ImageSize(2),info.ImageSize(1),1];
    info.PixelDimensions=[DataT1.Protocol.PixelResolution(2),...
            DataT1.Protocol.PixelResolution(1),...
            DataT1.Protocol.SliceThickness_mm];
    path2save = fullfile(dir_nifti,'T1_Original');
    if ~isfolder(path2save)
        mkdir(path2save);
        disp('Create a data folder.');
    end
    fn2save = fullfile(path2save,['Slice_',num2str(k),'.nii']);
    niftiwrite(T1_org',fn2save,info);
    unix('rm tmp.nii');

    %========= write T2 to nifti file =========
    niftiwrite(T2,'tmp.nii');
    info=niftiinfo('tmp.nii');
    info.ImageSize=[info.ImageSize(2),info.ImageSize(1),1];
    info.PixelDimensions=[DataT2.Protocol.PixelResolution(2),...
            DataT2.Protocol.PixelResolution(1),...
            DataT2.Protocol.SliceThickness_mm];
    path2save = fullfile(dir_nifti,'T2');
    if ~isfolder(path2save)
        mkdir(path2save);
        disp('Create a data folder.');
    end
    fn2save = fullfile(path2save,['Slice_',num2str(k),'.nii']);
    niftiwrite(T2',fn2save,info);
    unix('rm tmp.nii');

    %========= write T2_Original to nifti file =========
    niftiwrite(T2_org,'tmp.nii');
    info=niftiinfo('tmp.nii');
    info.ImageSize=[info.ImageSize(2),info.ImageSize(1),1];
    info.PixelDimensions=[DataT2.Protocol.PixelResolution(2),...
            DataT2.Protocol.PixelResolution(1),...
            DataT2.Protocol.SliceThickness_mm];
    path2save = fullfile(dir_nifti,'T2_Original');
    if ~isfolder(path2save)
        mkdir(path2save);
        disp('Create a data folder.');
    end
    fn2save = fullfile(path2save,['Slice_',num2str(k),'.nii']);
    niftiwrite(T2_org',fn2save,info);
    unix('rm tmp.nii');
end

disp('Finish convertion to nifti.');
