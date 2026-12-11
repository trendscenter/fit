# Dynamic FNC Fusion

### Table of Contents
1. [Introduction](#introduction)
2. [How to Run](#how-to-run)
3. [Report Generation](#report-generation)

## Introduction
 Dynamic FNC (dFNC) Fusion combines dynamic FNC from GIFT, using KMEANS kernel to get multiple states
 with another modality (e.g., structural T1, gray matter) by fusion. 
 Since you get multiple states from GIFT's dynamic FNC, you have to run a dFNC Fusion batch script for each state from GIFT's dFNC.
 More information about how to run is in next section.

## How to Run
 This example performs fusion ICA between dynamic functional network
 connectivity (dFNC) derived from fMRI and a structural modality (e.g.,
 gray matter volume, GMV) from the same subjects.

 Prerequisites
 -------------
 1. Run the fMRI analysis in GIFT using a NeuroMark template
    (e.g., Neuromark_fMRI_2.2_modelorder-multi.nii).

 2. Run the dynamic FNC analysis in GIFT. This will generate:
      - n_comps independent components (e.g., 105)
      - n_states dynamic states (e.g., 3)
      - a GIFT output directory (e.g., /location/I/saved/GIFT)
      - a dFNC post-processing file:
          {prefix}_dfnc_post_process.mat
          ...

 3. Prepare a second imaging modality for the same subjects. E.g.,
    the second modality may be gray matter volume (GMV), obtained by
    normalizing and smoothing each subject's T1-weighted MRI. Each subject
    should have one corresponding structural data file.

 Running the Dynamic FNC Fusion
 ------------------------------

 1. Copy the template batch file

      FIT/ica_fuse_batch_files/input_fuse_dfnc_state1.m

    to your own working directory, for example

      /users/myfiles/dfnc_code/

 2. Edit input_fuse_dfnc_state1.m and update at least the following
    variables:

      outputDir='/location/to/save/fusionresults/';

      dynfitFileGiftDfncPostProcessMat = ...
          '/location/I/saved/GIFT/{prefix}_dfnc_post_process.mat';

      prefix='prefix_dFNC_state1_GMV_5comp';

      featureNames={'dFNC','GMV'};

      modality={'fmri','smri'};

      files={ ...
          [outputDir '/dfit/*state-01_avgConn.mat', ...
          '/location/I/saved/GMV/*_sMRI.mat'};
      % Asterisks (*) above denotes subject IDs, which has to match across modalities.
      % Make sure the dir before /dfit/ is the outputDir (from above).

      numComp=5;

 3. Copy input_fuse_dfnc_state1.m to

      input_fuse_dfnc_state2.m

 4. Edit input_fuse_dfnc_state2.m as follows:

      - Remove the line containing
            dynfitFileGiftDfncPostProcessMat

      - Change
            prefix='prefix_dFNC_state1_GMV_5comp'
        to
            prefix='prefix_dFNC_state2_GMV_5comp'

      - Change the dFNC file (related with files param) from
            *state-01_avgConn.mat
        to
            *state-02_avgConn.mat

 5. Repeat the previous step for all remaining dynamic states produced by
    GIFT. For each state:

      - Copy the previous batch file (input_fuse_dfnc_state2.m).
      - Update the prefix to match the state number.
      - Update the dFNC input file to the corresponding
        *state-XX_avgConn.mat file.

 6. Run the FIT toolbox for the first state:

      ica_fuse_batch_file( ...
          '/users/myfiles/dfnc_code/input_fuse_dfnc_state1.m');

    During this first run, FIT generates processed files (under dfit
    folder), which are reused by all subsequent states.

 7. Run FIT for each remaining state:

      ica_fuse_batch_file( ...
          '/users/myfiles/dfnc_code/input_fuse_dfnc_state2.m');

      ...

      ica_fuse_batch_file( ...
          '/users/myfiles/dfnc_code/input_fuse_dfnc_stateN.m');

 8. After all states have completed, perform the final post-processing
    step to sort the fusion components consistently across states:

      ica_fuse_batch_file_dfuse_final( ...
          '/users/myfiles/dfnc_code/input_fuse_dfnc_state1.m');

 Results
 -------
 The fusion results are written to files of the form
      {prefix}_stateX_*_Ycomp_joint_comp_ica_feature_1_00Z.asc

 and
      {prefix}_stateX_*_Ycomp_joint_comp_ica_feature_2_00Z.asc

 where
      X = dynamic state number (1...N)
      Y = number of fusion components (numComp)
      Z = component number (1...Y)

 The final component matching and state ordering are stored in:
      dynamicFusion_postprocessing_component_matches_*.mat

      This template may be used as the core for following 
      study by Duda & Calhoun, 2024, titled:
      Functionally-Adaptive Gray and White Matter Structural 
      Basis Sets via Dynamic Fusion of Multimodal MRI Data. 

## Report Generation

1. There are as many dynamicFusion_postprocessing_component_matches_*.mat as features and they will be saved by feature name. I.e., if you have components from gray-matter volumes and dFNCs the files will be named dynamicFusion_postprocessing_component_matches_struct.mat and dynamicFusion_postprocessing_component_matches_dFNC.mat.
2. Decide which feature that will drive the matching across the states (in our case between dFNC or structural). In our case we believe the structural is the most important feature that should drive the match across states.
3. Since state matching will occur across states using the structural image as reference we in matlab command type load('dynamicFusion_postprocessing_component_matches_struct.mat');
4. After the load statement, open the comp_matches matrix that is 3D (state-pairs x IC-components x 2) the 3rd dimension with two dimensions represents the pairs between states.
5. To represent the state pairs, create two matrices in matlab command window such that IC_match_state_a = squeeze(comp_matches(:,:,1)); and IC_match_state_b = squeeze(comp_matches(:,:,2));
6. To see how the elements pair we can use matlabs nchoosek command. E.g., if N_states = 3 then 
```text
state_combinations = nchoosek(1:3, 2)=
     1     2
     1     3
     2     3
```
7. Now we know which components and states matches. The results from the first row from nchoosek(1:3, 2) represents the states in the first row such that IC_match_state_a(state_combinations(1,1), :, 1) matches IC_match_state_b(state_combinations(1,2), :, 2).
8. 
