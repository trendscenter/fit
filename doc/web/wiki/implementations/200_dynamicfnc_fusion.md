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

After completing the final post-processing step described in the previous section, the fusion components can be visualized, reported, and matched across dynamic states.

The following procedure describes how to generate state-specific reports and identify corresponding fusion components across pairs of dynamic states.

### 1. Select the Feature for Component Matching

The final post-processing step generates one component matching file for each feature included in the fusion analysis. These files follow the naming convention:

```
dynamicFusion_postprocessing_component_matches_*.mat
```

For example, when performing fusion between dynamic functional network connectivity (dFNC) and gray matter volume (GMV), the following two files are generated:

```
dynamicFusion_postprocessing_component_matches_struct.mat
dynamicFusion_postprocessing_component_matches_dFNC.mat
```

Before proceeding, determine which feature should drive the matching of independent components (ICs) across dynamic states.

In this example, we use the structural (GMV) feature to drive component matching because we are primarily interested in identifying corresponding structural patterns across dynamic states and examining their associated dFNC patterns.

Load the structural component matching file in MATLAB:

```matlab
load('dynamicFusion_postprocessing_component_matches_struct.mat');
```

This loads three MATLAB tables required for component matching:

| Table | Description |
|---|---|
| `comp_matches_a_table` | Matched component numbers from the first state (State A). |
| `comp_matches_b_table` | Matched component numbers from the second state (State B). |
| `comp_matches_corrs_table` | Correlation coefficients between the matched components. |

Although the matching is driven by the structural feature, the resulting component correspondence applies to both features of each joint fusion component.

### 2. Generate Reports for All Dynamic States

Generate a separate report for each dynamic state using the FIT graphical user interface (GUI).

1. Start FIT from MATLAB:

   ```matlab
   fusion
   ```

2. Select the fusion method used in the analysis (e.g., **Joint ICA**).

3. In the **Select fusion...** window, locate the fusion results file corresponding to the dynamic state of interest.

   The files follow the naming convention:

   ```
   dynfuse_*_stateX_*_Ncomp_ica_fusion.mat
   ```

   where:

   - The first `*` represents the name of the first feature (e.g., dFNC).
   - `X` represents the dynamic state number.
   - The second `*` represents the name of the second feature (e.g., GMV).
   - `N` represents the total number of fusion components.

4. Select the file corresponding to the desired state and click **OK**.

5. In the **Display GUI** window, navigate to:

   **Utilities → Results Summary**

6. Select the desired report format (HTML or PDF) and click **Display**.

7. The resulting report displays the fusion components for both features. For each fusion component, examine the corresponding GMV and dFNC patterns.

8. Save or print the report, ensuring that the dynamic state number is clearly identified.

9. Repeat this procedure for every dynamic state.

For example, if the dFNC analysis generated six dynamic states, you should generate six separate reports:

- State 1 report
- State 2 report
- State 3 report
- State 4 report
- State 5 report
- State 6 report

Each report should contain all fusion components for both features of the corresponding state.

### 3. Understand the Component Matching Tables

The component matching tables describe how fusion components correspond between pairs of dynamic states.

All three tables share the same row and column labels.

#### Row Labels: State Pairs

Each row represents a pair of dynamic states and follows the naming convention:

```
StateAX_vs_StateBY
```

where:

- `X` is the state number of State A.
- `Y` is the state number of State B.

For example:

| Row label | State A | State B |
|---|---:|---:|
| `StateA1_vs_StateB2` | 1 | 2 |
| `StateA1_vs_StateB3` | 1 | 3 |
| `StateA2_vs_StateB3` | 2 | 3 |

#### Column Labels: Ranked Component Matches

The columns follow the naming convention:

```
FusionIC1, FusionIC2, ..., FusionICN
```

where `N` is the total number of fusion components.

The columns represent component matches ranked by the matching correlation:

- `FusionIC1` represents the first-ranked component match.
- `FusionIC2` represents the second-ranked component match.
- `FusionICN` represents the last-ranked component match.

**Important:** The number in the column label represents the match rank, not the original fusion component number. The actual component numbers are stored in the corresponding cells of `comp_matches_a_table` and `comp_matches_b_table`.

#### Example: Matching Components Between States 1 and 2

Consider the row labeled `StateA1_vs_StateB2` in each of the three tables.

For illustration, assume the tables contain the following values.

**comp_matches_a_table**

| State pair | FusionIC1 | FusionIC2 | FusionIC3 | FusionIC4 | FusionIC5 |
|---|---:|---:|---:|---:|---:|
| StateA1_vs_StateB2 | 5 | 4 | 1 | 3 | 2 |

**comp_matches_b_table**

| State pair | FusionIC1 | FusionIC2 | FusionIC3 | FusionIC4 | FusionIC5 |
|---|---:|---:|---:|---:|---:|
| StateA1_vs_StateB2 | 2 | 4 | 3 | 1 | 5 |

**comp_matches_corrs_table**

| State pair | FusionIC1 | FusionIC2 | FusionIC3 | FusionIC4 | FusionIC5 |
|---|---:|---:|---:|---:|---:|
| StateA1_vs_StateB2 | 0.85 | 0.77 | -0.46 | 0.16 | 0.11 |

Reading the same row and column across all three tables gives the following component correspondence:

| Match rank | State 1 component | State 2 component | Correlation |
|---|---:|---:|---:|
| Match #1 | IC 5 | IC 2 | 0.85 |
| Match #2 | IC 4 | IC 4 | 0.77 |
| Match #3 | IC 1 | IC 3 | -0.46 |
| Match #4 | IC 3 | IC 1 | 0.16 |
| Match #5 | IC 2 | IC 5 | 0.11 |

In this example, the strongest match is between component 5 of State 1 and component 2 of State 2, with a correlation of 0.85.

Because the matching is driven by the structural feature, these correlations describe the similarity between the matched structural component maps. The associated dFNC components can then be compared using the same component correspondence.

### 4. Match and Annotate Components Across Dynamic States

Once all state-specific reports have been generated, use the component matching tables to identify and annotate corresponding fusion components across states.

#### Step 1: Select a State Pair

Select a row from the component matching tables, for example:

```
StateA1_vs_StateB2
```

Retrieve the reports for both State 1 and State 2.

#### Step 2: Identify the First-Ranked Component Match

Using the example in the previous section, examine the column `FusionIC1` in all three tables:

- `comp_matches_a_table`: component 5
- `comp_matches_b_table`: component 2
- `comp_matches_corrs_table`: correlation of 0.85

Locate component 5 in the State 1 report and annotate it with:

```
Match #1 with State 2, r = 0.85
```

Locate component 2 in the State 2 report and annotate it with:

```
Match #1 with State 1, r = 0.85
```

These two components represent the strongest matched component pair between States 1 and 2.

#### Step 3: Identify the Remaining Component Matches

Move to the next column, `FusionIC2`, in all three tables.

In this example:

- `comp_matches_a_table`: component 4
- `comp_matches_b_table`: component 4
- `comp_matches_corrs_table`: correlation of 0.77

Locate component 4 in the State 1 report and annotate it with:

```
Match #2 with State 2, r = 0.77
```

Locate component 4 in the State 2 report and annotate it with:

```
Match #2 with State 1, r = 0.77
```

Repeat this procedure for the remaining columns (`FusionIC3` through `FusionICN`).

Depending on the objectives of the analysis, component pairs with low matching correlations may be excluded from further interpretation. Any correlation threshold used for this purpose should be documented.

#### Step 4: Repeat for All State Pairs

Repeat the component matching procedure for every row in the component matching tables.

For an analysis containing `n_states` dynamic states, the number of unique state pairs is:

```
n_state_pairs = n_states * (n_states - 1) / 2
```

For example, an analysis containing six dynamic states produces 15 unique state pairs:

| First state | States to compare against | Number of pairs |
|---|---|---:|
| State 1 | States 2, 3, 4, 5, 6 | 5 |
| State 2 | States 3, 4, 5, 6 | 4 |
| State 3 | States 4, 5, 6 | 3 |
| State 4 | States 5, 6 | 2 |
| State 5 | State 6 | 1 |
| **Total** | | **15** |

Note that the matching is performed independently for each state pair. A component may therefore have different corresponding components and match ranks when compared against different states.

### 5. Interpret the Matched Fusion Components

After completing the component matching procedure, the annotated reports provide a reference for comparing corresponding fusion components across dynamic states.

When structural GMV is used to drive component matching, the resulting reports can be used to:

- Identify similar structural component patterns across dynamic states.
- Examine how the associated dFNC patterns differ across states.
- Identify structural components that are consistently represented across multiple states.
- Investigate state-dependent relationships between structural and functional connectivity patterns.
- Select matched component pairs for further visualization, statistical analysis, and publication.

The final result is a collection of state-specific fusion reports with explicitly identified component correspondences and their associated matching correlations.
