# Multimodal Medical Image Fusion Using Wavelet Transform and Guided Filtering
This repository contains the MATLAB implementation and final report for the project **"Multimodal Medical Image Fusion Using Wavelet Transform and Guided Filtering"**, developed for the AP3132: Advanced Digital Image Processing course at Delft University of Technology.

## Overview
Image fusion combines complementary information from multiple source images into a single, more informative image. This project implements and compares two pixel-level multimodal medical image fusion methods:
1. **Wavelet-Based Fusion**: Inspired by Li, Manjunath, and Mitra. Uses the Discrete Wavelet Transform (DWT), area-based activity measurement, and majority filter consistency verification to fuse multiresolution subbands.
2. **Guided-Filtering-Based Fusion**: Proposed by Li, Kang, and Hu. Uses two-scale decomposition and guided filtering to refine saliency-based weight maps, prioritizing spatial consistency.

The methods are evaluated on registered CT-MRI and PET-MRI image pairs and compared against MATLAB's built-in `wfusimg()` baseline using Structural Similarity (SSIM) and Mutual Information (MI).

## Prerequisites
To run the code, you will need:
* **MATLAB** (with the **Wavelet Toolbox** installed).
* **DIPimage Toolbox** (Version 3.6.0 or compatible).

## Repository Structure
* **`script.m`**: The main execution script. Loads the datasets, preprocesses the images (including RGB to YCbCr conversion for PET data), executes both fusion algorithms, calculates objective metrics, and plots the visual comparisons.
* **`wavelet_fusion.m`**: Core function for the Wavelet Transform method. Handles DWT decomposition, subband fusion, and inverse DWT reconstruction.
* **`fuse_detail.m`**: Helper function for the wavelet method. Applies the area-based maximum selection rule and morphological consistency verification.
* **`gff_fusion.m`**: Core function for the Guided Filtering method. Handles two-scale decomposition, saliency measurement, and weighted reconstruction.
* **`guidedfilter.m`**: Helper function implementing the edge-preserving guided filter mathematics.
* **`dipstart.m`**: Initialization script to add the DIPimage toolbox to the MATLAB path.