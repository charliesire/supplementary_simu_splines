---
title: "Supplementary Material: Uncertainty Quantification of Spline Predictors on Compact Riemannian Manifolds"
output: html_document
---

This repository contains the **Supplementary Material** for the article *"Uncertainty Quantification of Spline Predictors on Compact Riemannian Manifolds"*, that consists in the data and code used to generate the results.

# Repositories

- **`utils_harmonics.R`** – Functions for the method using **spherical harmonics**.  
- **`utils_matrix_triangu.R`** – Functions to build the different matrices associated with the triangulation, e.g., \(M\), \(F\), and \(A_n\).  
- **`utils_splines.R`** – Functions for **spline prediction**, **likelihood estimation** and **simulations** using the finite-element method.
- **`utils_optim.R`** – Functions to **optimize a function** using CMA-ES.  

- **`utils_plot.R`** – Functions to **plot results in R**.  
- **`utils_plot_python.py`** – Functions to **plot results in Python**, especially for 3D visualizations.

### Sub-repositories

Two sub-folders implement the methods on specific manifolds:

1. **`cylinder`** – Codes for the method on the cylinder.  
2. **`sphere`** – Codes for the method on the sphere.  

Each of these sub-repositories contains:

- A **Jupyter notebook (`.ipynb`)** with the implementation.  
- **Results folders**: `first_scenario` and `second_scenario`.  
- **`plot_3d.ipynb`** – Notebook providing the 3D plots featured in the article.
