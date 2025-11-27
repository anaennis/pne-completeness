If using this code, please cite Ennis et al. 2025 (doi:10.48550/arXiv.2511.11479)

This pipeline calculates the completeness fraction (recovery rate) for the detected Planetary Nebula (PNe) population in a given MUSE data cube. The process involves generating synthetic PNe, injecting them into a target image, running a detection routine on the synthetic image, and comparing the recovered sources to the input list.

The pipeline includes Automated Modules (non-interactive .py scripts) and Interactive Checkpoints (Jupyter notebooks for visualization and manual tuning).

Usage Instructions

(0. Optional: if dealing with a mosaic of images or images with weird shapes that make it hard to get the positions of the artificial sources right, use stitching.ipynb to create a new image)
1. Generate artificial sources and review: Open and run comp_gensrc.ipynb.
2. Run detection using SExtractor and match to the input using compl_match.ipynb
3. Create isophotal bins to estimate the completeness radially, and obtain completeness fractions per magnitude and per distance using completeness_genbin.ipynb
4. Plot the results usings comp_graph.ipynb
