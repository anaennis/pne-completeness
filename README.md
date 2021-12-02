# pne-completeness

- comp_gensrc loads generate_comp and creates text files with positions, magnitudes and velocities for fake sources to be added
- compl_matchslices adds the weighted noise extension to the output from mkobjects and generates the commands for sextractor. then it loads the catalogues and matches the detections to the originals
- completeness_genbin creates the radial bins to estimate the completeness based on the original pne detections, loads all files and calculates the completeness for an individual slice
- comp_graph plots completeness results
