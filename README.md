# PYRUVATE KINASE (PKLR) PROJECT

This repository contains the scripts used and files generated for the Energy Analysis Project of Biophysics Course 2026-27. The members of the grouop are Marc Bachs Sanchez, Yijie Shao Feng and Maria Pascual Font. 

The contents of this repository are organized in folders. 

- interface_residues:
	- distance_cutoff.pml: to observe different distance cutoffs in PyMOL for a qualitative assessment
	- identify_interface.py: to select the residues at the chosen cutoff
	- interface_results:
		- interface_residues_by_chain.csv: the results, separated by chain
		- interface_residues_by_pair.csv: the results, separated by chain pair
	- show_interfaces.pml: to observe the selected residues in PyMOL
	- visualize_interface.py: to generate plots to observe the distribution of selected residues
	- interface_visualizations: contains the results of the previous script

  
- energy_model
	- provided_files: contains the files in the original Github repository that were used for the setup
	- 2vgb_params.pdbqt: the resulting coordinates file from GROMACS
	- 2vgb_params.vdwprm: the resulting VdW parameters file from GROMACS
	- interface_energy.py: to calculate the energies for the interface residues and the entire subunits
	- energy_results: contains the results from the previous script
	- visualize_energies.py: to generate plots to visualize the results of energy calculations
	- energy_results_figures: contains the figure results from the previous script 



File suffixes:

- .py : python language
- .pml : PyMOL macro language
- .csv : comma-separated-values
- .pdbqt : PDB with partial charges and AutoDock
- .vdwprm : Van der Waals parameters
