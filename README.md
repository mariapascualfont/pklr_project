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
	- ala_scan.py: to perform the Ala-scanning (atom-removal approach) of the interface residues and calculate the ΔΔG of each mutation
	- ala_scan_results: contains the results from the previous script (ala_scan_all.csv, one csv per chain pair and hotspots.csv)
	- visualize_ala_scan.py: to generate plots to visualize the results of the Ala-scanning
	- ala_scan_figures: contains the figure results from the previous script
	- specific_interactions.py: to classify the interactions (salt bridges, H-bonds, hydrophobic contacts) of the Ala-scanning hotspots and to generate the PyMOL scripts
	- interaction_results: contains the results from the previous script (interaction tables in csv, 2vgb_pymol.pdb and one show_hotspots_<pair>.pml per chain pair)


- variants:
  - neutral_variants.py: script to filter or process neutral variants
  - run_variants.py: script to run variant energyanalysis workflows
  - select_variants.py: script to select variants of interest
  - split_chains.py: script to split protein chains for downstream analysis
  - mutants_work<MUTANT>/energy_results/summary.csv: selectively tracked per-mutant energy summaries
- foldx:
  - molecules: FoldX molecule definition files (6HA.json, 6HC.json, 6HG.json, 6HT.json, AMe.json, CMe.json, DU.json, GMe.json, RA.json, RC.json, RG.json, RU.json, TTP.json, U.json, and UMe.json)


File suffixes:

- .py : python language
- .pml : PyMOL macro language
- .csv : comma-separated-values
- .pdbqt : PDB with partial charges and AutoDock
- .vdwprm : Van der Waals parameters
- .pdb : Protein Data Bank format (coordinates)
- .png: Portable Network Graphics image (figuresplots)
- .json: JavaScript Object Notation (moleculeconfiguration data)
