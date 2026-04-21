# Additional dataset analysis workflow

## Overview
This directory contains the additional dataset version of the robustness evaluation workflow for spatial transcriptomics deconvolution methods. The structure follows the same modular layout as the main repository, covering single-cell reference generation, spatial transcriptomics simulation, deconvolution, metric calculation, and post-analysis plotting.

## Contents of the current directory
- **1_Generate\_sc\_ref\_data:** This module generates the processed single-cell reference dataset for the additional dataset analysis and derives reference versions for the supported cell type removal scenarios. These outputs are used downstream for simulated ST generation and deconvolution benchmarking.
- **2\_Simulating\_ST_data:** This module generates simulated spatial transcriptomics data from the processed single-cell reference dataset. For the additional dataset workflow, the scripts are used to create the ST dataset(s) that serve as input to downstream deconvolution analyses.
- **3\_ST_methods:** This module contains standalone scripts for the supported deconvolution methods and shell scripts to execute method runs across scenarios. It stores deconvolution outputs and execution logs for the additional dataset benchmarking workflow.
- **4\_Analysis_results:** This module calculates evaluation metrics and derived summaries from the deconvolution outputs, including JSD, RMSE, cell type reassignment, and per-cell-type error summaries. These outputs are used as inputs to the final figures and tables in Module 5.
- **5\_Post\_analysis_work:** This module generates the final figures, comparison plots, and additional post-analysis outputs for the additional dataset workflow. It includes scripts for JSD/RMSE plots, reassignment figures, correlation plots, ranking summaries, combined plots, and statistical comparisons.

## How this directory is used
Run the modules in numerical order. In most cases each module starts from its `Code/` directory by executing `Rscript Init_env.R` first and then the relevant analysis scripts. Intermediate outputs from one module are used as inputs for downstream modules.

## Notes
- This directory is part of the modular workflow used for the additional dataset analysis.
- The numbering of the top-level modules reflects the recommended execution order.
