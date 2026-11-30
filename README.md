Supplementary material for the article:

#### Global and Local Sensitivity Analysis of a Minimal T-Cell Activation Model to Inform Experimental Design for Cytokine Release
Authors: Darian Elia Tennessee Schirr<sup>1,2</sup>, Jan-Erik Busse<sup>1</sup>, Andreas Reichel<sup>1</sup>

Affiliations: 

<sup>1</sup> Preclinical Modeling & Simulation, Preclinical Development, Bayer AG, Berlin, Germany

<sup>2</sup> Institute of Pathology, Charité-Universitätsmedizin Berlin, Berlin, Germany

## Included files

#### (i) Complete Morris analysis code for the T-cell activation model 

#### (ii) Complete Sobol analysis code for the T-cell activation model 

#### (iii) Shiny app code for the T-cell activation model
Explore parameter interdependencies through dose-response curves by simultaneous adjustment of multiple parameters.
To display images, download www folder with both png files and place in the same directory as the Shiny app code.

#### (iv) Local sensitivity analysis

## How to reproduce
Run each script top to bottom in a fresh R session. Code parts within a script depend on earlier parts. Different scripts do not depend on each other.
Parameter names in the code: lambda = k<sub>amp</sub>, my = k<sub>inh</sub>, phi = k<sub>lim</sub>, deltaYmax = k<sub>act</sub>M<sub>max</sub> (k<sub>on</sub>, k<sub>off</sub>, k<sub>p</sub> unchanged).

#### (i) Morris
Part 1: Morris indices with 95% confidence intervals (Fig. 2, Fig. S3, Table S5). Part 2: µ* over trajectories plot (Fig. S2).

#### (ii) Sobol
Part 1: S<sub>i</sub>, S<sub>Ti</sub>, and D<sub>ij</sub> from 25 Owen-scrambled replicates, with bootstrap-t confidence intervals (Fig. 3). Part 2: S<sub>Ti</sub> over sample size (Fig. S4). Part 3: Robustness to sampling ranges and input distributions (Tables S3–S4). Especially part 2 is computationally demanding, it can be skipped to execute part 3.

Table S2 (sensitivity to R(0)) requires a code change: in Part 1 of the Sobol script, set the default R0 = 50 in both steady_state_P() and max_P_over_L() to 1e-3, 0.1, 1, 5e3, or 5e5 and re-run Part 1 once per value (R(0) = 50 is the reference run). S<sub>Ti</sub> values and ranks are taken from the printed sobol_table.

#### (iii) Shiny app
Open in RStudio and select Run App (Figs. S5–S7).

#### (iv) Local analysis
Single and pairwise perturbations (Fig. 4, Fig. 5, Tables S6–S7).

## License 
This project is licensed under the terms of GPLv3.

