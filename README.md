# Supporting-like cells are an alternative gonadal steroidogenic lineage that is conserved in amniotes

***Iván Barberá-Aura+, Wai-Yee Chung+, Emilie Dujardin, Alicia Hurtado, Mathieu Galmiche, Chloé Mayère, Maëva Guy, Béatrice Mandon-Pépin, Vedran Franke,  Yan Jaszczyszyn, Rafael D. Acemel, Serge Rudaz, Jennifer Mckey, Serge Nef, Eric Pailhoux, Darío G. Lupiáñez***

+These authors contributed equally: Iván Barberá-Aura, Wai-Yee Chung

Here we provide the code supporting the manuscript, mostly in the form of notebooks in Python and R. Below you can find an index relating the different notebooks with the analysis and figures they are relevant for.

1. [Preprocessing](Preprocessing). Quality control and standard data preprocessing using Scanpy functions for rabbit, mouse, human and turtle data. Batch correction with scVI.

2. [Trajectories](Trajectories). Generation of PAGA graphs and diffusion maps for female and male libraries of rabbit and mouse. Pseudotime analysis using Slingshot and gene expression dynamics analysis using dtwclust.

3. [Differential abundance](DA). Differential abundance analysis of rabbit, mouse, human and turtle data using milo.

4. [Differential expression](DEG). Differential expression and GEO analyses.

5. [LASSO](LASSO). LASSO modeling of rabbit cell types.

6. [Protein alignment](Protein_alignment). Alignment of rabbit PGER5 and human AKR1C3 proteins.

7. [cross-species comparisons](cross_species_comparisons). Comparative analyses across species using hdWGCNA and Metaneighbor.


