# Supporting-like cells are an alternative gonadal steroidogenic lineage that is conserved in amniotes

***Iván Barberá-Aura+, Wai-Yee Chung+, Emilie Dujardin, Alicia Hurtado, Mathieu Galmiche, Chloé Mayère, Maëva Guy, Béatrice Mandon-Pépin, Vedran Franke,  Yan Jaszczyszyn, Rafael D. Acemel, Serge Rudaz, Jennifer Mckey, Serge Nef, Eric Pailhoux, Darío G. Lupiáñez***

+These authors contributed equally: Iván Barberá-Aura, Wai-Yee Chung

[![DOI](https://zenodo.org/badge/DOI/10.64898/2026.05.25.726204.svg)](https://doi.org/10.64898/2026.05.25.726204)

![](./img/banner.png)

Here we provide the code supporting the manuscript, mostly in the form of notebooks in Python and R. 

## 1. Installation of required dependencies to reproduce the analyses

R and Python are installed on a Ubuntu 22.04.5 LTS server. 

R packages were installed using [renv](https://github.com/rstudio/renv) and the lockfiles to install the versions for each of the analyses are available on their respective folders. They can be installed using the following commands if the renv.lock file is present. 

```{r}
renv::init(bare = TRUE)
renv::restore()
```

Install time on an standard computer should not exceed 1 hour in total.

Required Python packages were installed using mamba. They can be installed using as a reference the yaml files available on their respective folders.

```{bash}
mamba create -f environment.yaml
```

Two custom packages from [rdacemel](https://gitlab.com/rdacemel/) were additionally used. The installation is described in their respective gitlab page. 

- [sorolla](https://gitlab.com/rdacemel/sorolla)
- [bacarisas](https://gitlab.com/rdacemel/bacarisas)

Install time on an standard computer should not exceed 1 hour in total.

## 2. Hardware used 

All analyses were done using an HPC server with 64 cores and 128 Gb of RAM. The training of SCVI models was performed using an NVIDIA GPU with 20Gb of VRAM. However, models can be trained with conventional CPUs (slower performance, see [scvi](https://github.com/scverse/scvi-tools)).

## 3. Datasets and intermediate files

Raw and mapped files are available at the GEO repository (GSE331375). Intermediate file needed to perform most of the rabbit data analyses is available at [zenodo repository](https://zenodo.org/badge/DOI/10.64898/2026.05.25.726204.svg). 

## 4. Demo

The provided code supports the results presented in the manuscript and consists of interactive notebooks; therefore, no demo is available. By following the notebooks, users can reproduce the analysis described in this work. If a smaller dataset is preferred, performing the analysis using a reduced number of libraries (GSE331375) can serve this purpose.

## 5. Instructions for use

Below you can find an index relating the different notebooks with the analysis and figures they are relevant for.

1. [Preprocessing](Preprocessing). Quality control and standard data preprocessing using Scanpy functions for rabbit, mouse, human and turtle data. Batch correction with scVI.

2. [Trajectories](Trajectories). Generation of PAGA graphs and diffusion maps for female and male libraries of rabbit and mouse. Pseudotime analysis using Slingshot and gene expression dynamics analysis using dtwclust.

3. [Differential abundance](DA). Differential abundance analysis of rabbit, mouse, human and turtle data using milo.

4. [Differential expression](DEG). Differential expression and GEO analyses.

5. [LASSO](LASSO). LASSO modeling of rabbit cell types.

6. [Protein alignment](Protein_alignment). Alignment of rabbit PGER5 and human AKR1C3 proteins.

7. [cross-species comparisons](cross_species_comparisons). Comparative analyses across species using hdWGCNA and Metaneighbor.


