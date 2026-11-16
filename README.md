# Chemically mediated plant--herbivore networks in diversified agroecosystems

This repository contains the model, simulations and figures for the manuscript:

**Phytochemical landscapes shape plant--herbivore networks and herbivore pressure in diversified agroecosystems**

Designing agricultural landscapes in which biodiversity contributes to autonomous pest control is a central challenge for agroecology. This project asks how phytochemical diversity (PD) and the structure of agroecosystems jointly shape herbivore pressure on crop plants. We combine chemically mediated plant--herbivore networks with spatially explicit herbivore movement to connect phytochemical differences among plants with herbivore pressure in crop neighborhoods.

## Biological system

We represent a diversified agroecosystem containing six plant species and six herbivore species, as follows:

| Community component | Representation in the model |
|---|---|
| Crop plants | Three crop species |
| Non-crop plants | One companion species and two naturally occurring plant species, coded as `spontaneous` in the scripts |
| Herbivores | Three crop specialists and three generalists in the focal manuscript analyses |
| Landscape | A `20 x 20` lattice in which each cell contains one plant individual |

In the code we cover a broad range of parameters and scenarios. However, for simplicity the manuscript focuses on a mixed herbivore assemblage because agroecosystems contain both specialists and generalist herbivores.

## Phytochemical landscapes

PD is represented through compound richness within plants and chemical overlap between crops and non-crop plants. These properties describe complementary dimensions of a phytochemical landscape. Compound richness within plants represents alpha-chemodiversity. Differences in compound composition among crops and non-crop plants contribute to beta-chemodiversity.

The plant chemical matrix, $\mathbf{C}$, contains two types of compounds:

- Three crop-associated compounds, with one focal compound assigned to each crop species.
- Six generalist compounds that can occur across plant types.

Each crop always produces its own crop-associated compound and produces each generalist compound with probability `0.3`. Each non-crop plant produces `k` generalist compounds and `n_cross` crop-associated compounds. Thus, `k` controls compound richness in non-crop plants and `n_cross` controls overlap in crop-associated chemistry between crops and non-crop plants.

The manuscript examines five focal PD scenarios:

| Scenario | `k` | `n_cross` | Biological interpretation |
|---|---:|---:|---|
| Crop-associated compounds only, full overlap | 0 | 3 | Non-crop plants produce all crop-associated compounds but no generalist compounds |
| Intermediate richness, full overlap | 4 | 3 | Non-crop plants are chemically richer but still produce all crop-associated compounds |
| High richness, full overlap | 6 | 3 | Non-crop plants produce all generalist and crop-associated compounds |
| Intermediate richness, no overlap | 4 | 0 | Non-crop plants produce four generalist compounds but no crop-associated compounds |
| High richness, no overlap | 6 | 0 | Non-crop plants produce all generalist compounds but no crop-associated compounds |

Throughout the manuscript and this README, **no overlap** means no overlap in crop-associated compounds (`n_cross = 0`). Crops and non-crop plants can still share generalist compounds in these scenarios.

## Chemically mediated networks

Herbivore responses are represented by herbivore-by-compound matrix, $\mathbf{H}$. Specialist herbivores respond positively to the crop-associated compound of their focal crop with probability `0.8` and negatively to non-focal crop-associated compounds with probability `0.7`. Generalist compounds produce weaker, unstructured responses. Each herbivore responds to a generalist compound with probability `0.4`, with attraction and repulsion equally likely.

We combine chemical profiles and herbivore responses into a herbivore-by-plant suitability network:

$$
\mathbf{S} = \mathbf{H}\mathbf{C}^{\top}.
$$

Positive values of $S_{hp}$ indicate that plant species $p$ is a net attractant for herbivore species $h$, whereas negative values indicate that the plant is a net repellent. We then obtain positive suitability weights as:

$$
\mathbf{W} = \exp(\mathbf{S}).
$$

The matrix $\mathbf{W}$ determines how herbivores choose among locally available plants.

## Agroecosystem structure

The manuscript compares six structured arrangements:

1. Diversified border with random crop placement.
2. Diversified border with crop blocks.
3. Crop blocks with diversified alleys.
4. Intercrop with diversified border.
5. Intercrop with diversified alleys.
6. Intercrop border with diversified alleys.

These arrangements change the neighborhood of crop plants. Crop blocks increase exposure to conspecific crop neighbors, whereas intercropping and diversified alleys expose crops more frequently to other plant species. Crop identities are randomized across crop blocks or intercrop sequence phases in each replicate. Non-crop cells are filled with equal probabilities among the companion plant and two naturally occurring plant species.

## Herbivore movement and pressure

We model herbivore movement as a Markov chain on the spatial lattice. From each cell, a herbivore can remain on its current plant or move to one of the four orthogonally adjacent cells. The probability that herbivore $h$ moves from cell $i$ to an accessible cell $j$ is:

$$
P_h(i \to j) =
\frac{W_{hj}}
{\sum_{\ell \in N_i} W_{h\ell}},
$$

where $N_i$ is the local neighborhood of cell $i$, including the focal cell itself. Herbivores therefore move preferentially toward chemically suitable plants, but all accessible cells remain possible destinations.

The stationary distribution, $\boldsymbol{\pi}_h$, gives the long-term frequency at which herbivore $h$ occurs on each cell. We interpret this distribution as herbivore pressure on plants in the landscape.

We compare chemically mediated pressure with a null model in which herbivores do not respond to plant chemistry. Under this model, all accessible cells are equally suitable, and the null stationary probability of cell $i$ is:

$$
\pi_i^0 =
\frac{n_i}{\sum_{\ell=1}^{L} n_\ell},
$$

where $n_i$ is the number of accessible cells in the neighborhood of cell $i$. This baseline accounts for spatial differences in accessibility between corner, edge and interior cells. Relative pressure above one indicates that chemistry redirects herbivores toward a plant group; relative pressure below one indicates that chemistry redirects herbivores away from it.

## Analytical partitioning

The analytical framework separates potential indirect effects generated by the plant--herbivore network from their expression in space. The mean herbivore pressure on plant species $p$ is:

$$
\overline{V}_p =
\sum_{q=1}^{n_P} G_{pq}M_{pq}^{\ast}.
$$

The spatial matrix, $\mathbf{G}$, measures how strongly plant species $q$ composes the neighborhood of focal plant species $p$, weighted by herbivore pressure under the null movement model. The interaction matrix, $\mathbf{M}^{\ast}$, measures how plant species $q$ changes herbivore pressure on plant species $p$ through shared herbivore responses.

To isolate effects that arise from the plant--herbivore network alone, we evaluate the indirect-effect matrix under a homogeneous landscape. The herbivore preference network is:

$$
P_{hp} =
\frac{W_{hp}}{\sum_{q=1}^{n_P} W_{hq}}.
$$

The plant indirect-effect matrix is:

$$
R_{pq} =
\frac{(\mathbf{P}^{\top}\mathbf{P})_{pq}}
{n_H/n_P^2}.
$$

Values of $R_{pq}$ above one indicate that two plants share more herbivore preference than expected under uniform preference. Values below one indicate that they share less preference than expected. Diagonal crop entries measure crop self-reinforcement, in which herbivores attracted to a crop also tend to occur on neighboring individuals of the same crop species.

The contribution of a neighboring species $q$ to crop pressure in a particular landscape is computed from:

$$
E_{pq} = G_{pq}(M_{pq}^{\ast}-1).
$$

Thus, a potential indirect effect changes crop pressure only when the relevant neighboring plant occurs around crops in the agricultural landscape.

## Manuscript figures

| Figure | Biological question | Active script | Main output |
|---|---|---|---|
| Figure 1 | How do PD scenarios and agroecosystem structure affect relative herbivore pressure on crops and non-crops? | `scripts/figure_1_simulations.R` | `figures/figure_1_simulations.pdf` |
| Figure 2 | How does PD reshape herbivore preferences and plant--plant indirect effects? | `scripts/figure_2_networks.R` | `figures/figure_2_networks.pdf` |
| Figure 3 | How does agroecosystem structure reshapes how plant--plant indirect effects drive crop pressure? | `scripts/figure_3_spatial_networks.R` | `figures/figure_3_spatial_networks.pdf` |

## Code and manuscript scope

The simulation scripts covers a broader parameter range than the main manuscript figures. The full code explores:

- `k = 0, ..., 6` generalist compounds in non-crop plants.
- `n_cross = 0, ..., 3` crop-associated compounds in non-crop plants.
- Specialist-only, generalist-only and mixed herbivore assemblages.
- Six structured agricultural landscapes and one random arrangement.

For simplicity, in the manuscript we focused on the mixed herbivore assemblage, five PD scenarios and the six structured agroecosystems, with Figure 3 emphasizing four spatial structures and two contrasting PD scenarios.

## Repository structure

```text
Cosmo_et_al_PD_agroecosystem/
|-- src/
|   |-- project_settings.R                 # Community, scenarios and arrangement definitions
|   |-- project_labels.R                   # Plot labels and colour palettes
|   |-- define_compound_classes.R          # Crop-associated and generalist compounds
|   |-- gen_C_matrix.R                     # Plant-by-compound matrix C
|   |-- gen_H_matrix.R                     # Herbivore-by-compound matrix H
|   |-- gen_networks.R                     # Chemically mediated network ensembles
|   |-- create_landscape.R                 # Spatial landscape generator
|   |-- grid_neighbourhoods.R              # Local movement neighborhoods
|   |-- transition_matrices.R              # Markov transition matrices
|   |-- get_stationary.R                   # Stationary distribution solver
|   |-- stationary_distributions.R         # Stationary distributions across runs
|   |-- neutral_movement_baseline.R        # Null spatial pressure
|   |-- spatial_simulation_helpers.R       # Landscape replicate runner
|   |-- load_network_bundle.R              # Loads saved network sets
|   |-- compute_network_metrics.R          # P and R network metrics
|   `-- analytical_spatial_predictions.R   # G, M* and E partitioning
|-- scripts/
|   |-- main_simulations_theoretical.R     # Spatial simulations
|   |-- postprocess_spatial_simulations.R  # Simulation summaries
|   |-- figure_1_simulations.R             # Main Figure 1
|   |-- figure_2_networks.R                # Main Figure 2
|   |-- figure_3_spatial_networks.R        # Main Figure 3
|   |-- table_1_spatial_arrangements.R     # Main Table 1
|   |-- figure_spatial_networks_supplementary.R  # Figure 3 for the two remaining arrangements
|   |-- validate_analytical_prediction.R   # Analytical validation
|   |-- sensitivity_chemical_contrast.R    # Sensitivity analysis of chemical contrast
|   |-- figure_sensitivity_chemical_contrast.R   # Figure of the chemical contrast analysis
|   |-- sensitivity_parameters.R           # Sensitivity analysis of network parameters
|   `-- figure_sensitivity_parameters.R    # Figure of the parameter sensitivity analysis
|-- outputs/                               # Saved RDS results
|-- figures/                               # Generated figures
```

## Running the analyses

The workflow is written in R. From the project root, install the required packages:

```r
install.packages(c(
  "here",
  "dplyr",
  "purrr",
  "furrr",
  "future",
  "ggplot2",
  "ggpubr",
  "patchwork"
))
```

Within this project, we already provide the files needed to reproduce Figures 1, 2 and 3. These same files, as well as the ones covering a broader parameter space can be obtained running the simulations:

```r
source("scripts/main_simulations_theoretical.R")
```

and then summarizing the raw simulation results:

```r
source("scripts/postprocess_spatial_simulations.R")
```

To generate the manuscript figures, run the following scripts:

```r
source("scripts/figure_1_simulations.R")
source("scripts/figure_2_networks.R")
source("scripts/figure_3_spatial_networks.R")
```

Figure 3 shows four of the six spatial arrangements. The same figure for the two remaining arrangements, which is shown in the Supplementary Information, is generated after Figure 3 because it uses the same scales:

```r
source("scripts/figure_spatial_networks_supplementary.R")
```

Table 1 describes the neighborhood of crop plants in each spatial arrangement, in numbers of plants:

```r
source("scripts/table_1_spatial_arrangements.R")
```

We also provide a script that validate our analytical partitioning against exact Markov chain stationary distributions:

```r
source("scripts/validate_analytical_prediction.R")
```

We further provide a sensitivity analysis that tests the mechanism of chemical contrast. The first script follows herbivore preferences along the full gradient of compound richness of non-crop plants, and repeats the analysis with a larger pool of generalist compounds. The second script builds the corresponding figure:

```r
source("scripts/sensitivity_chemical_contrast.R")
source("scripts/figure_sensitivity_chemical_contrast.R")
```

Finally, we provide a sensitivity analysis of the parameters that generate the plant--herbivore networks. The first script varies one parameter at a time, and the second script builds the corresponding figure:

```r
source("scripts/sensitivity_parameters.R")
source("scripts/figure_sensitivity_parameters.R")
```

We already provide the summarized results of the two sensitivity analyses (`outputs/sensitivity_chemical_contrast.rds` and `outputs/sensitivity_parameters.rds`). Therefore, the two figures can be generated by running only the second script of each analysis.

The simulation workflow saves raw and summarized outputs in `outputs/spatial_simulations/`. Figure-specific analytical results are saved in `outputs/`, and manuscript figures are saved in `figures/`.
