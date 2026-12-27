# Figures

Each figure is written as a PDF with vector text and embedded fonts, and as a PNG at 600 dpi (900 dpi for the schematic). File names describe the content; the table gives the figure number in the manuscript and its Supporting information.

| File | Manuscript | Script |
| --- | --- | --- |
| `framework_schematic` | Figure 1 | `analysis/t37_plot_schematic.R` |
| `harm_map_ls0.376` | Figure 2 (balanced scenario) | `analysis/t33_plot_harm.R 0.376` |
| `harm_map_ls1` | not in the manuscript (latent-dominated scenario) | `analysis/t33_plot_harm.R 1` |
| `harm_prevalence_preserving` | Figure S1 | `analysis/t34_plot_manuscript.R` |
| `map_transfer` | Figure 3 | `analysis/t35_plot_maps.R` |
| `spread_skill` | Figure 4 | `analysis/t34_plot_manuscript.R` |
| `map_uncertainty` | Figure 5 | `analysis/t35_plot_maps.R` |
| `maps_by_n_predictions` | Figure S2 | `analysis/t36_plot_maps_by_n.R` |
| `maps_by_n_errors` | Figure S3 | `analysis/t36_plot_maps_by_n.R` |
| `maps_by_n_uncertainty` | Figure S4 | `analysis/t36_plot_maps_by_n.R` |

The map figures and the schematic show single simulated data sets chosen before any map was drawn. They illustrate the replicated results and are not evidence in themselves.

Colours keep one meaning across figures: vermilion, blue and green for the source-only, pooled and combined models; the blue-green ramp for the probability of occurrence; the red-purple ramp for error and interval half-width.
