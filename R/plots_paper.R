#Updated to add plot saving and a few bug fixes

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(sf)
library(biscale)
library(ggspatial)
library(cowplot)
library(forcats)
library(refdb)

# Create output folder
output_dir <- "plots"
if (!dir.exists(output_dir)) dir.create(output_dir)


### Figure 1 - Treemaps


main_edna_taxa <- c("Ephemeroptera", "Plecoptera", "Coleoptera", "Diptera",
                    "Unclassified", "Calanoida", "Vannellidae undef. order")

treemap_edna <- res_edna %>%
  colSums() %>%
  enframe(name = "OTU", value = "n") %>%
  mutate(n = round(n * 1/min(n))) %>%
  mutate(nk = map2(OTU, n, ~rep(.x, each = .y))) %>%
  unnest(nk) %>%
  left_join(cdm_OTU97_expanded) %>%
  replace_na(list(order = "Unclassified")) %>%
  mutate(order = ifelse(order %in% main_edna_taxa, order, "Other")) %>%
  refdb::refdb_set_fields(taxonomy = c(
    "superkingdom" = "superkingdom",
    "kingdom" = "kingdom",
    "phylum" = "phylum",
    "class" = "class",
    "order" = "order",
    "family" = "family",
    "genus" ="genus",
    "species" = "OTU")) %>%
  refdb::refdb_plot_tax_treemap(cols = c("order", "OTU"), freq_labels = c(0.01, 1))

main_KN_taxa <- c("Ephemeroptera", "Gastropoda", "Oligochaeta", "Trichoptera",
                  "Plecoptera", "Coleoptera", "Amphipoda", "Diptera")

treemap_KN <- res_KN %>%
  colSums() %>%
  enframe(name = "taxon", value = "n") %>%
  mutate(n = round(n * 1/min(n))) %>%
  mutate(nk = map2(taxon, n, ~rep(.x, each = .y))) %>%
  unnest(nk) %>%
  left_join(KN_cdm_IBCH %>% distinct(taxon, .keep_all = TRUE)) %>%
  mutate(group_2 = ifelse(group_2 %in% main_KN_taxa, group_2, "Other")) %>%
  refdb::refdb_set_fields(taxonomy = c("class" = "group_1",
                                       "order" = "group_2",
                                       "family" = "taxon")) %>%
  refdb::refdb_plot_tax_treemap(cols = c("group_2", "taxon"))

fig1 <- treemap_KN + treemap_edna
ggsave(filename = file.path(output_dir, "Figure_1_treemaps.png"),
       plot = fig1, width = 12, height = 6, dpi = 300)


# Figure 2 - Accuracy barplot


fig2 <- all_dat_LU %>%
  filter(predicted == status) %>%
  mutate(model = c("Morpho-taxonomy", "Null", "eDNA", "Exclude")) %>%
  filter(model != "Exclude") %>%
  unnest(metrics_summary) %>%
  ggplot(aes(x = model, y = mean, ymin = mean - std_err, ymax = mean + std_err)) +
  geom_bar(position = position_dodge(), stat = "identity") +
  geom_errorbar(position = position_dodge(0.9), width = 0.3) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(labels = scales::percent) +
  xlab("Model") +
  ylab("Average accuracy") +
  theme_bw()
ggsave(filename = file.path(output_dir, "Figure_2_accuracy.png"),
       plot = fig2, width = 6, height = 6, dpi = 300)


# Figure 3 - Map


# Prepare bi-class data
sample_location_bi <- sample_location %>%
  select(site_code, status_q50, method, success_rate, geometry) %>%
  pivot_wider(names_from = method, values_from = success_rate) %>%
  biscale::bi_class(KN_IBCH, eDNA, style = "equal", dim = 4) %>%
  sf::st_set_geometry("geometry")

# Rhine catchment and Switzerland
rhein_catchment <- sf::read_sf("geology/EZG_Gewaesser.gpkg", layer = "Teileinzugsgebiet") %>%
  sf::st_zm(drop = TRUE, what = "ZM") %>%
  sf::st_transform(21781) %>%
  filter(FLUSSGB %in% c("Rhein", "Aare", "Reuss", "Limmat")) %>%
  sf::st_union(is_coverage = TRUE)

switzerland <- sf::read_sf("data/Switzerland_shapefile/swissBOUNDARIES3D_1_3_TLM_LANDESGEBIET.shp") %>%
  sf::st_zm(drop = TRUE, what = "ZM") %>%
  sf::st_transform(st_crs(rhein_catchment))

rhein_catchment <- sf::st_intersection(rhein_catchment, switzerland) %>%
  sf::st_union(is_coverage = TRUE)

# Rivers
CH_rivers <- c(
  "data/Switzerland_shapefile/K4_flusyyyymmdd/k4flusyyyymmdd11_ch2007.shp",
  "data/Switzerland_shapefile/K4_flusyyyymmdd/k4flusyyyymmdd22_ch2007.shp",
  "data/Switzerland_shapefile/K4_flusyyyymmdd/k4flusyyyymmdd33_ch2007.shp",
  "data/Switzerland_shapefile/K4_flusyyyymmdd/k4flusyyyymmdd44_ch2007.shp",
  "data/Switzerland_shapefile/K4_flusyyyymmdd/k4flusyyyymmdd55_ch2007.shp"
) %>%
  map(sf::read_sf) %>%
  map(~ sf::st_zm(.x, drop = TRUE, what = "ZM")) %>%
  map(~ sf::st_transform(.x, st_crs(rhein_catchment))) %>%
  bind_rows() %>%
  sf::st_intersection(rhein_catchment)

# Lakes
CH_lakes <- c(
  "data/Switzerland_shapefile/K4_seenyyyymmdd/k4seenyyyymmdd11_ch2007Poly.shp",
  "data/Switzerland_shapefile/K4_seenyyyymmdd/k4seenyyyymmdd22_ch2007Poly.shp"
) %>%
  map(sf::read_sf) %>%
  map(~ sf::st_zm(.x, drop = TRUE, what = "ZM")) %>%
  map(~ sf::st_transform(.x, st_crs(rhein_catchment))) %>%
  bind_rows() %>%
  sf::st_intersection(rhein_catchment)

# Plot map + legend
map_plot <- ggplot() +
  geom_sf(data = switzerland, fill = "grey", color = NA) +
  geom_sf(data = rhein_catchment, fill = NA, size = 0.2) +
  geom_sf(data = CH_rivers, color = "lightblue", size = 0.3) +
  geom_sf(data = CH_lakes, fill = "lightblue", size = NA) +
  geom_sf(aes(color = bi_class, shape = status_q50), data = sample_location_bi, size = 2.5) +
  biscale::bi_scale_color(pal = "GrPink2", dim = 4) +
  theme_bw() +
  ggspatial::annotation_scale(location = "br", width_hint = 0.15) +
  ggspatial::annotation_north_arrow(location = "tl", width = unit(1, "cm")) +
  labs(shape = "Status") +
  guides(color = "none")

legend_plot <- biscale::bi_legend(
  pal = "GrPink2",
  dim = 4,
  xlab = "Morphotaxonomy",
  ylab = "eDNA",
  size = 8,
  arrows = FALSE,
  breaks = list(bi_x = c("0%", "50%", "", "100%"),
                bi_y = c("0%", "50%", "", "100%"))
)

fig3 <- cowplot::ggdraw() +
  cowplot::draw_plot(map_plot, 0, 0, 1, 1) +
  cowplot::draw_plot(legend_plot, 0.79, 0.12, 0.25, 0.25)

ggsave(file.path(output_dir, "Figure_3_map.png"), fig3, width = 8, height = 7, dpi = 300)


# Figure 4 - Variable Importance


fig4 <- all_dat_LU %>%
  filter(null_mod == FALSE, predicted == status) %>%
  select(method, var_imp) %>%
  mutate(method = c("Morpho-taxonomy", "eDNA")) %>%
  unnest(var_imp) %>%
  group_by(method) %>%
  slice_max(order_by = mean_varimp, n = 10) %>%
  mutate(name = str_remove_all(name, "`")) %>%
  left_join(cdm_OTU97_expanded, by = c("name" = "OTU")) %>%
  left_join(select(KN_cdm_IBCH, group_1, group_2, taxon) %>% distinct(),
            by = c("name" = "taxon")) %>%
  mutate(lowest_taxa = ifelse(str_starts(lowest_taxa, "[0-9]"), "Unclassified", lowest_taxa)) %>%
  mutate(lowest_taxa = ifelse(lowest_level > 5, paste0(order, ": ", lowest_taxa), lowest_taxa)) %>%
  mutate(lowest_taxa = ifelse(!is.na(lowest_level), paste0(name, " (", lowest_taxa, ")"), lowest_taxa)) %>%
  mutate(lowest_taxa = ifelse(is.na(lowest_level), paste0(group_2, ": ", name), lowest_taxa)) %>%
  ggplot() +
  geom_col(aes(fct_reorder(lowest_taxa, mean_varimp), mean_varimp)) +
  facet_wrap(vars(method), scales = "free", ncol = 2) +
  coord_flip() +
  xlab("") + ylab("Variable Importance") +
  theme(axis.title = element_blank()) +
  theme_bw()
ggsave(file.path(output_dir, "Figure_4_varimp.png"), fig4, width = 10, height = 6, dpi = 300)


# Figure SI-1 - Land use histogram


figSI1 <- landuse_all %>%
  filter(layer == "LU18_10") %>%
  mutate(description = case_when(
    description %in% c("Aires de bâtiments","Surfaces de transport","Surfaces d'infrastructure spéciale") ~ "Urban",
    description %in% c("Arboriculture, viticulture, horticulture","Cultures fourragères et de plein champ") ~ "Agriculture",
    description %in% c("Forêt (exploitation agricole non comprise)","Alpages") ~ "Natural"
  )) %>%
  filter(!is.na(description)) %>%
  mutate(description = paste0("fraction_", description)) %>%
  group_by(layer, site_code, description) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(layer, site_code) %>%
  mutate(lu_prop = n/sum(n)) %>%
  ungroup() %>%
  select(site_code, description, lu_prop) %>%
  pivot_wider(names_from = description, values_from = lu_prop) %>%
  filter(site_code %in% common_sites) %>%
  mutate(across(starts_with("fraction_"), ~ ifelse(is.na(.x), 0, .x))) %>%
  ggplot() +
  geom_histogram(aes(fraction_Natural), bins = 20) +
  geom_vline(aes(xintercept = median(.data$fraction_Natural))) +
  scale_x_continuous(labels = scales::percent) +
  theme_bw() +
  xlab("Proportion of natural land use") +
  ylab("Number of sites")

ggsave(file.path(output_dir, "Figure_SI1_landuse.png"), figSI1, width = 6, height = 5, dpi = 300)