# 1. パッケージの読み込み
library(tidyverse)
library(rgbif)
library(sf)
library(terra)
library(rnaturalearth)
library(ape)
library(picante)
install.packages("ftolr", repos = c("https://joelnitta.r-universe.dev", "https://cloud.r-project.org"))
library(ftolr)

# 保存用フォルダの作成
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# 2. GBIFからニュージーランドのシシガシラ科データを取得（3,720件）
gbif_res <- occ_search(
  scientificName = "Blechnaceae",
  country = "NZ",
  hasCoordinate = TRUE,
  basisOfRecord = "PRESERVED_SPECIMEN",
  year = "1980,2026",
  limit = 10000
)

# 生データをCSV保存
raw_data <- gbif_res$data
write_csv(raw_data, "data_raw/blechnaceae_nz_gbif.csv")

# 3. データのクリーニング（種名あり・NZ本土の座標範囲に限定）
clean_data <- raw_data %>%
  filter(!is.na(species)) %>%
  filter(
    decimalLongitude >= 165, decimalLongitude <= 179,
    decimalLatitude >= -48, decimalLatitude <= -33
  ) %>%
  mutate(taxon = str_replace_all(species, " ", "_")) %>%
  distinct(taxon, decimalLongitude, decimalLatitude)

# 4. 空間グリッド（0.5度メッシュ）の作成と群集行列（サイト×種）の生成
r_template <- rast(
  xmin = 165, xmax = 179,
  ymin = -48, ymax = -33,
  resolution = 0.5,
  crs = "EPSG:4326"
)

pts <- vect(clean_data, geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")
clean_data$cell_id <- cells(r_template, pts)[, "cell"]

comm <- clean_data %>%
  filter(!is.na(cell_id)) %>%
  distinct(cell_id, taxon) %>%
  mutate(presence = 1) %>%
  pivot_wider(names_from = taxon, values_from = presence, values_fill = 0) %>%
  column_to_rownames("cell_id") %>%
  as.matrix()

# 5. シダ植物系統樹（FTOL）の読み込みと種名マッチング
# ※授業のコードが ftol_tree の場合は tree <- ftol_tree に変更
tree <- ft_tree()
matched <- match.phylo.comm(phy = tree, comm = comm)

# 6. 系統的多様性（PD）と種数（SR）の計算
pd_res <- pd(samp = matched$comm, tree = matched$phy, include.root = FALSE) %>%
  rownames_to_column("cell_id") %>%
  mutate(cell_id = as.numeric(cell_id))

# グリッド中心座標の付与
grid_coords <- as.data.frame(xyFromCell(r_template, pd_res$cell_id))
pd_map_df <- bind_cols(pd_res, grid_coords)

# 7. 地図の描画と保存（NZ背景地図 + PD・SR）
nz_map <- ne_countries(scale = "medium", country = "New Zealand", returnclass = "sf")

p_pd <- ggplot() +
  geom_sf(data = nz_map, fill = "grey92", color = "grey50", linewidth = 0.3) +
  geom_tile(data = pd_map_df, aes(x = x, y = y, fill = PD), alpha = 0.9) +
  scale_fill_viridis_c(name = "PD") +
  coord_sf(xlim = c(165, 179), ylim = c(-48, -33)) +
  labs(
    title = "Phylogenetic Diversity (PD) of Blechnaceae in New Zealand",
    subtitle = "GBIF preserved specimens (1980-2026), 0.5-degree grid",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal()

ggsave("results/blechnaceae_nz_pd_map.png", plot = p_pd, width = 7, height = 8, dpi = 300)

p_sr <- ggplot() +
  geom_sf(data = nz_map, fill = "grey92", color = "grey50", linewidth = 0.3) +
  geom_tile(data = pd_map_df, aes(x = x, y = y, fill = SR), alpha = 0.9) +
  scale_fill_viridis_c(option = "plasma", name = "Species\nRichness") +
  coord_sf(xlim = c(165, 179), ylim = c(-48, -33)) +
  labs(
    title = "Species Richness (SR) of Blechnaceae in New Zealand",
    subtitle = "GBIF preserved specimens (1980-2026), 0.5-degree grid",
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal()

ggsave("results/blechnaceae_nz_sr_map.png", plot = p_sr, width = 7, height = 8, dpi = 300)
