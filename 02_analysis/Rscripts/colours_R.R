# Shared colours for all R figures
# SBA: original colours from Schumacher et al. (2022), PANGAEA 10.1594/PANGAEA.946690,
#      field ColCode in the SBA dataset
sba_cols <- c("SBA I"    = "#486F37", "SBA II"  = "#982F2F", "SBA III" = "#4E8DE4",
              "SBA IV"   = "#D3AD13", "SBA V"   = "#0B17F9", "SBA VI"  = "#80ACB8",
              "SBA VII"  = "#73E2E7", "SBA VIII"= "#A6C386", "SBA IX"  = "#D8FBD8")

# Environmental cluster: C1 changed (previously #2a78d6 = practically identical to SBA IV)
cluster_cols <- c("C1" = "#8C510A", "C2" = "#eda100", "C3" = "#e87ba4", "C4" = "#1baf7a")

# If the SBA column only contains Roman numerals ("I", "II", ...):
# names(sba_cols) <- sub("SBA ", "", names(sba_cols))

# in jedem Plot:
#   scale_colour_manual(values = sba_cols)   bzw.   scale_fill_manual(values = sba_cols)
#   labs(title = NULL, subtitle = NULL)
#   theme_bw(base_size = 11) + theme(plot.margin = margin(5, 15, 5, 5))
