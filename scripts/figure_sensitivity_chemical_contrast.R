#----------------------------------------------------------#
#-figure_sensitivity_chemical_contrast.R-------------------#
#----------------------------------------------------------#
#
# Figure of the sensitivity analysis that tests the mechanism of
# chemical contrast.
#
# The figure follows four quantities along the compound richness of
# non-crop plants, for the pool of six generalist compounds of the main
# analyses and for a pool of 12 generalist compounds:
#
#   a. Chemical contrast among non-crop plants.
#
#   b. Proportion of herbivores attracted to at least one non-crop
#      plant.
#
#   c. Preference of herbivores for crops.
#
#   d. Crop self-reinforcement.
#
# Input  : outputs/sensitivity_chemical_contrast.rds
# Output : figures/sensitivity_chemical_contrast.pdf
#          figures/sensitivity_chemical_contrast.png

library(here)
library(ggplot2)
library(ggpubr)
library(patchwork)


#-----------------------------#
#-Settings--------------------#
#-----------------------------#

dir.create(here("figures"), showWarnings=FALSE, recursive=TRUE)

contrast_file <- here("outputs", "sensitivity_chemical_contrast.rds")

if (!file.exists(contrast_file))
  stop("outputs/sensitivity_chemical_contrast.rds was not found. ",
       "Run scripts/sensitivity_chemical_contrast.R first.")

contrast_summary <- readRDS(contrast_file)

# The pool used in the main analyses is the focal series (black, solid
# lines). The larger pool is the reference (gray, dashed lines).
pal_pool <- c("Pool of 6 compounds"="black", "Pool of 12 compounds"="grey55")
lty_pool <- c("Pool of 6 compounds"="solid", "Pool of 12 compounds"="dashed")


#-----------------------------#
#-Panel factory---------------#
#-----------------------------#

# Factory for one panel of the richness gradient.
#
# Arguments:
#   variable  - column of contrast_summary to plot
#   y_label   - y-axis title
#   show_xlab - whether to draw the x-axis title
#   guide     - optional y value of a dotted reference line
#   y_limits  - y-axis limits
plot_richness_gradient <- function(variable, y_label, show_xlab=TRUE,
                                   guide=NULL, y_limits=NULL) {

  p <- ggplot(contrast_summary)

  if (!is.null(guide))
    p <- p + geom_hline(yintercept=guide, linetype="dotted",
                        color="grey40", linewidth=0.5)

  p <- p +
    geom_line(aes(x=k, y=.data[[variable]], color=pool, linetype=pool),
              linewidth=1.3) +
    geom_point(aes(x=k, y=.data[[variable]], fill=pool),
               shape=21, color="black", size=3) +
    scale_color_manual(values=pal_pool) +
    scale_fill_manual(values=pal_pool) +
    scale_linetype_manual(values=lty_pool) +
    scale_x_continuous(breaks=seq(0, 12, 2)) +
    coord_cartesian(ylim=y_limits) +
    xlab("Generalist compounds per non-crop plant") +
    ylab(y_label) +
    theme_pubr(base_size=16) +
    theme(legend.position="none")

  if (!show_xlab) p <- p + theme(axis.title.x=element_blank())

  return(p)
}


#-----------------------------#
#-Panels----------------------#
#-----------------------------#

# The panels follow the order of the mechanism. Chemical contrast among
# non-crop plants is highest at intermediate richness (a), where the
# largest proportion of herbivores is attracted to a non-crop plant (b).
# Herbivores that are not attracted to any non-crop plant concentrate
# on crops (c) and increase crop self-reinforcement (d).
p1.1 <- plot_richness_gradient(
  "contrast",
  "Chemical contrast among\nnon-crop plants",
  show_xlab=FALSE,
  y_limits=c(0, 1)
)

p1.2 <- plot_richness_gradient(
  "attracted",
  "Herbivores attracted to at\nleast one non-crop plant",
  show_xlab=FALSE,
  y_limits=c(0, 0.7)
) +
  annotate("text", x=5.6, y=0.17, label="Pool of 6 compounds",
           color="black", size=5, hjust=0) +
  annotate("text", x=5.6, y=0.08, label="Pool of 12 compounds",
           color="grey45", size=5, hjust=0)

p1.3 <- plot_richness_gradient(
  "crop_preference",
  "Herbivore preference\nfor crops",
  guide=0.5,
  y_limits=c(0.47, 0.57)
)

p1.4 <- plot_richness_gradient(
  "self_reinforcement",
  "Crop self-reinforcement",
  y_limits=c(1.8, 2.6)
)


#-----------------------------#
#-Building and saving figure--#
#-----------------------------#

fig <- (p1.1 + p1.2) / (p1.3 + p1.4) +
  plot_annotation(tag_levels="a") &
  theme(plot.tag=element_text(face="bold", size=24))

ggsave(
  filename=here("figures", "sensitivity_chemical_contrast.pdf"),
  plot=fig,
  width=11,
  height=8.5,
  device=cairo_pdf
)

ggsave(
  filename=here("figures", "sensitivity_chemical_contrast.png"),
  plot=fig,
  width=11,
  height=8.5,
  dpi=300
)

cat("Figure saved to figures/sensitivity_chemical_contrast.pdf\n")
