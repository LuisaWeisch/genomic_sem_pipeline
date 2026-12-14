library(ggplot2)

# Read the eigenvalues saved earlier
eig <- read.csv("results/ldsc_all_traits/efa_eigenvalues.csv")

ggplot(eig, aes(x = factor, y = eigenvalue)) +
  geom_line() +
  geom_point(size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +   # Kaiser criterion
  scale_x_continuous(breaks = eig$factor) +
  labs(x = "Factor", y = "Eigenvalue") +
  ggtitle("Scree Plot of Eigenvalues") +
  theme_linedraw() +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("results/ldsc_all_traits/scree_plot.png", width = 5, height = 4)