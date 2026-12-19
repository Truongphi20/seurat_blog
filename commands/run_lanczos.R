## Load irlba
irlba_dll <- dyn.load("/workspaces/seurat_blog/commands/irlba_2.3.7/src/build/libirlba.so")
source("/workspaces/seurat_blog/commands/irlba_2.3.7/R/irlba.R")

A <- matrix(c(
    5.73, 8.43, 1.12, 1.02, 1.69, 3.32, 5.44, 1.49, 5.38, 3.35,
    0.54, 1.81, 2.82, 2.14, 2.12, 6.95, 7.73, 6.46, 5.73, 1.42,
    5.26, 2.56, 8.29, 0.28, 1.42, 4.02, 7.67, 7.17, 5.32, 1.31,
    6.25, 4.69, 6.14, 9.29, 4.19, 7.51, 9.81, 7.18, 1.48, 1.43,
    3.01, 6.84, 5.82, 6.94, 9.67, 3.73, 8.86, 9.87, 1.96, 2.04,
    5.08, 5.35, 8.26, 8.22, 9.15, 2.65, 6.15, 2.29, 4.46, 5.26
), nrow = 6, ncol = 10, byrow = TRUE)

pca_res <- irlba_cloned(A, nv = 2, irlba_dll = irlba_dll)

cat("Computed Singular Values:\n")
print(pca_res$d)

cat("\nComputed Top Singular Vectors:\n")
print(pca_res$v)

# Computed Singular Values:
# [1] 39.66675 10.66960

# Computed Top Singular Vectors:
#             [,1]        [,2]
#  [1,] -0.2653013 -0.01993010
#  [2,] -0.3017188  0.12048595
#  [3,] -0.3484660  0.04397569
#  [4,] -0.3217476  0.50795740
#  [5,] -0.3183994  0.55705372
#  [6,] -0.2854173 -0.34034338
#  [7,] -0.4724409 -0.26735423
#  [8,] -0.3666183 -0.30377927
#  [9,] -0.2254642 -0.33411619
# [10,] -0.1494862  0.15360706