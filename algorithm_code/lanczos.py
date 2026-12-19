import numpy as np

class Lanczos:
    def __init__(self, A, v):
        self.A = A
        self.m, self.n = self.A.shape
        
        # Subspace dimension bounds
        self.k = min(v + 7, min(self.m, self.n))
        self.v = min(v, self.k - 1)
        
        # Basis matrices
        self.P = np.zeros((self.n, self.k))
        self.Q = np.zeros((self.m, self.k))
        self.B = np.zeros((self.k, self.k))
        
        self.max_loops = 100
        self.tol = 1e-6

    def bidiagonalize(self, start_idx, f_p=None, beta_k=None, UB_last=None):
        if start_idx == 0:
            # Step 0: Initial vector p_0
            p_0 = np.ones(self.n)
            self.P[:, 0] = p_0 / np.linalg.norm(p_0)
            
            q_hat = self.A @ self.P[:, 0]
            alpha = np.linalg.norm(q_hat)
            self.Q[:, 0] = q_hat / alpha
            self.B[0, 0] = alpha
            loop_start = 1
        else:
            # Restart step: inject rotated residual vector into column start_idx
            beta = np.linalg.norm(f_p)
            if beta > 1e-12:
                self.P[:, start_idx] = f_p / beta
                self.B[start_idx - 1, start_idx] = beta_k * UB_last[start_idx - 1]
            
            q_bar = self.A @ self.P[:, start_idx] - self.B[start_idx - 1, start_idx] * self.Q[:, start_idx - 1]
            q_hat = q_bar - self.Q[:, :start_idx] @ (self.Q[:, :start_idx].T @ q_bar)
            alpha = np.linalg.norm(q_hat)
            
            self.Q[:, start_idx] = q_hat / alpha
            self.B[start_idx, start_idx] = alpha
            loop_start = start_idx + 1

        for i in range(loop_start, self.k):
            # Step A: Compute next p_i
            p_bar = self.A.T @ self.Q[:, i-1] - self.B[i-1, i-1] * self.P[:, i-1]
            p_hat = p_bar - self.P[:, :i] @ (self.P[:, :i].T @ p_bar)
            beta = np.linalg.norm(p_hat)
            
            if beta < 1e-12:
                break
            self.P[:, i] = p_hat / beta
            self.B[i-1, i] = beta

            # Step B: Compute next q_i
            q_bar = self.A @ self.P[:, i] - beta * self.Q[:, i-1]
            q_hat = q_bar - self.Q[:, :i] @ (self.Q[:, :i].T @ q_bar)
            alpha = np.linalg.norm(q_hat)
            
            if alpha < 1e-12:
                break
            self.Q[:, i] = q_hat / alpha
            self.B[i, i] = alpha

        # Compute residual vector f_p = A^T q_{k-1} - alpha_{k-1} p_{k-1}
        p_bar_last = self.A.T @ self.Q[:, self.k - 1] - self.B[self.k - 1, self.k - 1] * self.P[:, self.k - 1]
        f_p = p_bar_last - self.P @ (self.P.T @ p_bar_last)
        return f_p

    def augmentation(self):
        f_p = self.bidiagonalize(0)

        for _ in range(self.max_loops):
            UB, S, VBt = np.linalg.svd(self.B)

            beta_k = np.linalg.norm(f_p)
            residual_norm = np.abs(beta_k * UB[self.k - 1, :self.v])
            if np.all(residual_norm < self.tol * S[:self.v]):
                break

            # Rotate basis vectors to top v singular vectors
            self.P[:, :self.v] = self.P @ VBt.T[:, :self.v]
            self.Q[:, :self.v] = self.Q @ UB[:, :self.v]
            
            # Reconstruct diagonal B matrix
            self.B = np.zeros((self.k, self.k))
            np.fill_diagonal(self.B[:self.v, :self.v], S[:self.v])

            # Resume bidiagonalization with rotated coupling terms
            f_p = self.bidiagonalize(self.v, f_p, beta_k, UB[self.k - 1, :self.v])

        # Final projection
        UB, S, VBt = np.linalg.svd(self.B[:self.v, :self.v])
        self.UA = self.Q[:, :self.v] @ UB
        self.VA = self.P[:, :self.v] @ VBt.T

        return self.UA, self.VA, S[:self.v]


if __name__ == "__main__":
    A = np.array([
        [5.73, 8.43, 1.12, 1.02, 1.69, 3.32, 5.44, 1.49, 5.38, 3.35],
        [0.54, 1.81, 2.82, 2.14, 2.12, 6.95, 7.73, 6.46, 5.73, 1.42],
        [5.26, 2.56, 8.29, 0.28, 1.42, 4.02, 7.67, 7.17, 5.32, 1.31],
        [6.25, 4.69, 6.14, 9.29, 4.19, 7.51, 9.81, 7.18, 1.48, 1.43],
        [3.01, 6.84, 5.82, 6.94, 9.67, 3.73, 8.86, 9.87, 1.96, 2.04],
        [5.08, 5.35, 8.26, 8.22, 9.15, 2.65, 6.15, 2.29, 4.46, 5.26]
    ])

    l = Lanczos(A, v=2)
    U, V, S = l.augmentation()

    print("Computed Singular Values:", np.round(S, 5))
    print("Computed Top Singular Vectors:\n", np.round(V, 5))

    # Computed Singular Values: [39.66675 10.6696 ]
    # Computed Top Singular Vectors:
    # [[ 0.2653   0.01953]
    # [ 0.30172 -0.12033]
    # [ 0.34847 -0.04405]
    # [ 0.32175 -0.50837]
    # [ 0.3184  -0.55662]
    # [ 0.28542  0.34007]
    # [ 0.47244  0.26731]
    # [ 0.36662  0.30409]
    # [ 0.22546  0.33435]
    # [ 0.14949 -0.15354]]