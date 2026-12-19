import numpy as np

def house(x):
    """
    https://github.com/Jiangtang/Matrix-Computations/blob/master/Archives/matlab_GVL/Chapter5/Functions/House.m
    """
    x = np.asarray(x, dtype=float).ravel()
    m = x.shape[0]

    if m > 1:
        tail = x[1:]
        sigma = float(np.dot(tail, tail))
        v = np.concatenate(([1.0], tail))

        if sigma == 0.0 and x[0] >= 0.0:
            beta = 0.0
        elif sigma == 0.0 and x[0] < 0.0:
            beta = -2.0
        else:
            mu = np.sqrt(sigma + x[0] ** 2)
            if x[0] < 0.0:
                v0 = x[0] - mu
            else:
                v0 = -sigma / (x[0] + mu)
            v[0] = v0
            beta = 2.0 * (v0 ** 2) / (sigma + v0 ** 2)
            v = v / v0
    else:
        v = np.array([0.0], dtype=float)
        beta = 0.0

    return v, float(beta)


def back_accum(Q_fact, mode=None):
    """
    https://github.com/Jiangtang/Matrix-Computations/blob/master/Archives/matlab_GVL/Chapter5/Functions/BackAccum.m#L4
    """
    Q_fact = np.asarray(Q_fact, dtype=float)
    m, n = Q_fact.shape

    if mode == "thin" and m > n:
        Q = np.empty((m, 0), dtype=float)
        for j in range(n - 1, -1, -1):
            tail = Q_fact[j + 1 :, j]
            v = np.concatenate(([1.0], tail))
            beta = 2.0 / np.dot(v, v)

            # Q = [1, 0; 0, Q]
            Q_next = np.zeros((m - j, (n - j - 1) + Q.shape[1]), dtype=float)
            Q_next[0, 0] = 1.0
            Q_next[1:, 1:] = Q
            Q = Q_next

            if np.linalg.norm(tail) > 0.0:
                Q = Q - np.outer(beta * v, v @ Q)
    else:
        init_size = max(m - n, 1)
        Q = np.eye(init_size, dtype=float)
        for j in range(min(n, m - 1) - 1, -1, -1):
            tail = Q_fact[j + 1 :, j]
            v = np.concatenate(([1.0], tail))
            beta = 2.0 / np.dot(v, v)

            k = (m - 1) - j  # MATLAB: k = m - j (1-based)
            Q_next = np.zeros((k + 1, k + 1), dtype=float)
            Q_next[0, 0] = 1.0
            Q_next[1:, 1:] = Q
            Q = Q_next

            if np.linalg.norm(tail) > 0.0:
                Q = Q - np.outer(beta * v, v @ Q)

    return Q


def house_tridiag(A):
    """
    https://github.com/Jiangtang/Matrix-Computations/blob/master/Archives/matlab_GVL/Chapter8/Functions/HouseTriDiag.m
    """
    A = np.array(A, dtype=float, copy=True)
    n, m = A.shape
    if n != m:
        raise ValueError("A must be a square matrix.")

    for k in range(n - 2):
        x = A[k + 1 :, k]
        v, beta = house(x)

        sub = A[k + 1 :, k + 1 :]
        p = beta * (sub @ v)
        w = p - (beta * np.dot(p, v) / 2.0) * v

        norm_x = np.linalg.norm(x)
        A[k + 1, k] = norm_x
        A[k, k + 1] = norm_x
        A[k + 2 :, k] = v[1:]
        A[k + 1 :, k + 1 :] = sub - np.outer(v, w) - np.outer(w, v)

    T = np.tril(np.triu(A, -1), 1)
    U0 = np.eye(n, dtype=float)
    if n > 2:
        U0[1:, 1:] = back_accum(A[1:, : n - 1])

    return U0, T

if __name__ == "__main__":
    rng = np.random.default_rng(42)
    n = 5
    M = rng.standard_normal((n, n))
    A = M + M.T
    print("Symmetric matrix input:\n", A)

    Q, T = house_tridiag(A)  # Q^{T} * A * Q = T

    print("Tridiagonal matrix:\n", T)
    
    ## Decomposition of Krylov subspace: K(A, q1, n) = QR
    ## R = (e_1 | Te_1 | T^{2}e_1 | ... | T^{n-1}e_1)
    R = np.zeros((n,n))
    for k in range(len(R)):
        if k == 0:
            R[:,k] = np.eye(n)[:,0]
        else:
            R[:,k] = np.linalg.matrix_power(T, k) @ np.eye(n)[:,0]
    print("R of Krylov-subspace QR decomposition:\n", R)