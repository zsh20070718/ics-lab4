/*
 * trans.c - Matrix transpose B = A^T
 *
 * Each transpose function must have a prototype of the form:
 * void trans(int M, int N, int A[N][M], int B[M][N]);
 *
 * A transpose function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_transpose(int M, int N, int A[N][M], int B[M][N]);

/*
 * transpose_submit - This is the solution transpose function that you
 *     will be graded on for Part B of the assignment. Do not change
 *     the description string "Transpose submission", as the driver
 *     searches for that string to identify the transpose function to
 *     be graded.
 */
char transpose_submit_desc[] = "Transpose submission";
void transpose_submit(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, k, t;
    int a0, a1, a2, a3, a4, a5, a6, a7;

    if (M == 32 && N == 32) {
        /*
         * 8x8 blocking.  A block and the block it writes to in B land in
         * the same set on the diagonal, so there we first copy A's rows
         * into B unchanged and transpose the 8x8 tile inside B afterwards.
         */
        for (i = 0; i < 32; i += 8) {
            for (j = 0; j < 32; j += 8) {
                if (i == j) {
                    for (k = 0; k < 8; k++) {
                        a0 = A[i + k][j];
                        a1 = A[i + k][j + 1];
                        a2 = A[i + k][j + 2];
                        a3 = A[i + k][j + 3];
                        a4 = A[i + k][j + 4];
                        a5 = A[i + k][j + 5];
                        a6 = A[i + k][j + 6];
                        a7 = A[i + k][j + 7];
                        B[i + k][j] = a0;
                        B[i + k][j + 1] = a1;
                        B[i + k][j + 2] = a2;
                        B[i + k][j + 3] = a3;
                        B[i + k][j + 4] = a4;
                        B[i + k][j + 5] = a5;
                        B[i + k][j + 6] = a6;
                        B[i + k][j + 7] = a7;
                    }
                    for (k = 0; k < 8; k++) {
                        for (t = k + 1; t < 8; t++) {
                            a0 = B[i + k][j + t];
                            B[i + k][j + t] = B[i + t][j + k];
                            B[i + t][j + k] = a0;
                        }
                    }
                } else {
                    for (k = 0; k < 8; k++) {
                        a0 = A[i + k][j];
                        a1 = A[i + k][j + 1];
                        a2 = A[i + k][j + 2];
                        a3 = A[i + k][j + 3];
                        a4 = A[i + k][j + 4];
                        a5 = A[i + k][j + 5];
                        a6 = A[i + k][j + 6];
                        a7 = A[i + k][j + 7];
                        B[j][i + k] = a0;
                        B[j + 1][i + k] = a1;
                        B[j + 2][i + k] = a2;
                        B[j + 3][i + k] = a3;
                        B[j + 4][i + k] = a4;
                        B[j + 5][i + k] = a5;
                        B[j + 6][i + k] = a6;
                        B[j + 7][i + k] = a7;
                    }
                }
            }
        }
    } else if (M == 64 && N == 64) {
        /*
         * 8x8 blocking.  Rows i and i+4 of A share a set, and so do rows
         * j and j+4 of B, so the 8x8 tile is moved through four 4x4
         * quadrants.  The right half of each top A row is parked in the
         * top-right quadrant of the B tile, where the data is still
         * garbage, and moved down in the second pass.
         */
        for (i = 0; i < 64; i += 8) {
            for (j = 0; j < 64; j += 8) {
                for (k = 0; k < 4; k++) {
                    a0 = A[i + k][j];
                    a1 = A[i + k][j + 1];
                    a2 = A[i + k][j + 2];
                    a3 = A[i + k][j + 3];
                    a4 = A[i + k][j + 4];
                    a5 = A[i + k][j + 5];
                    a6 = A[i + k][j + 6];
                    a7 = A[i + k][j + 7];
                    B[j][i + k] = a0;
                    B[j + 1][i + k] = a1;
                    B[j + 2][i + k] = a2;
                    B[j + 3][i + k] = a3;
                    B[j][i + k + 4] = a4;
                    B[j + 1][i + k + 4] = a5;
                    B[j + 2][i + k + 4] = a6;
                    B[j + 3][i + k + 4] = a7;
                }
                for (k = 0; k < 4; k++) {
                    a0 = A[i + 4][j + k];
                    a1 = A[i + 5][j + k];
                    a2 = A[i + 6][j + k];
                    a3 = A[i + 7][j + k];
                    a4 = B[j + k][i + 4];
                    a5 = B[j + k][i + 5];
                    a6 = B[j + k][i + 6];
                    a7 = B[j + k][i + 7];
                    B[j + k][i + 4] = a0;
                    B[j + k][i + 5] = a1;
                    B[j + k][i + 6] = a2;
                    B[j + k][i + 7] = a3;
                    B[j + k + 4][i] = a4;
                    B[j + k + 4][i + 1] = a5;
                    B[j + k + 4][i + 2] = a6;
                    B[j + k + 4][i + 3] = a7;
                }
                for (k = 4; k < 8; k++) {
                    a0 = A[i + k][j + 4];
                    a1 = A[i + k][j + 5];
                    a2 = A[i + k][j + 6];
                    a3 = A[i + k][j + 7];
                    B[j + 4][i + k] = a0;
                    B[j + 5][i + k] = a1;
                    B[j + 6][i + k] = a2;
                    B[j + 7][i + k] = a3;
                }
            }
        }
    } else {
        /* 61x67: 17x17 blocking is enough to get well under the 2000 line. */
        for (i = 0; i < N; i += 17) {
            for (j = 0; j < M; j += 17) {
                for (k = i; k < i + 17 && k < N; k++) {
                    for (t = j; t < j + 17 && t < M; t++) {
                        B[t][k] = A[k][t];
                    }
                }
            }
        }
    }
}

/*
 * trans - A simple baseline transpose function, not optimized for the cache.
 */
char trans_desc[] = "Simple row-wise scan transpose";
void trans(int M, int N, int A[N][M], int B[M][N])
{
    int i, j, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; j++) {
            tmp = A[i][j];
            B[j][i] = tmp;
        }
    }

}

/*
 * registerFunctions - This function registers your transpose
 *     functions with the driver.  At runtime, the driver will
 *     evaluate each of the registered functions and summarize their
 *     performance. This is a handy way to experiment with different
 *     transpose strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerTransFunction(transpose_submit, transpose_submit_desc);
}

/*
 * is_transpose - This helper function checks if B is the transpose of
 *     A. You can check the correctness of your transpose by calling
 *     it before returning from the transpose function.
 */
int is_transpose(int M, int N, int A[N][M], int B[M][N])
{
    int i, j;

    for (i = 0; i < N; i++) {
        for (j = 0; j < M; ++j) {
            if (A[i][j] != B[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}
