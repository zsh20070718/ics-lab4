/*
 * mul.c - Matrix multiply C = A * B
 *
 * Each multiply function must have a prototype of the form:
 * void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);
 *
 * A multiply function is evaluated by counting the number of misses
 * on a 1KB direct mapped cache with a block size of 32 bytes.
 */
#include <stdio.h>
#include "cachelab.h"

int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N]);

/*
 * mul_submit - This is the solution multiply function that you will be
 *     graded on for Part C of the assignment. Do not change the
 *     description string "Multiply submission", as the driver searches
 *     for that string to identify the multiply function to be graded.
 *     C starts out holding garbage, so every element of C must be written.
 *
 *     C is kept in registers in 3x4 tiles while k sweeps all of A and B:
 *     the three A values are loaded first, then one row of B feeds the
 *     twelve products.  A 3x4 tile avoids the set conflicts that a 4x4
 *     tile hits between the B row and the C rows; 12 accumulators plus
 *     3 temps is within the 16-int budget.  Tiles that fall off the
 *     matrix edge are computed one element at a time.
 */
char mul_submit_desc[] = "Multiply submission";
void mul_submit(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int ii, jj, k, r, c;
    int s00, s01, s02, s03;
    int s10, s11, s12, s13;
    int s20, s21, s22, s23;
    int a0, a1, a2;

    for (ii = 0; ii < N; ii += 3) {
        for (jj = 0; jj < N; jj += 4) {
            if (ii + 3 <= N) {
                if (jj + 4 <= N) {
                    s00 = s01 = s02 = s03 = 0;
                    s10 = s11 = s12 = s13 = 0;
                    s20 = s21 = s22 = s23 = 0;
                    for (k = 0; k < M; k++) {
                        a0 = A[ii][k];
                        a1 = A[ii + 1][k];
                        a2 = A[ii + 2][k];
                        s00 += a0 * B[k][jj];
                        s01 += a0 * B[k][jj + 1];
                        s02 += a0 * B[k][jj + 2];
                        s03 += a0 * B[k][jj + 3];
                        s10 += a1 * B[k][jj];
                        s11 += a1 * B[k][jj + 1];
                        s12 += a1 * B[k][jj + 2];
                        s13 += a1 * B[k][jj + 3];
                        s20 += a2 * B[k][jj];
                        s21 += a2 * B[k][jj + 1];
                        s22 += a2 * B[k][jj + 2];
                        s23 += a2 * B[k][jj + 3];
                    }
                    C[ii][jj] = s00;
                    C[ii][jj + 1] = s01;
                    C[ii][jj + 2] = s02;
                    C[ii][jj + 3] = s03;
                    C[ii + 1][jj] = s10;
                    C[ii + 1][jj + 1] = s11;
                    C[ii + 1][jj + 2] = s12;
                    C[ii + 1][jj + 3] = s13;
                    C[ii + 2][jj] = s20;
                    C[ii + 2][jj + 1] = s21;
                    C[ii + 2][jj + 2] = s22;
                    C[ii + 2][jj + 3] = s23;
                } else {
                    for (r = 0; r < 3; r++) {
                        for (c = 0; jj + c < N; c++) {
                            C[ii + r][jj + c] = 0;
                            for (k = 0; k < M; k++)
                                C[ii + r][jj + c] +=
                                    A[ii + r][k] * B[k][jj + c];
                        }
                    }
                }
            } else if (ii + 2 <= N) {
                if (jj + 4 <= N) {
                    s00 = s01 = s02 = s03 = 0;
                    s10 = s11 = s12 = s13 = 0;
                    for (k = 0; k < M; k++) {
                        a0 = A[ii][k];
                        a1 = A[ii + 1][k];
                        s00 += a0 * B[k][jj];
                        s01 += a0 * B[k][jj + 1];
                        s02 += a0 * B[k][jj + 2];
                        s03 += a0 * B[k][jj + 3];
                        s10 += a1 * B[k][jj];
                        s11 += a1 * B[k][jj + 1];
                        s12 += a1 * B[k][jj + 2];
                        s13 += a1 * B[k][jj + 3];
                    }
                    C[ii][jj] = s00;
                    C[ii][jj + 1] = s01;
                    C[ii][jj + 2] = s02;
                    C[ii][jj + 3] = s03;
                    C[ii + 1][jj] = s10;
                    C[ii + 1][jj + 1] = s11;
                    C[ii + 1][jj + 2] = s12;
                    C[ii + 1][jj + 3] = s13;
                } else {
                    for (r = 0; r < 2; r++) {
                        for (c = 0; jj + c < N; c++) {
                            C[ii + r][jj + c] = 0;
                            for (k = 0; k < M; k++)
                                C[ii + r][jj + c] +=
                                    A[ii + r][k] * B[k][jj + c];
                        }
                    }
                }
            } else {
                if (jj + 4 <= N) {
                    s00 = s01 = s02 = s03 = 0;
                    for (k = 0; k < M; k++) {
                        a0 = A[ii][k];
                        s00 += a0 * B[k][jj];
                        s01 += a0 * B[k][jj + 1];
                        s02 += a0 * B[k][jj + 2];
                        s03 += a0 * B[k][jj + 3];
                    }
                    C[ii][jj] = s00;
                    C[ii][jj + 1] = s01;
                    C[ii][jj + 2] = s02;
                    C[ii][jj + 3] = s03;
                } else {
                    for (c = 0; jj + c < N; c++) {
                        C[ii][jj + c] = 0;
                        for (k = 0; k < M; k++)
                            C[ii][jj + c] += A[ii][k] * B[k][jj + c];
                    }
                }
            }
        }
    }
}

/*
 * mul - A simple baseline multiply function, not optimized for the cache.
 */
char mul_desc[] = "Simple i-j-k multiply";
void mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, tmp;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            tmp = 0;
            for (k = 0; k < M; k++)
                tmp += A[i][k] * B[k][j];
            C[i][j] = tmp;
        }
    }
}

/*
 * registerFunctions - This function registers your multiply functions
 *     with the driver. At runtime, the driver will evaluate each of the
 *     registered functions and summarize their performance. This is a
 *     handy way to experiment with different multiply strategies.
 */
void registerFunctions()
{
    /* Register your solution function */
    registerMulFunction(mul_submit, mul_submit_desc);
}

/*
 * is_mul - This helper function checks if C is the product of
 *     A and B. You can check the correctness of your multiply by calling
 *     it before returning from the multiply function.
 */
int is_mul(int M, int N, int A[N][M], int B[M][N], int C[N][N])
{
    int i, j, k, num;

    for (i = 0; i < N; i++) {
        for (j = 0; j < N; j++) {
            num = 0;
            for (k = 0; k < M; k++)
                num += A[i][k] * B[k][j];
            if (num != C[i][j])
                return 0;
        }
    }
    return 1;
}
