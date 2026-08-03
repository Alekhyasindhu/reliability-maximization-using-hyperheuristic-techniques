#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MAXN 305

int n, k;
double rel[MAXN];

void read_input(const char *fname, int *n_ptr, double rel[])
{
    FILE *fp = fopen(fname, "r");
    if (!fp) {
        printf("Error opening file\n");
        exit(1);
    }

    fscanf(fp, "%d", n_ptr);

    for (int i = 1; i <= *n_ptr; i++)
        fscanf(fp, "%lf", &rel[i]);

    fclose(fp);
}

void copy_array(int src[], int dest[]) {
    for (int i = 1; i <= n; i++)
        dest[i] = src[i];
}

void generate_initial_solution(int sol[], int n)
{
    for (int i = 1; i <= n; i++)
        sol[i] = i;

    for (int i = n; i > 1; i--) {
        int j = rand() % i + 1;
        int t = sol[i];
        sol[i] = sol[j];
        sol[j] = t;
    }
}

double f_memo(int n, int k, const double p[],
              double memo[], double Q[])
{
    if (n < k) return 0.0;
    if (n == k) return Q[k];
    if (memo[n] >= 0.0) return memo[n];

    double f1 = f_memo(n - 1, k, p, memo, Q);

    double f2 = 0.0;
    if (n - k - 1 >= k)
        f2 = f_memo(n - k - 1, k, p, memo, Q);

    double pb = (n - k > 0) ? p[n - k] : 1.0;

    memo[n] = f1 + (1.0 - f2) * pb * Q[n];
    return memo[n];
}

void precompute_qprod(const double p[], int n, int k, double Q[])
{
    double q[MAXN];

    for (int i = 1; i <= n; i++)
        q[i] = 1.0 - p[i];

    double prod = 1.0;
    for (int i = 1; i <= k; i++)
        prod *= q[i];

    Q[k] = prod;

    for (int i = k; i < n; i++)
        Q[i + 1] = Q[i] * q[i + 1] / q[i - k + 1];
}

double linear_segment(const double seg[], int len, int k)
{
    if (len < k) return 1.0;

    double memo[MAXN], Q[MAXN];

    for (int i = 0; i <= len; i++)
        memo[i] = -1.0;

    precompute_qprod(seg, len, k, Q);

    return 1.0 - f_memo(len, k, seg, memo, Q);
}

double circular_reliability(const double p[], int n, int k)
{
    double q[MAXN], seg[MAXN];

    for (int i = 1; i <= n; i++)
        q[i] = 1.0 - p[i];

    double h_c = 0.0;

    for (int s = 1; s <= n; s++) {
        for (int l = s; l <= n; l++) {

            if ((s - 1) + (n - l) < k) {

                double term = p[s];

                for (int i = 1; i <= s - 1; i++)
                    term *= q[i];

                term *= p[l];

                for (int j = l + 1; j <= n; j++)
                    term *= q[j];

                int len = l - s - 1;

                if (len > 0) {
                    for (int i = 1; i <= len; i++)
                        seg[i] = p[s + i];

                    term *= linear_segment(seg, len, k);
                }

                h_c += term;
            }
        }
    }

    return h_c;
}

void build_p(double p[], int sol[])
{
    for (int i = 1; i <= n; i++)
        p[i] = rel[sol[i]];
}

void llh_move_block(int sol[]) {
    int block = rand() % (n / 3) + 1;
    int start = rand() % (n - block + 1) + 1;
    int insert = rand() % n + 1;

    int temp[MAXN];

    for (int i = 0; i < block; i++)
        temp[i] = sol[start + i];

    for (int i = start + block; i <= n; i++)
        sol[i - block] = sol[i];

    if (insert > start)
        insert -= block;

    for (int i = n - block; i >= insert; i--)
        sol[i + block] = sol[i];

    for (int i = 0; i < block; i++)
        sol[insert + i] = temp[i];
}

void llh_half_reverse_swap(int sol[]) {
    int mid = n / 2;
    int left = rand() % 2;

    if (left) {
        for (int i = 1, j = mid; i < j; i++, j--) {
            int t = sol[i];
            sol[i] = sol[j];
            sol[j] = t;
        }
    } else {
        for (int i = mid + 1, j = n; i < j; i++, j--) {
            int t = sol[i];
            sol[i] = sol[j];
            sol[j] = t;
        }
    }
}

void llh_ruin_recreate(int sol[]) {
    int swaps = n / 2;

    for (int i = 0; i < swaps; i++) {
        int p = rand() % (n - 1) + 1;
        int t = sol[p];
        sol[p] = sol[p + 1];
        sol[p + 1] = t;
    }
}

int main(int argc, char *argv[])
{
    srand(time(NULL));

    if (argc != 3)
    {
        printf("Usage: %s inputfile k\n", argv[0]);
        return 1;
    }

    read_input(argv[1], &n, rel);

    k = atoi(argv[2]);

    if (k <= 0 || k > n)
    {
        printf("Invalid k\n");
        return 1;
    }

    int sol[MAXN], best[MAXN];
    double p[MAXN];

    /* Generate initial random permutation */
    generate_initial_solution(sol, n);

    build_p(p, sol);
    double initialR = circular_reliability(p, n, k);

    copy_array(sol, best);
    double bestR = initialR;

    int candidate[3][MAXN];
    double score[3];

    /* Apply LLHs */
    for (int i = 0; i < 3; i++)
    {
        copy_array(sol, candidate[i]);

        if (i == 0)
            llh_move_block(candidate[i]);
        else if (i == 1)
            llh_half_reverse_swap(candidate[i]);
        else
            llh_ruin_recreate(candidate[i]);

        build_p(p, candidate[i]);
        score[i] = circular_reliability(p, n, k);
    }

    /* Select best solution */
    int best_idx = 0;

    for (int i = 1; i < 3; i++)
    {
        if (score[i] > score[best_idx])
            best_idx = i;
    }

    if (score[best_idx] > bestR)
    {
        copy_array(candidate[best_idx], best);
        bestR = score[best_idx];
    }

    /* Print only reliability for shell script */
    printf("%.10f\n", bestR);

    return 0;
}