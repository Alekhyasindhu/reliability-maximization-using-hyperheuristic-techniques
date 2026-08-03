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

void build_p(double p[], int sol[])
{
    for (int i = 1; i <= n; i++)
        p[i] = rel[sol[i]];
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
    double h_c = 0.0;

    for (int i = 1; i <= n; i++)
        q[i] = 1.0 - p[i];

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

void merge(double val[], int idx[], int l, int m, int r)
{
    double L[MAXN], R[MAXN];
    int Li[MAXN], Ri[MAXN];

    int n1 = m - l + 1, n2 = r - m;

    for (int i = 0; i < n1; i++) {
        L[i] = val[l+i];
        Li[i] = idx[l+i];
    }

    for (int j = 0; j < n2; j++) {
        R[j] = val[m+1+j];
        Ri[j] = idx[m+1+j];
    }

    int i=0,j=0,k=l;

    while(i<n1 && j<n2){
        if(L[i]>=R[j]){
            val[k]=L[i];
            idx[k]=Li[i];
            i++;
        } else {
            val[k]=R[j];
            idx[k]=Ri[j];
            j++;
        }
        k++;
    }

    while(i<n1){ val[k]=L[i]; idx[k]=Li[i]; i++; k++; }
    while(j<n2){ val[k]=R[j]; idx[k]=Ri[j]; j++; k++; }
}

void merge_sort(double val[], int idx[], int l, int r)
{
    if(l<r){
        int m=(l+r)/2;
        merge_sort(val,idx,l,m);
        merge_sort(val,idx,m+1,r);
        merge(val,idx,l,m,r);
    }
}

void build_alternate(int sorted_idx[], int greedy[])
{
    int left=1,right=n,pos=1;

    while(left<=right){
        if(left==right)
            greedy[pos++]=sorted_idx[left];
        else{
            greedy[pos++]=sorted_idx[left];
            greedy[pos++]=sorted_idx[right];
        }
        left++; right--;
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

    int sol[MAXN], greedy[MAXN];
    double p[MAXN];

    /* Generate random permutation */
    generate_initial_solution(sol, n);

    /* Sort components by reliability */
    double val[MAXN];
    int idx[MAXN];

    for (int i = 1; i <= n; i++)
    {
        val[i] = rel[sol[i]];
        idx[i] = sol[i];
    }

    merge_sort(val, idx, 1, n);

    /* Build greedy permutation */
    build_alternate(idx, greedy);

    /* Compute circular reliability */
    build_p(p, greedy);
    double greedy_R = circular_reliability(p, n, k);

    /* Print only reliability for shell script */
    printf("%.10f\n", greedy_R);

    return 0;
}