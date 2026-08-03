#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MAXN 1000

typedef struct
{
    int beg;
    int end;
    double qprod;
} Event;

int n, k;

double rel[MAXN + 2];
int wt[MAXN + 2];

double p[MAXN + 2];
double q[MAXN + 2];
int w[MAXN + 2];

int sol[MAXN + 2];

int prefW[MAXN + 2];
int prefZeroQ[MAXN + 2];
double prefQProd[MAXN + 2];

void read_input(const char *filename)
{
    FILE *fp = fopen(filename, "r");

    if (fp == NULL)
    {
        printf("Error opening file.\n");
        exit(1);
    }

    fscanf(fp, "%d", &n);

    for (int i = 1; i <= n; i++)
    {
        fscanf(fp, "%lf", &rel[i]);
    }

    for (int i = 1; i <= n; i++)
    {
        fscanf(fp, "%d", &wt[i]);
    }

    fclose(fp);
}

void read_k()
{
    printf("\nEnter threshold k: ");
    scanf("%d", &k);
}

void print_original_data()
{
    printf("\nOriginal Component Data:\n\n");
    printf("Component\tReliability\tWeight\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d\t\t%.2lf\t\t%d\n", i, rel[i], wt[i]);
    }

    printf("\nThreshold k = %d\n", k);
}

void generate_initial_solution()
{
    for (int i = 1; i <= n; i++)
    {
        sol[i] = i;
    }
    for (int i = n; i >= 2; i--)
    {
        int j = rand() % i + 1;

        int temp = sol[i];
        sol[i] = sol[j];
        sol[j] = temp;
    }
}

void build_p()
{
    for (int i = 1; i <= n; i++)
    {
        p[i] = rel[sol[i]];
    }
}

void build_w()
{
    for (int i = 1; i <= n; i++)
    {
        w[i] = wt[sol[i]];
    }
}

void build_q()
{
    for (int i = 1; i <= n; i++)
    {
        q[i] = 1.0 - p[i];
    }
}

void print_current_system()
{
    printf("\nCurrent Arranged Circular System:\n\n");
    printf("Pos\tComp\tp[i]\tw[i]\tq[i]\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d\t%d\t%.2lf\t%d\t%.2lf\n", i, sol[i], p[i], w[i], q[i]);
    }
}

void build_prefix_tables()
{
    prefW[0] = 0;
    prefZeroQ[0] = 0;
    prefQProd[0] = 1.0;

    for (int i = 1; i <= n; i++)
    {
        prefW[i] = prefW[i - 1] + w[i];

        prefZeroQ[i] = prefZeroQ[i - 1];
        prefQProd[i] = prefQProd[i - 1];

        if (q[i] == 0.0)
        {
            prefZeroQ[i]++;
        }
        else
        {
            prefQProd[i] *= q[i];
        }
    }
}

int range_weight_sum(int a, int b)
{
    if (a > b)
        return 0;

    return prefW[b] - prefW[a - 1];
}

double range_q_product(int a, int b)
{
    if (a > b)
        return 1.0;

    if (prefZeroQ[b] - prefZeroQ[a - 1] > 0)
        return 0.0;

    return prefQProd[b] / prefQProd[a - 1];
}

/*
    Section 3 Algorithm A.

    Finds minimum failure events S1, S2, ..., Sm
    in the linear subsystem from start to end.
*/
int algorithm_A_find_min_events(int start, int end, Event events[])
{
    int m = 0;
    int left = start;
    int current_weight = 0;

    for (int right = start; right <= end; right++)
    {
        current_weight += w[right];

        if (current_weight >= k)
        {
            while ((current_weight - w[left]) >= k)
            {
                current_weight -= w[left];
                left++;
            }

            m++;

            events[m].beg = left;
            events[m].end = right;
            events[m].qprod = range_q_product(left, right);

            current_weight -= w[left];
            left++;
        }
    }

    return m;
}

void print_linear_events_for_whole_system()
{
    Event events[MAXN + 2];
    int m;

    m = algorithm_A_find_min_events(1, n, events);

    printf("\nMinimum Failure Events for Linear System:\n\n");
    printf("Event\tBeg\tEnd\tQ(j)\n");

    for (int i = 1; i <= m; i++)
    {
        printf("%d\t%d\t%d\t%.10lf\n",
               i,
               events[i].beg,
               events[i].end,
               events[i].qprod);
    }

    printf("\nDetailed Events:\n\n");

    for (int i = 1; i <= m; i++)
    {
        printf("S%d = ( ", i);

        for (int j = events[i].beg; j <= events[i].end; j++)
        {
            printf("%d ", j);
        }

        printf(")\n");
    }
}

void print_circular_minimum_events()
{
    int eventNo = 0;

    printf("\nMinimum Failure Events for Circular System:\n\n");

    for (int start = 1; start <= n; start++)
    {
        int total_weight = 0;
        int len = 0;
        int end;
        int valid;

        while (len < n && total_weight < k)
        {
            int pos = ((start + len - 1) % n) + 1;
            total_weight += w[pos];
            len++;
        }

        if (total_weight < k)
            continue;

        end = ((start + len - 2) % n) + 1;

        valid = 1;

        if (total_weight - w[start] >= k)
            valid = 0;

        if (total_weight - w[end] >= k)
            valid = 0;

        if (valid)
        {
            eventNo++;

            printf("S%d = ( ", eventNo);

            for (int i = 0; i < len; i++)
            {
                int pos = ((start + i - 1) % n) + 1;
                printf("%d ", pos);
            }

            printf(")\n");
        }
    }
}

/*
    Section 3 Theorem 1.

    Computes Rto[t] = R_L(start,t), for t = start-1,...,end.
*/
void theorem1_linear_reliability(int start, int end, double Rto[])
{
    Event events[MAXN + 2];
    double F[MAXN + 2];

    int m;
    int lastFilled;

    if (start > end)
    {
        Rto[start - 1] = 1.0;
        return;
    }

    m = algorithm_A_find_min_events(start, end, events);

    if (m == 0)
    {
        for (int t = start - 1; t <= end; t++)
        {
            Rto[t] = 1.0;
        }

        return;
    }

    for (int t = start - 1; t < events[1].end; t++)
    {
        F[t] = 0.0;
    }

    F[events[1].end] = events[1].qprod;
    lastFilled = events[1].end;

    for (int j = 2; j <= m; j++)
    {
        double Fprev = F[events[j - 1].end];
        double Fcur = Fprev;
        double sum = 0.0;

        while (lastFilled < events[j].beg - 2)
        {
            lastFilled++;
            F[lastFilled] = Fprev;
        }

        for (int x = events[j - 1].beg; x <= events[j].beg - 1; x++)
        {
            double RL_before = 1.0 - F[x - 1];
            double bridge = range_q_product(x + 1, events[j].beg - 1);

            sum += RL_before * p[x] * bridge;
        }

        Fcur += events[j].qprod * sum;

        while (lastFilled < events[j].end - 1)
        {
            lastFilled++;
            F[lastFilled] = Fprev;
        }

        F[events[j].end] = Fcur;
        lastFilled = events[j].end;
    }

    while (lastFilled < end)
    {
        lastFilled++;
        F[lastFilled] = F[events[m].end];
    }

    for (int t = start - 1; t <= end; t++)
    {
        Rto[t] = 1.0 - F[t];
    }
}



/*
    Section 4 condition:

    A(k,n;s,l) =
        w1 + ... + w(s-1) + w(l+1) + ... + wn
*/
int section4_condition_A(int s, int l)
{
    return range_weight_sum(1, s - 1)
         + range_weight_sum(l + 1, n);
}

/*
    Section 4 delta(s,l):

    delta(s,l) =
        q1...q(s-1) * ps * R_L(s+1,l-1) * pl * q(l+1)...qn

    If s == l, the two boundary components are the same component,
    so p[s] is counted only once.
*/
double section4_delta(int s, int l, double Rto[])
{
    double left_q = range_q_product(1, s - 1);
    double right_q = range_q_product(l + 1, n);

    if (s == l)
    {
        return left_q * p[s] * right_q;
    }

    return left_q * p[s] * Rto[l - 1] * p[l] * right_q;
}

/*
    Section 4 circular reliability formula.

    R_C(1,n) = sum delta(s,l)
    over all valid pairs satisfying A(k,n;s,l) < k.
*/
double section4_circular_reliability()
{
    double Rc = 0.0;
    double Rto[MAXN + 2];

    int sMax = (n < k) ? n : k;

    /*printf("\nCircular Reliability Calculations:\n\n");*/
   /* printf("s\tl\tA(k,n;s,l)\tdelta(s,l)\n");*/

    for (int s = 1; s <= sMax; s++)
    {
        int lMin;
        int lMax;

        theorem1_linear_reliability(s + 1, n, Rto);

        if (n >= k)
        {
            lMin = n - k + s;
            lMax = n;
        }
        else
        {
            lMin = s;
            lMax = n;
        }

        for (int l = lMin; l <= lMax; l++)
        {
            int A = section4_condition_A(s, l);

            if (A < k)
            {
                double delta = section4_delta(s, l, Rto);

                /*printf("%d\t%d\t%d\t\t%.10lf\n", s, l, A, delta);*/

                Rc += delta;
            }
        }
    }

    return Rc;
}

void print_final_circular_reliability(double Rc)
{
    double Fc = 1.0 - Rc;

    printf("\nFinal Circular System Reliability:\n");
    printf("R_C(1,%d) = %.10lf\n", n, Rc);

    printf("\nFinal Circular System Failure Probability:\n");
    printf("F_C(1,%d) = %.10lf\n", n, Fc);
}

int main(int argc, char *argv[])
{
    double Rc;

    srand(time(NULL));

    if (argc != 3)
    {
        printf("Usage: %s inputfile k\n", argv[0]);
        return 1;
    }

    read_input(argv[1]);

    k = atoi(argv[2]);

    if (n <= 0 || n > MAXN || k <= 0)
    {
        printf("Invalid input.\n");
        return 1;
    }

    generate_initial_solution();

    build_p();

    build_w();

    build_q();

    build_prefix_tables();

    Rc = section4_circular_reliability();

    printf("%.10lf\n", Rc);

    return 0;
}