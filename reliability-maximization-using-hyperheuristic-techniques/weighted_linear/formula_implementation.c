#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h> 
#define MAXN 200

int n, k;

double rel[MAXN];
int wt[MAXN];

double p[MAXN];
double q[MAXN];
int w[MAXN];

int sol[MAXN];

int Beg[MAXN];
int End[MAXN];

double Q[MAXN];

int m;

double Fmemo[MAXN];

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

    printf("Component,Reliability,Weight\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d,,%.2lf,,%d\n",i,rel[i],wt[i]);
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

void build_p(double p[], int sol[])
{
    for (int i = 1; i <= n; i++)
    {
        p[i] = rel[sol[i]];
    }
}

void build_w(int w[], int sol[])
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
    printf("\nCurrent Arranged System After Shuffling:\n\n");

    printf("Pos,Comp,p[i],w[i],q[i]\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d,%d,%.2lf,%d,%.2lf\n",i,sol[i],p[i],w[i],q[i]);
    }
}

void algorithm_A()
{
    int left = 1;

    int current_weight = 0;

    double current_q = 1.0;

    m = 0;

    for (int right = 1; right <= n; right++)
    {
        current_weight += w[right];

        current_q *= q[right];

        if (current_weight >= k)
        {
            /* Make event minimum */
            while ((current_weight - w[left]) >= k)
            {
                current_weight -= w[left];

                current_q /= q[left];

                left++;
            }

            m++;

            Beg[m] = left;
            End[m] = right;
            Q[m] = current_q;

            /* Prepare next search */
            current_weight -= w[left];

            current_q /= q[left];

            left++;
        }
    }
}

void print_events()
{
    printf("\nMinimum Failure Events:\n\n");

    printf("Event,Beg,End,Q(j)\n");

    for (int i = 1; i <= m; i++)
    {
        printf("%d,%d,%d,%.10lf\n",i,Beg[i],End[i],Q[i]);
    }

    printf("\nDetailed Events:\n\n");

    for (int i = 1; i <= m; i++)
    {
        printf("S%d = ( ", i);

        for (int j = Beg[i]; j <= End[i]; j++)
        {
            printf("%d ", j);
        }

        printf(")\n");
    }
}

double bridge_product(int start, int end)
{
    /* Empty product = 1 */
    if (start > end)
        return 1.0;

    double prod = 1.0;

    for (int i = start; i <= end; i++)
    {
        prod *= q[i];
    }

    return prod;
}

double weighted_failure(int j)
{
   /* Base case: F_L(1,0)=0 */
    if (j <= 0)
        return 0.0;

    /* Memoization */
    if (Fmemo[j] >= 0.0)
        return Fmemo[j];

    double result;

    /* First event */
    if (j == 1)
    {
        result = Q[1];

        Fmemo[1] = result;

        return result;
    }

    /* First theorem term */
    result = weighted_failure(j - 1);

    double sum = 0.0;

    int upper = Beg[j] - Beg[j - 1] - 1;

    for (int i = 0; i <= upper; i++)
    {
        int rel_index = Beg[j - 1] + i - 1;

        double R;

        /* R_L(1,0)=1 */
        if (rel_index <= 0)
        {
            R = 1.0;
        }
        else
        {
            /* Find latest event ending <= rel_index */
            int last_event = 0;

            for (int t = j - 1; t >= 1; t--)
            {
                if (End[t] <= rel_index)
                {
                    last_event = t;
                    break;
                }
            }

            R = 1.0 - weighted_failure(last_event);
        }

        int sep = Beg[j - 1] + i;

        double separator = p[sep];

        double bridge = bridge_product(sep + 1,Beg[j] - 1);

        sum += R * separator * bridge * Q[j];
    }

    result += sum;

    Fmemo[j] = result;

    return result;
}

void print_failure_values()
{
    printf("\nFailure Probability Calculations:\n\n");

    for (int j = 1; j <= m; j++)
    {
        double F = weighted_failure(j);

        printf("F_L(1,%d) = %.10lf\n",End[j],F);
    }
}

void print_final_reliability()
{
    double failure = weighted_failure(m);

    double reliability = 1.0 - failure;

    printf("\nFinal System Reliability:\n");

    printf("R_L(1,%d) = %.10lf\n",n,reliability);
}

void initialize_memo()
{
    for (int i = 0; i < MAXN; i++)
    {
        Fmemo[i] = -1.0;
    }
}
int main(int argc, char *argv[])
{
    srand((unsigned int)time(NULL) ^ getpid());

    if (argc != 3)
    {
        printf("Usage: %s inputfile k\n", argv[0]);
        return 1;
    }

    read_input(argv[1]);

    k = atoi(argv[2]);

    if (k <= 0)
    {
        printf("Invalid k\n");
        return 1;
    }

    generate_initial_solution();

    build_p(p, sol);

    build_w(w, sol);

    build_q();

    algorithm_A();

    initialize_memo();

    double failure = weighted_failure(m);

    double reliability = 1.0 - failure;

    /* Print only reliability value for shell script */
    printf("%.10lf\n",reliability);

    return 0;
}