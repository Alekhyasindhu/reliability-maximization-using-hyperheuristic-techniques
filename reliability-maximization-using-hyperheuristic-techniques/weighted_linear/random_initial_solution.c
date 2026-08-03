#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MAXN 300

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

    printf("Component\tReliability\tWeight\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d\t\t%.2lf\t\t%d\n",i,rel[i],wt[i]);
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

void llh_move_block(int permutation[])
{
    int block_size = rand() % (n / 3) + 1;

    int start_position = rand() % (n - block_size + 1) + 1;

    int insert_position = rand() % n + 1;

    int temp_block[MAXN];

    for (int index = 0;index < block_size;index++)
    {
        temp_block[index] = permutation[start_position + index];
    }

    for (int index = start_position + block_size;index <= n;index++)
    {
        permutation[index - block_size] = permutation[index];
    }

    if (insert_position > start_position)
    {
        insert_position -= block_size;
    }

    for (int index = n - block_size;index >= insert_position;index--)
    {
        permutation[index + block_size] =permutation[index];
    }

    for (int index = 0;index < block_size;index++)
    {
        permutation[insert_position + index] = temp_block[index];
    }
}

void llh_half_reverse_swap(int permutation[])
{
    int middle_position = n / 2;

    int choose_left_half = rand() % 2;

    if (choose_left_half)
    {
        for (int left = 1,right = middle_position;left < right;left++,right--)
        {
            int temp = permutation[left];

            permutation[left] = permutation[right];

            permutation[right] = temp;
        }
    }
    else
    {
        for (int left = middle_position + 1,right = n;left < right;left++,right--)
        {
            int temp = permutation[left];

            permutation[left] = permutation[right];

            permutation[right] = temp;
        }
    }
}

void llh_ruin_recreate(int permutation[])
{
    int total_swaps = n / 2;

    for (int swap = 0;swap < total_swaps;swap++)
    {
        int position = rand() % (n - 1) + 1;

        int temp = permutation[position];

        permutation[position] = permutation[position + 1];

        permutation[position + 1] = temp;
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

    printf("Pos\tComp\tp[i]\tw[i]\tq[i]\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d\t%d\t%.2lf\t%d\t%.2lf\n",i,sol[i],p[i],w[i],q[i]);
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

            current_weight -= w[left];

            current_q /= q[left];

            left++;
        }
    }
}

void print_events()
{
    printf("\nMinimum Failure Events:\n\n");

    printf("Event\tBeg\tEnd\tQ(j)\n");

    for (int i = 1; i <= m; i++)
    {
        printf("%d\t%d\t%d\t%.10lf\n",i,Beg[i],End[i],Q[i]);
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
    if (j <= 0)
        return 0.0;

    if (Fmemo[j] >= 0.0)
        return Fmemo[j];

    double result;

    if (j == 1)
    {
        result = Q[1];

        Fmemo[1] = result;

        return result;
    }

    result = weighted_failure(j - 1);

    double sum = 0.0;

    int upper = Beg[j] - Beg[j - 1] - 1;

    for (int i = 0; i <= upper; i++)
    {
        int rel_index = Beg[j - 1] + i - 1;

        double R;

        if (rel_index <= 0)
        {
            R = 1.0;
        }
        else
        {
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

        double bridge = bridge_product(sep + 1, Beg[j] - 1);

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
    srand(time(NULL));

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

    double initialR = 1.0 - weighted_failure(m);

    double bestR = initialR;

    int best_sol[MAXN];
    int candidate[MAXN];

    for (int i = 1; i <= n; i++)
        best_sol[i] = sol[i];

    for (int h = 0; h < 3; h++)
    {
        for (int i = 1; i <= n; i++)
            candidate[i] = sol[i];

        if (h == 0)
            llh_move_block(candidate);
        else if (h == 1)
            llh_half_reverse_swap(candidate);
        else
            llh_ruin_recreate(candidate);

        build_p(p, candidate);
        build_w(w, candidate);
        build_q();

        algorithm_A();

        initialize_memo();

        double currentR = 1.0 - weighted_failure(m);

        if (currentR > bestR)
        {
            bestR = currentR;

            for (int i = 1; i <= n; i++)
                best_sol[i] = candidate[i];
        }
    }

    printf("%.10lf\n", bestR);

    return 0;
}