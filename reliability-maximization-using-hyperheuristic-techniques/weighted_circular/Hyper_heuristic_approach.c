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
        fscanf(fp, "%lf", &rel[i]);

    for (int i = 1; i <= n; i++)
        fscanf(fp, "%d", &wt[i]);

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
        printf("%d\t\t%.2lf\t\t%d\n", i, rel[i], wt[i]);

    printf("\nThreshold k = %d\n", k);
}

/*
    Retained for reference / potential use as the "original arrangement"
    baseline. Not called from main() in this greedy-strategy program.
*/
void generate_identity_solution()
{
    for (int i = 1; i <= n; i++)
        sol[i] = i;
}

void copy_solution(int source[], int destination[])
{
    for (int i = 1; i <= n; i++)
        destination[i] = source[i];
}

void build_system_from_solution(int permutation[])
{
    for (int i = 1; i <= n; i++)
    {
        p[i] = rel[permutation[i]];
        w[i] = wt[permutation[i]];
        q[i] = 1.0 - p[i];
    }
}

void print_solution(int permutation[])
{
    printf("Permutation: ");

    for (int i = 1; i <= n; i++)
        printf("%d ", permutation[i]);

    printf("\n");
}

void print_current_system(int permutation[])
{
    printf("\nCurrent Arranged Circular System:\n\n");
    printf("Pos\tComp\tp[i]\tw[i]\tq[i]\n");

    for (int i = 1; i <= n; i++)
    {
        printf("%d\t%d\t%.2lf\t%d\t%.2lf\n",
               i, permutation[i], p[i], w[i], q[i]);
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
            prefZeroQ[i]++;
        else
            prefQProd[i] *= q[i];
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
            Rto[t] = 1.0;

        return;
    }

    for (int t = start - 1; t < events[1].end; t++)
        F[t] = 0.0;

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
        Rto[t] = 1.0 - F[t];
}

int section4_condition_A(int s, int l)
{
    return range_weight_sum(1, s - 1)
         + range_weight_sum(l + 1, n);
}

double section4_delta(int s, int l, double Rto[])
{
    double left_q = range_q_product(1, s - 1);
    double right_q = range_q_product(l + 1, n);

    if (s == l)
        return left_q * p[s] * right_q;

    return left_q * p[s] * Rto[l - 1] * p[l] * right_q;
}

double section4_circular_reliability()
{
    double Rc = 0.0;
    double Rto[MAXN + 2];

    int sMax = (n < k) ? n : k;

    for (int s = 1; s <= sMax; s++)
    {
        int lMin, lMax;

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
            if (section4_condition_A(s, l) < k)
                Rc += section4_delta(s, l, Rto);
        }
    }

    return Rc;
}

double calculate_reliability(int permutation[])
{
    build_system_from_solution(permutation);
    build_prefix_tables();

    return section4_circular_reliability();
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

void merge(double value[], int index[], int left, int middle, int right)
{
    double left_value[MAXN + 2];
    double right_value[MAXN + 2];

    int left_index[MAXN + 2];
    int right_index[MAXN + 2];

    int left_size = middle - left + 1;
    int right_size = right - middle;

    for (int i = 0; i < left_size; i++)
    {
        left_value[i] = value[left + i];
        left_index[i] = index[left + i];
    }

    for (int j = 0; j < right_size; j++)
    {
        right_value[j] = value[middle + 1 + j];
        right_index[j] = index[middle + 1 + j];
    }

    int i = 0;
    int j = 0;
    int k = left;

    while (i < left_size && j < right_size)
    {
        if (left_value[i] >= right_value[j])
        {
            value[k] = left_value[i];
            index[k] = left_index[i];
            i++;
        }
        else
        {
            value[k] = right_value[j];
            index[k] = right_index[j];
            j++;
        }

        k++;
    }

    while (i < left_size)
    {
        value[k] = left_value[i];
        index[k] = left_index[i];
        i++;
        k++;
    }

    while (j < right_size)
    {
        value[k] = right_value[j];
        index[k] = right_index[j];
        j++;
        k++;
    }
}

void merge_sort(double value[], int index[], int left, int right)
{
    if (left < right)
    {
        int middle = (left + right) / 2;

        merge_sort(value, index, left, middle);
        merge_sort(value, index, middle + 1, right);

        merge(value, index, left, middle, right);
    }
}

void build_alternate(int sorted_index[], int greedy_permutation[])
{
    int left = 1;
    int right = n;
    int position = 1;

    while (left <= right)
    {
        if (left == right)
        {
            greedy_permutation[position++] = sorted_index[left];
        }
        else
        {
            greedy_permutation[position++] = sorted_index[left];
            greedy_permutation[position++] = sorted_index[right];
        }

        left++;
        right--;
    }
}

/*
    Greedy initial solution generation.

    Each component is scored by reliability-per-unit-weight
    (rel[i] / wt[i]) rather than raw reliability alone, then sorted
    descending and arranged alternately: best, worst, second-best,
    second-worst, ...

    This is the sole initial-solution generator used by main() in
    this program, since its purpose is to evaluate the standalone
    greedy strategy (no subsequent hyper-heuristic search).
*/
void generate_initial_solution(int sol_out[], int size)
{
    double score[MAXN + 2];
    int sorted_index[MAXN + 2];

    for (int index = 1; index <= size; index++)
    {
        double weight = (wt[index] > 0) ? (double)wt[index] : 1.0;

        score[index] = rel[index] / weight;
        sorted_index[index] = index;
    }

    merge_sort(score, sorted_index, 1, size);

    build_alternate(sorted_index, sol_out);
}

void print_result_row(const char *name, int permutation[], double reliability)
{
    printf("\n%s\n", name);
    print_solution(permutation);
    printf("Reliability = %.10lf\n", reliability);
    printf("Failure Probability = %.10lf\n", 1.0 - reliability);
}

int main(int argc, char *argv[])
{
    if (argc != 3)
    {
        printf("Usage: %s inputfile k\n", argv[0]);
        return 1;
    }

    /* Read input file */
    read_input(argv[1]);

    /* Read k from command line */
    k = atoi(argv[2]);

    if (k <= 0 || k > n)
    {
        printf("Invalid k\n");
        return 1;
    }

    /* Build the greedy arrangement: score by reliability/weight,
       sort descending, then alternate-place best/worst/... */
    generate_initial_solution(sol, n);

    /* Calculate reliability of the greedy arrangement */
    double reliability = calculate_reliability(sol);

    /* Print only the reliability */
    printf("%.10lf\n", reliability);

    return 0;
}
