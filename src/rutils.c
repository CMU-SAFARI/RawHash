#include "rutils.h"
#include <stdlib.h>
#include <string.h>
#include <locale.h>
#include <math.h>
#include <sys/time.h>
#include <sys/resource.h>

unsigned char seq_nt4_table[256] = {
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 0, 4, 1, 4, 4, 4, 2,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 3, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
    4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
	
double ri_realtime(void)
{
	struct timeval tp;
	gettimeofday(&tp, NULL);
	return tp.tv_sec + tp.tv_usec * 1e-6;
}

double ri_cputime(void)
{
	struct rusage r;
	getrusage(RUSAGE_SELF, &r);
	return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
}

long ri_peakrss(void)
{
	struct rusage r;
	getrusage(RUSAGE_SELF, &r);
#ifdef __linux__
	return r.ru_maxrss * 1024;
#else
	return r.ru_maxrss;
#endif
}

#ifdef __linux__
#include <sys/resource.h>
#include <sys/time.h>
void liftrlimit()
{
	struct rlimit r;
	getrlimit(RLIMIT_AS, &r);
	r.rlim_cur = r.rlim_max;
	setrlimit(RLIMIT_AS, &r);
}
#else
void liftrlimit() {}
#endif

char* strsep(char** stringp, const char* delim) {
    char* start = *stringp;
    char* p;

    p = (start != NULL) ? strpbrk(start, delim) : NULL;

    if (p == NULL) {
        *stringp = NULL;
    } else {
        *p = '\0';
        *stringp = p + 1;
    }

    return start;
}

uint32_t rev_complement(uint32_t x, const short k) {
    uint32_t y = 0;
    for (short i = 0; i < k; i++) {
        y = (y<<2) | ((x&3)^3);
        x >>= 2;
    }
    return y;
}

int compare_value_index_pairs(const void* a, const void* b) {
    float diff = ((ri_porei_t*)a)->pore_val - ((ri_porei_t*)b)->pore_val;
    return (diff < 0)?-1:(diff > 0);
}

ri_porei_t* create_sorted_pairs(const ri_pore_t* pore) {
    double sum = 0, sum2 = 0, mean, std_dev;

    // First pass: Calculate mean and standard deviation
    for (uint32_t i = 0; i < pore->n_pore_vals; i++) {
        sum += pore->pore_vals[i];
        sum2 += pore->pore_vals[i] * pore->pore_vals[i];
    }
    mean = sum / pore->n_pore_vals;
    std_dev = sqrt(sum2 / pore->n_pore_vals - mean * mean);

    // Allocate memory for pairs
    ri_porei_t* pairs = (ri_porei_t*)malloc(pore->n_pore_vals * sizeof(ri_porei_t));

    // Second pass: Normalize values and create pairs
    for (uint32_t i = 0; i < pore->n_pore_vals; i++) {
        pairs[i].pore_val = (pore->pore_vals[i] - mean) / std_dev; // Normalization
        pairs[i].ind = i;
        pairs[i].rev_ind = rev_complement(i, pore->k);
    }

    // Sort pairs based on normalized pore_val
    qsort(pairs, pore->n_pore_vals, sizeof(ri_porei_t), compare_value_index_pairs);
    return pairs;
}

//Generate all possible k-mers given const short k (k-mer length) using 2-bit representation and store it in an array
uint32_t* generate_kmers(const short k) {
    mm128_t kmerVal;
    uint32_t* kmers = (uint32_t*)malloc((1U<<k) * sizeof(uint32_t));
    for (uint32_t i = 0; i < (1U<<k); i++) {
        uint32_t x = i;
        uint32_t y = 0;
        for (short j = 0; j < k; j++) {
            y = (y<<2) | (x&3);
            x >>= 2;
        }
        kmers[i] = y;
    }
    return kmers;
}

void load_pore(const char* fpore, const short k, const short lev_col, ri_pore_t* pore){
	FILE* fp = fopen(fpore, "r");
	if(fp == NULL){
		fprintf(stderr, "Error: cannot open file %s\n", fpore);
		return;
	}

	uint32_t expected = 1U << (2 * k);
	pore->pore_vals = (float*)malloc(sizeof(float) * expected);
	char line[1024];
	char* token;
	uint32_t i = 0;
	double mean = 0, std_dev = 0, sum = 0, sum2 = 0;

	while(fgets(line, sizeof(line), fp) != NULL){
		if(!strncmp(line, "kmer", 4)) continue;
		if(line[0] == '\n' || line[0] == '\r' || line[0] == '\0') continue;
		if(i >= expected){
			fprintf(stderr, "Error: pore model '%s' has more than %u entries for k=%d (check -k or pass --r10 for 9-mer models)\n", fpore, expected, k);
			free(pore->pore_vals); pore->pore_vals = NULL;
			fclose(fp);
			return;
		}
		char* rest = line;
		int j = 0, found = 0;
		while((token = strsep(&rest, "\t")) != NULL){
			if(j++ == lev_col){
				float value;
				if (sscanf(token, "%f", &value) == 1) {
					pore->pore_vals[i] = value;
					sum += value;
					sum2 += value*value;
					found = 1;
				} else {
					fprintf(stderr, "Error: cannot convert '%s' to float\n", token);
					free(pore->pore_vals); pore->pore_vals = NULL;
					fclose(fp);
					return;
				}
				break;
			}
		}
		if(!found){
			fprintf(stderr, "Error: column %d not found in pore model '%s' at entry %u\n", lev_col, fpore, i);
			free(pore->pore_vals); pore->pore_vals = NULL;
			fclose(fp);
			return;
		}
		i++;
	}
	fclose(fp);

	if(i != expected){
		fprintf(stderr, "Error: pore model '%s' has %u entries, expected %u for k=%d (check -k or pass --r10 for 9-mer models)\n", fpore, i, expected, k);
		free(pore->pore_vals); pore->pore_vals = NULL;
		return;
	}

	mean = sum / i;
	double var = sum2 / i - mean * mean;
	std_dev = var > 0.0 ? sqrt(var) : 1.0;

	for(uint32_t j = 0; j < i; ++j) pore->pore_vals[j] = (pore->pore_vals[j]-mean)/std_dev;

	pore->n_pore_vals = expected;
	pore->k = k;
	pore->pore_inds = create_sorted_pairs(pore);
}

// #define sort_key_128x(a) ((a).x)
KRADIX_SORT_INIT(128x, mm128_t, sort_key_128x, 8) 

// #define sort_key_64(x) (x)
KRADIX_SORT_INIT(64, uint64_t, sort_key_64, 8)

KSORT_INIT_GENERIC(uint32_t)
KSORT_INIT_GENERIC(uint64_t)