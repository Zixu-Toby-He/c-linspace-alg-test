// main.c —— 等差数列（linspace）四种实现的对比测试主程序
//
// 输出分两路：
//   1. 详细报告：写入 output/test_result.txt（可用 --out 改路径）；
//   2. 简要摘要：打印到 stdout。
//
// stdout 只输出纯 ASCII：不同控制台的默认代码页（GBK / UTF-8 / 437）不一致，
// 输出中文很容易变成乱码。详细报告文件同样只用 ASCII，保证任何编辑器都能正确打开。
//
// 用法：
//   main.exe                运行全部测试
//   main.exe --help         查看用法
//
#include <stdio.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>

#if defined(_WIN32)
#include <direct.h>
#define path_mkdir(p) _mkdir(p)
#else
#include <sys/stat.h>
#include <sys/types.h>
#define path_mkdir(p) mkdir((p), 0755)
#endif

#include "linspace.h"
#include "bench.h"

// 参考值类型：有 quadmath 就用 113 位的 __float128，否则退回 long double
#if defined(HAVE_QUADMATH) && HAVE_QUADMATH
typedef __float128 real_t;
#define REF_NAME "float128, 113-bit"
#else
typedef long double real_t;
#define REF_NAME "long double"
#endif

// 默认的详细报告路径。make run 会先 cd 到 run/，所以它落在 run/output/ 下。
#define DEFAULT_REPORT_PATH "output/test_result.txt"

// ------------------------- 被测实现 -------------------------

typedef int (*linspace_fn)(double start, double end, uint32_t n, double *out);

typedef struct
{
	const char  *name;
	const char  *formula;
	linspace_fn  fn;
} impl_t;

static const impl_t g_impls[] =
{
	{ "ds_1", "start + (end-start)*(i/(n-1))",            linspace_ds_1 },
	{ "ds_2", "fma(end-start, i/(n-1), start)",           linspace_ds_2 },
	{ "me_1", "(start*(n-1-i) + end*i) / (n-1)",          linspace_me_1 },
	{ "md_1", "me_1 after exact power-of-two scaling",    linspace_md_1 },
	{ "md_2", "md_1 with one fma in the weighted sum",    linspace_md_2 },
};

#define IMPL_COUNT ((int)(sizeof(g_impls) / sizeof(g_impls[0])))

// ------------------------- 测试用例 -------------------------

// 用例分类：决定摘要里跑哪些自检项
typedef enum
{
	CASE_NORMAL = 0,    // 正常量级，md_1 应与 me_1 逐位相同
	CASE_OVERFLOW = 1,  // me_1 的中间量会溢出的区间
	CASE_DEGENERATE = 2 // 退化区间（span=0、次正规数、步长低于 1 ULP 等）
} case_kind_t;

typedef struct
{
	const char *title;
	double      start;
	double      end;
	uint32_t    n;
	case_kind_t kind;
} test_case_t;

static const test_case_t g_cases[] =
{
	// 常规区间
	{ "[0, 1] n=1000",            0.0,    1.0,               1000,    CASE_NORMAL },
	{ "[0, 1] n=3",               0.0,    1.0,               3,       CASE_NORMAL },
	{ "[0, 1e6] n=1e6",           0.0,    1000000.0,         1000000, CASE_NORMAL },
	{ "[0, 2*pi] n=1000",         0.0,    6.283185307179586, 1000,    CASE_NORMAL },
	{ "[-1, 1] n=1000",          -1.0,    1.0,               1000,    CASE_NORMAL },
	{ "[-1, 1] n=1e6",           -1.0,    1.0,               1000000, CASE_NORMAL },
	{ "[-1e6, 1e6] n=1e5",       -1e6,    1e6,               100000,  CASE_NORMAL },

	// 退化区间：步长已低于 double 分辨率
	{ "[1e15, 1e15+10] n=1001",   1e15,  1e15 + 10.0,       1001,    CASE_DEGENERATE },
	{ "[1e-300, 2e-300] n=1001",  1e-300, 2e-300,           1001,    CASE_DEGENERATE },
	{ "[1e-320, 2e-320] n=1001",  1e-320, 2e-320,           1001,    CASE_DEGENERATE },
	{ "[1e-320, 1e-320] n=1001",  1e-320, 1e-320,           1001,    CASE_DEGENERATE },
	{ "[1e300, 1e300] n=1001",    1e300,  1e300,            1001,    CASE_DEGENERATE },
	{ "[0, 0] n=1000",            0.0,    0.0,               1000,    CASE_DEGENERATE },
	{ "[0.1, 0.3] n=7",           0.1,    0.3,               7,       CASE_DEGENERATE },

	// 溢出区间：me_1 的中间量超过 DBL_MAX
	{ "[3e307, 9e307] n=1001",    3e307,  9e307,            1001,    CASE_OVERFLOW },
	{ "[9.9e307, 9.8e307] n=1001", 9.9e307, 9.8e307,        1001,    CASE_OVERFLOW },
	{ "[1.2e308, 1.7e308] n=1001", 1.2e308, 1.7e308,        1001,    CASE_OVERFLOW },
	{ "[-9e307, -3e307] n=1001", -9e307, -3e307,            1001,    CASE_OVERFLOW },
	{ "[-1e308, 1e308] n=1001",  -1e308, 1e308,             1001,    CASE_OVERFLOW },
};

#define CASE_COUNT ((int)(sizeof(g_cases) / sizeof(g_cases[0])))

// ------------------------- 结果与全局状态 -------------------------

typedef struct
{
	double max_ulp;      // 最大绝对误差（ULP）
	double mean_ulp;     // 平均绝对误差（ULP）
	long   bad;          // 误差 > 0.5 ULP 的点数（未正确舍入）
	long   exact;        // 与参考值完全相同的点数
	long   nonfinite;    // 输出 inf/nan 的点数
	long   diff_me1;     // 与 me_1 逐位不同的点数
	long   endpoint_bad; // 端点不等于 start/end 的个数
} result_t;

static FILE *g_detail = NULL;                     // 详细报告
static int   g_verbose = 0;                       // 1 时详细报告同时打到 stdout
static result_t g_acc[CASE_COUNT][IMPL_COUNT];    // 精度段的结果缓存
static bench_entry_t g_perf_small[IMPL_COUNT];    // 小规模：驻留 cache，偏计算
static bench_entry_t g_perf_big[IMPL_COUNT];      // 大规模：超出 cache，偏带宽
static int   g_perf_small_n = 0;
static int   g_perf_big_n = 0;

// 写详细报告；--verbose 时同时写 stdout
static void detail(const char *fmt, ...)
{
	va_list ap;

	if (g_detail != NULL)
	{
		va_start(ap, fmt);
		vfprintf(g_detail, fmt, ap);
		va_end(ap);
	}
	if (g_verbose)
	{
		va_start(ap, fmt);
		vprintf(fmt, ap);
		va_end(ap);
	}
}

// ------------------------- 路径与文件 -------------------------

// 逐级创建 path 的父目录
static void ensure_parent_dir(const char *path)
{
	char buf[512];
	size_t len = strlen(path);
	if (len == 0 || len >= sizeof(buf))
	{
		return;
	}

	memcpy(buf, path, len + 1);
	char *slash = strrchr(buf, '/');
	if (slash == NULL)
	{
		return;   // 没有目录部分，落在当前目录
	}
	*slash = '\0';

	// 跳过盘符前缀（如 C:）与开头的 /
	size_t begin = 0;
	if (buf[1] == ':')
	{
		begin = 3;
	}
	else if (buf[0] == '/')
	{
		begin = 1;
	}

	for (char *p = buf + begin; *p != '\0'; ++p)
	{
		if (*p == '/')
		{
			*p = '\0';
			(void)path_mkdir(buf);
			*p = '/';
		}
	}
	(void)path_mkdir(buf);
}

// ------------------------- 精度评估 -------------------------

// 返回 double 在 |x| 量级下的一个 ULP。
//
// 注意次正规数：|x| < 2^-1022 时，指数已经压到底，相邻可表示数的间距
// 固定是 DBL_TRUE_MIN = 2^-1074，不能用 2^(e-53) 去算——那样会把
// ULP 算小 2^k 倍（k 可达 50+），任何正常误差都会被放大成天文数字。
static long double ulp_of(long double x)
{
	long double ax = fabsl(x);
	if (ax < 0x1p-1022L)
	{
		// 零与次正规数
		return 0x1p-1074L;
	}

	int exp2 = 0;
	frexpl(ax, &exp2);
	return ldexpl(1.0L, exp2 - 53);
}

// 用高精度求等差数列的一个点，结果留在 real_t 里
static real_t ref_point(double start, double end, uint32_t i, uint32_t last)
{
	real_t a = (real_t)start;
	real_t b = (real_t)end;
	real_t span = b - a;
	real_t t = (real_t)i / (real_t)last;
	return a + span * t;
}

// 误差必须在 real_t 里相减，避免“参考值先降精度再比较”的二次舍入
static long double err_ulp(real_t ref, double value)
{
	real_t diff = (real_t)value - ref;
	return (long double)(diff < 0 ? -diff : diff) / ulp_of((long double)ref);
}

// 评估一个实现在一个用例上的表现
static void evaluate(const impl_t *impl, double start, double end, uint32_t n,
                     result_t *res)
{
	memset(res, 0, sizeof(*res));

	if (n == 0)
	{
		return;
	}

	double *out = (double *)malloc(sizeof(double) * (size_t)n);
	if (out == NULL)
	{
		fprintf(stderr, "ERROR: out of memory (n=%u)\n", n);
		exit(EXIT_FAILURE);
	}

	if (impl->fn(start, end, n, out) != 0)
	{
		free(out);
		res->max_ulp = -1.0;
		return;
	}

	if (n == 1)
	{
		res->exact = (out[0] == start) ? 1 : 0;
		res->endpoint_bad = res->exact ? 0 : 1;
		free(out);
		return;
	}

	// me_1 作为逐位一致性的基准
	double *base = NULL;
	if (impl->fn != linspace_me_1)
	{
		base = (double *)malloc(sizeof(double) * (size_t)n);
		if (base == NULL)
		{
			fprintf(stderr, "ERROR: out of memory (n=%u)\n", n);
			free(out);
			exit(EXIT_FAILURE);
		}
		(void)linspace_me_1(start, end, n, base);
	}

	long double sum_ulp = 0.0L;
	uint32_t last = n - 1;

	for (uint32_t i = 0; i < n; ++i)
	{
		if (!isfinite(out[i]))
		{
			res->nonfinite++;
			continue;
		}

		real_t ref = ref_point(start, end, i, last);
		long double eu = err_ulp(ref, out[i]);

		if (eu > res->max_ulp)
		{
			res->max_ulp = (double)eu;
		}
		sum_ulp += eu;
		if (eu > 0.5L)
		{
			res->bad++;
		}
		if (out[i] == (double)ref)
		{
			res->exact++;
		}
		if (base != NULL && memcmp(&out[i], &base[i], sizeof(double)) != 0)
		{
			res->diff_me1++;
		}
	}

	if (out[0] != start)
	{
		res->endpoint_bad++;
	}
	if (out[last] != end)
	{
		res->endpoint_bad++;
	}

	res->mean_ulp = (double)(sum_ulp / (long double)n);
	free(base);
	free(out);
}

// 把结果拼成 "maxULP/bad" 或 "INF/n"
static void fmt_short(const result_t *r, char *buf, size_t cap)
{
	if (r->nonfinite > 0)
	{
		snprintf(buf, cap, "INF/%ld", r->nonfinite);
	}
	else
	{
		snprintf(buf, cap, "%.3f/%ld", r->max_ulp, r->bad);
	}
}

// ------------------------- 详细报告的各段 -------------------------

static void write_header(void)
{
	detail("=====================================================================\n");
	detail(" linspace rounding-error comparison\n");
	detail("=====================================================================\n");
	detail("compiler     : %s\n", __VERSION__);
	detail("optimization : %s\n",
#if defined(__OPTIMIZE__)
	       "enabled (-O1 or higher)"
#else
	       "disabled (-O0)"
#endif
	      );
	detail("reference    : %s\n", REF_NAME);
	detail("long double  : sizeof=%zu, LDBL_MANT_DIG=%d, FLT_EVAL_METHOD=%d\n",
	       sizeof(long double), LDBL_MANT_DIG, FLT_EVAL_METHOD);
	detail("hardware FMA : %s\n",
#if defined(__FMA__) || defined(__AVX2__)
	       "yes (-mfma)"
#else
	       "no (software fma)"
#endif
	      );
	detail("case count   : %d\n", CASE_COUNT);
	detail("\nimplementations:\n");
	for (int k = 0; k < IMPL_COUNT; ++k)
	{
		detail("  %-5s %s\n", g_impls[k].name, g_impls[k].formula);
	}
	detail("\n");
}

static void write_accuracy(void)
{
	detail("---------------------------------------------------------------------\n");
	detail(" Section 1: accuracy (reference = %s)\n", REF_NAME);
	detail("   maxULP = worst |err| in double ulp; bad = points with err > 0.5 ulp\n");
	detail("---------------------------------------------------------------------\n");
	detail("%-30s %-6s %10s %10s %6s %6s %7s\n",
	       "case", "impl", "maxULP", "meanULP", "bad", "inf", "exact");

	for (int c = 0; c < CASE_COUNT; ++c)
	{
		detail("\n%s\n", g_cases[c].title);
		for (int k = 0; k < IMPL_COUNT; ++k)
		{
			result_t r;
			evaluate(&g_impls[k], g_cases[c].start, g_cases[c].end, g_cases[c].n, &r);
			g_acc[c][k] = r;

			char row[200];
			if (r.nonfinite > 0)
			{
				snprintf(row, sizeof(row), "%-6s %10s %10s %6ld %6ld %7ld",
				         g_impls[k].name, "INF", "INF",
				         r.bad, r.nonfinite, r.exact);
			}
			else
			{
				snprintf(row, sizeof(row), "%-6s %10.3f %10.3f %6ld %6ld %7ld",
				         g_impls[k].name, r.max_ulp, r.mean_ulp,
				         r.bad, r.nonfinite, r.exact);
			}
			detail("%-30s %s\n", "", row);
		}
	}
	detail("\n");
}

static void write_equivalence(void)
{
	detail("---------------------------------------------------------------------\n");
	detail(" Section 2: bitwise equivalence against me_1 (0 = identical)\n");
	detail("---------------------------------------------------------------------\n");
	detail("%-30s %-6s %8s\n", "case", "impl", "diff");

	for (int c = 0; c < CASE_COUNT; ++c)
	{
		int first = 1;
		for (int k = 0; k < IMPL_COUNT; ++k)
		{
			if (g_impls[k].fn == linspace_me_1)
			{
				continue;
			}
			detail("%-30s %-6s %8ld\n",
			       first ? g_cases[c].title : "",
			       g_impls[k].name,
			       g_acc[c][k].diff_me1);
			first = 0;
		}
	}
	detail("\n");
}

static void write_boundary(void)
{
	detail("---------------------------------------------------------------------\n");
	detail(" Section 3: boundary behaviour\n");
	detail("---------------------------------------------------------------------\n");

	double tmp[8];

	detail("n=1 returns start, n=0 returns 0, out=NULL returns -1:\n");
	for (int k = 0; k < IMPL_COUNT; ++k)
	{
		int rc1 = g_impls[k].fn(3.5, 7.5, 1, tmp);
		int rc0 = g_impls[k].fn(3.5, 7.5, 0, tmp);
		int rcn = g_impls[k].fn(3.5, 7.5, 5, NULL);
		detail("  %-5s n=1: rc=%d out=%g | n=0: rc=%d | out=NULL: rc=%d\n",
		       g_impls[k].name, rc1, tmp[0], rc0, rcn);
	}

	detail("\nnon-finite input (first output value):\n");
	typedef struct { const char *title; double start; double end; } special_t;
	const special_t specials[] =
	{
		{ "start=inf", INFINITY,   1.0 },
		{ "end=inf",   0.0,        INFINITY },
		{ "start=nan", NAN,        1.0 },
		{ "both=-inf", -INFINITY, -INFINITY },
	};
	for (int s = 0; s < (int)(sizeof(specials) / sizeof(specials[0])); ++s)
	{
		detail("  %-10s", specials[s].title);
		for (int k = 0; k < IMPL_COUNT; ++k)
		{
			int rc = g_impls[k].fn(specials[s].start, specials[s].end, 4, tmp);
			detail("  %s:rc=%d,o0=%g", g_impls[k].name, rc, tmp[0]);
		}
		detail("\n");
	}
	detail("\n");
}

static void write_performance(void)
{
	// 小规模：512 KB 的输出数组常驻 L2，测的是纯计算开销。
	// 单次约 50 us，远大于 QueryPerformanceCounter 的 100 ns 刻度，分辨率约 0.2%
	enum { SMALL_N = 65536, SMALL_REPEAT = 2000 };
	// 大规模：160 MB 超过 LLC，测的是写内存带宽
	enum { BIG_N = 20000000, BIG_REPEAT = 20 };

	detail("---------------------------------------------------------------------\n");
	detail(" Section 4: performance\n");
	detail("---------------------------------------------------------------------\n");

	g_perf_small_n = bench_run(-1.0, 1.0, (uint32_t)SMALL_N, SMALL_REPEAT,
	                           g_perf_small, IMPL_COUNT);
	g_perf_big_n = bench_run(-1.0, 1.0, (uint32_t)BIG_N, BIG_REPEAT,
	                         g_perf_big, IMPL_COUNT);

	if (g_perf_small_n == 0 && g_perf_big_n == 0)
	{
		detail("  out of memory, performance test skipped\n\n");
		return;
	}

	detail("  4a) compute-bound: n=%d (512 KB, fits in L2), best of %d\n",
	       SMALL_N, SMALL_REPEAT);
	for (int k = 0; k < g_perf_small_n; ++k)
	{
		detail("      %-5s %7.3f ns/point\n",
		       g_perf_small[k].name, g_perf_small[k].ns_per_point);
	}

	detail("  4b) throughput: n=%d (160 MB, exceeds cache), best of %d\n",
	       BIG_N, BIG_REPEAT);
	for (int k = 0; k < g_perf_big_n; ++k)
	{
		detail("      %-5s %7.3f ns/point\n",
		       g_perf_big[k].name, g_perf_big[k].ns_per_point);
	}
	detail("\n");
}

// ------------------------- stdout 简要摘要 -------------------------

// 摘要里额外展示的用例下标（对应 g_cases）：[0,1]、[-1,1]、两个溢出区
static const int g_summary_rows[] = { 0, 4, 14, 18 };
#define SUMMARY_ROW_COUNT ((int)(sizeof(g_summary_rows) / sizeof(g_summary_rows[0])))

static void write_summary(const char *path, int sections)
{
	printf("linspace comparison - quick summary\n");
	printf("  build  : %s, reference %s\n", __VERSION__, REF_NAME);
	printf("  report : %s\n", path);

	if (sections & 1)
	{
		printf("\n  accuracy (maxULP/bad):\n");
		printf("    %-27s %-12s %-12s %-12s %-12s %s\n",
		       "case", "ds_1", "ds_2", "me_1", "md_1", "md_2");
		for (int j = 0; j < SUMMARY_ROW_COUNT; ++j)
		{
			int c = g_summary_rows[j];
			char cell[IMPL_COUNT][32];
			for (int k = 0; k < IMPL_COUNT; ++k)
			{
				fmt_short(&g_acc[c][k], cell[k], sizeof(cell[k]));
			}
			printf("    %-27s %-12s %-12s %-12s %-12s %s\n",
			       g_cases[c].title, cell[0], cell[1], cell[2], cell[3], cell[4]);
		}
	}

	// 自检：正常区间的逐位一致 + md_1 从不产生 inf/nan
	long diff_total = 0;
	long m2_inf = 0;
	long m1_overflow_inf = 0;
	long overflow_cases = 0;

	for (int c = 0; c < CASE_COUNT; ++c)
	{
		m2_inf += g_acc[c][3].nonfinite;
		if (g_cases[c].kind == CASE_NORMAL)
		{
			diff_total += g_acc[c][3].diff_me1;
		}
		if (g_cases[c].kind == CASE_OVERFLOW)
		{
			overflow_cases++;
			m1_overflow_inf += g_acc[c][2].nonfinite;
		}
	}

	// 只有跑了精度段，g_acc 才有内容，自检才有意义
	if (sections & 1)
	{
		printf("\n  checks:\n");
		printf("    md_1 identical to me_1 in normal cases : %s (%ld differing points)\n",
		       diff_total == 0 ? "PASS" : "FAIL", diff_total);
		printf("    md_1 never yields inf/nan               : %s (%ld bad points)\n",
		       m2_inf == 0 ? "PASS" : "FAIL", m2_inf);
		if (overflow_cases > 0)
		{
			printf("    me_1 overflows where md_1 survives      : %s (%ld inf in %ld cases)\n",
			       m1_overflow_inf > 0 ? "PASS" : "N/A", m1_overflow_inf, overflow_cases);
		}
	}

	if (sections & 8)
	{
		if (g_perf_small_n > 0)
		{
			printf("\n  performance, compute-bound (n=65536, ns/point):");
			for (int k = 0; k < g_perf_small_n; ++k)
			{
				printf("  %s %.3f", g_perf_small[k].name,
				       g_perf_small[k].ns_per_point);
			}
			printf("\n");
		}
		if (g_perf_big_n > 0)
		{
			printf("  performance, throughput (n=2e7, ns/point)   :");
			for (int k = 0; k < g_perf_big_n; ++k)
			{
				printf("  %s %.3f", g_perf_big[k].name,
				       g_perf_big[k].ns_per_point);
			}
			printf("\n");
		}
	}

	printf("\n  full report: %s\n", path);
}

// ------------------------- 入口 -------------------------

static void usage(const char *program)
{
	printf("usage: %s [options]\n", program);
	printf("  (no option)      run all tests\n");
	printf("  --accuracy       accuracy only\n");
	printf("  --equiv          bitwise equivalence only\n");
	printf("  --boundary       boundary cases only\n");
	printf("  --perf           performance only\n");
	printf("  --out <path>     detailed report path (default: %s)\n", DEFAULT_REPORT_PATH);
	printf("  --verbose        also print the detailed report to stdout\n");
	printf("  --help           show this help\n");
}

int main(int argc, char *argv[])
{
	setvbuf(stdout, NULL, _IONBF, 0);

	int sections = 0;               // 位掩码：1=精度 2=一致性 4=边界 8=性能
	const char *report_path = DEFAULT_REPORT_PATH;

	for (int i = 1; i < argc; ++i)
	{
		if (strcmp(argv[i], "--help") == 0)
		{
			usage(argv[0]);
			return EXIT_SUCCESS;
		}
		else if (strcmp(argv[i], "--accuracy") == 0)
		{
			sections |= 1;
		}
		else if (strcmp(argv[i], "--equiv") == 0)
		{
			sections |= 2;
		}
		else if (strcmp(argv[i], "--boundary") == 0)
		{
			sections |= 4;
		}
		else if (strcmp(argv[i], "--perf") == 0)
		{
			sections |= 8;
		}
		else if (strcmp(argv[i], "--verbose") == 0)
		{
			g_verbose = 1;
		}
		else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc)
		{
			report_path = argv[++i];
		}
		else
		{
			fprintf(stderr, "ERROR: unknown option: %s\n", argv[i]);
			usage(argv[0]);
			return EXIT_FAILURE;
		}
	}

	if (sections == 0)
	{
		sections = 1 | 2 | 4 | 8;
	}

	ensure_parent_dir(report_path);
	g_detail = fopen(report_path, "w");
	if (g_detail == NULL)
	{
		fprintf(stderr, "WARNING: cannot open report file: %s\n", report_path);
		fprintf(stderr, "         detailed report disabled, summary still goes to stdout\n");
		report_path = "(disabled)";
	}
	else
	{
		write_header();
	}

	// 精度段本来就顺带填好 g_acc；只跑别的段时也要先算出来
	if ((sections & 1) || (sections & 2))
	{
		if (sections & 1)
		{
			write_accuracy();
		}
		else
		{
			for (int c = 0; c < CASE_COUNT; ++c)
			{
				for (int k = 0; k < IMPL_COUNT; ++k)
				{
					evaluate(&g_impls[k], g_cases[c].start, g_cases[c].end,
					         g_cases[c].n, &g_acc[c][k]);
				}
			}
		}
	}

	if (sections & 2)
	{
		write_equivalence();
	}
	if (sections & 4)
	{
		write_boundary();
	}
	if (sections & 8)
	{
		write_performance();
	}

	if (g_detail != NULL)
	{
		fclose(g_detail);
		g_detail = NULL;
	}

	write_summary(report_path, sections);
	return EXIT_SUCCESS;
}
