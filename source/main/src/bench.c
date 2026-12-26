// bench.c —— 性能测试（独立编译单元）
//
// 单独成文件的原因：本文件用 -O2 -fno-tree-vectorize 编译，
// 保证主循环不会被自动向量化。若把这段代码留在 main.c 里并用
// -O2 -mfma 编译，gcc 会把 4 个点一批地 SIMD 化，
// 测到的是“编译器改写后的循环”，而不是被调函数本身的耗时。
//
// 计时用 QueryPerformanceCounter / clock_gettime：
// C 标准库的 clock() 在 Windows 上分辨率可能只有 1~16 ms，
// 单次调用十几毫秒时会被量化成 0，导致 -O3 下测出 0.00 ns/点这种假结果。
#include <stdio.h>
#include <stdlib.h>

#if defined(_WIN32)
#include <windows.h>
#else
#include <time.h>
#endif

#include "bench.h"
#include "linspace.h"

typedef int (*linspace_fn)(double start, double end, uint32_t n, double *out);

// 被测实现表（与 main.c 保持一致）
typedef struct
{
	const char  *name;
	linspace_fn  fn;
} bench_impl_t;

static const bench_impl_t g_bench[] =
{
	{ "ds_1", linspace_ds_1 },
	{ "ds_2", linspace_ds_2 },
	{ "me_1", linspace_me_1 },
	{ "md_1", linspace_md_1 },
	{ "md_2", linspace_md_2 },
};

#define BENCH_COUNT ((int)(sizeof(g_bench) / sizeof(g_bench[0])))

// 高分辨率单调时钟，单位秒
static double now_seconds(void)
{
#if defined(_WIN32)
	static LARGE_INTEGER freq;
	static int ready = 0;
	if (!ready)
	{
		QueryPerformanceFrequency(&freq);
		ready = 1;
	}
	LARGE_INTEGER counter;
	QueryPerformanceCounter(&counter);
	return (double)counter.QuadPart / (double)freq.QuadPart;
#else
	struct timespec ts;
	clock_gettime(CLOCK_MONOTONIC, &ts);
	return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#endif
}

int bench_run(double start, double end, uint32_t n, int repeat,
              bench_entry_t *entries, int cap)
{
	if (entries == NULL || cap <= 0 || n == 0)
	{
		return 0;
	}

	double *out = (double *)malloc(sizeof(double) * (size_t)n);
	if (out == NULL)
	{
		return 0;
	}

	// 读回一个点并累加，防止编译器把整段循环判定为死代码
	volatile double sink = 0.0;
	int count = 0;

	for (int k = 0; k < BENCH_COUNT && count < cap; ++k)
	{
		double best = 1e9;
		for (int r = 0; r < repeat; ++r)
		{
			double t0 = now_seconds();
			(void)g_bench[k].fn(start, end, n, out);
			double dt = now_seconds() - t0;
			sink += out[(size_t)r % n];
			if (dt < best)
			{
				best = dt;
			}
		}
		entries[count].name = g_bench[k].name;
		entries[count].ns_per_point = best * 1e9 / (double)n;
		count++;
	}

	(void)sink;
	free(out);
	return count;
}
