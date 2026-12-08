#ifndef BENCH_H
#define BENCH_H

#include <stdint.h>

// 性能测试：对四种实现跑 n 点的批量调用，返回单点耗时。
// 单独成文件是为了让它能以“不适合自动向量化”的选项编译，
// 否则 gcc -O2 -mfma 会把循环向量化，测到的不是函数本身的开销。

typedef struct
{
	const char *name;          // 实现短名，如 "ds_1"
	double      ns_per_point;  // 单点耗时（ns）
} bench_entry_t;

// 跑性能测试并填充 entries（最多 cap 项），返回实际写入的条目数。
int bench_run(double start, double end, uint32_t n, int repeat,
              bench_entry_t *entries, int cap);

#endif
