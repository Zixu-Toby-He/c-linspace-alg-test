#ifndef LINESPACE_H
#define LINESPACE_H

#include <stdint.h>

// 等差数列（含首尾）：
//   n == 0    返回 0，不写 out
//   n == 1    返回且仅返回起点
//   out == NULL 且 n > 0  返回 -1
//   成功返回 0，且 out[0] == start、out[n-1] == end 精确成立

// 基础形式：start + (end-start)*(i/(n-1))
int linspace_ds_1(double start, double end, uint32_t n, double *out);

// 同上，用 fma 合成一次舍入（依赖硬件 FMA 才有性能优势）
int linspace_ds_2(double start, double end, uint32_t n, double *out);

// 加权平均形式：(start*(n-1-i) + end*i) / (n-1)
int linspace_me_1(double start, double end, uint32_t n, double *out);

// 防溢出版：2 的幂缩放后走 me_1 形式，正常区间与 me_1 逐位相同
int linspace_md_1(double start, double end, uint32_t n, double *out);

// 同 md_1，但把加权和 "sa*(n-1-i) + sb*i" 用 fma 合成一次舍入
int linspace_md_2(double start, double end, uint32_t n, double *out);

// 按区间特征转发：同号窄带走 ds_2，其余（跨零/非有限/分子可精确）走 md_1
int linspace_dispatch(double start, double end, uint32_t n, double *out);

#endif
