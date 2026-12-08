// linspace.c —— 等差数列（linspace）的几种实现
//
// 生成的序列包含首尾两个端点，等价于 numpy.linspace / MATLAB linspace。
// 所有函数约定：
//   n == 0    直接返回 0，不写 out；
//   n == 1    返回且仅返回起点；
//   out == NULL 且 n > 0  返回 -1；
//   其余情况返回 0，成功时 out[0] == start、out[n-1] == end 精确成立。
//
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <float.h>

/**
 * 生成等差数列（含首尾）。
 *
 * 每一点直接由整数 i 算出归一化位置 t = i/(n-1)，误差不跨点累积。
 * 该写法在跨零区间（start、end 异号、结果靠近 0）会发生灾难性抵消：
 * start + span*t 中两个大数相减，把 t 的舍入误差放大了 |start|/|span| 倍。
 *
 * @param start 起始值（包含）
 * @param end   结束值（包含）
 * @param n     点的数量
 * @param out   输出数组，调用方保证容量 >= n
 * @return      0 成功；-1 参数错误
 */
int linspace_ds_1(double start, double end, uint32_t n, double *out)
{
	if (n > 0 && out == NULL)
	{
		return -1;
	}
	if (n == 0)
	{
		return 0;
	}
	if (n == 1)
	{
		// 单点约定：返回起点
		out[0] = start;
		return 0;
	}

	const uint32_t last = n - 1;         // 整数分母，精确
	const double   span = end - start;   // 区间长度，只算一次

	for (uint32_t i = 0; i < n; ++i)
	{
		double t = (double)i / (double)last;   // t ∈ [0,1]
		out[i]   = start + span * t;
	}

	// 端点强制精确，消除 t=0/1 时的残余舍入
	out[0]    = start;
	out[last] = end;

	return 0;
}

/**
 * 同上，但用 fma 把 (span*t + start) 合成一次舍入。
 *
 * fma 只省掉乘积那一次舍入，对 t 的舍入误差和 span 的减法误差无能为力，
 * 因此跨零区间与 linspace_ds_1 逐点相同；在没有硬件 FMA 的平台上
 * fma() 会退化为 libm 软实现，明显变慢。
 *
 * @param start 起始值（包含）
 * @param end   结束值（包含）
 * @param n     点的数量
 * @param out   输出数组，调用方保证容量 >= n
 * @return      0 成功；-1 参数错误
 */
int linspace_ds_2(double start, double end, uint32_t n, double *out)
{
	if (n > 0 && out == NULL)
	{
		return -1;
	}
	if (n == 0)
	{
		return 0;
	}
	if (n == 1)
	{
		out[0] = start;
		return 0;
	}

	const uint32_t last = n - 1;
	const double   span = end - start;

	for (uint32_t i = 0; i < n; ++i)
	{
		const double t = (double)i / (double)last;
		// span*t + start，只舍入一次
		out[i] = fma(span, t, start);
	}

	out[0]    = start;
	out[last] = end;

	return 0;
}

/**
 * 加权平均形式：分子保持两端点的原始量级，除法放到最后一步。
 *
 * 这样跨零区间不会发生灾难性抵消，对 [0,1]、[-1,1] 这类区间可做到
 * 全程正确舍入。代价是分子会比输入大 (n-1) 倍：
 * 当 max(|start|,|end|) * (n-1) 超过 DBL_MAX 时，中间量溢出成 inf。
 *
 * @param start 起始值（包含）
 * @param end   结束值（包含）
 * @param n     点的数量
 * @param out   输出数组，调用方保证容量 >= n
 * @return      0 成功；-1 参数错误
 */
int linspace_me_1(double start, double end, uint32_t n, double *out)
{
	if (n > 0 && out == NULL)
	{
		return -1;
	}
	if (n == 0)
	{
		return 0;
	}
	if (n == 1)
	{
		out[0] = start;
		return 0;
	}

	const uint32_t last = n - 1;

	for (uint32_t i = 0; i < n; ++i)
	{
		out[i] = (start * (double)(last - i) + end * (double)i) / (double)last;
	}

	return 0;
}

// 只在“不缩放就会溢出”时才返回缩放系数，否则返回 1.0。
//
// 约束：max(|start|,|end|) * (n-1) * scaler 保持在 DBL_MAX 以内。
// 取 scaler = 2^-e（e 为 max_mag*last 的二进制指数）时该乘积落在 [0.5,1)，
// 分子不超过 n-1，绝不溢出；又因为 2 的幂在二进制浮点里是精确缩放，
// 不改变 start/end 的尾数，所以结果与 linspace_me_1 逐位相同。
//
// 两处必要的保护：
//   e > 1022：2^-e < DBL_MIN，scaler 本身会下溢成 0，此时不缩放；
//   e < -1022：2^-e > DBL_MAX，scaler 本身会溢出成 inf，此时不缩放
//   （这种情形 max_mag*last 很小，本来就不会溢出，不缩放是安全的）。
static double safe_scaler(double start, double end, uint32_t last)
{
	double max_mag = fabs(start);
	if (fabs(end) > max_mag)
	{
		max_mag = fabs(end);
	}

	long double x = (long double)max_mag * (long double)last;
	if (!isfinite(x))
	{
		// start/end 本身是 inf/nan
		return 1.0;
	}
	if (x <= (long double)DBL_MAX)
	{
		// 不缩放也不会溢出
		return 1.0;
	}

	int e = (int)floorl(log2l(x));   // 2^e <= x < 2^(e+1)
	if (e > 1022)
	{
		// 再大 scaler 就下溢了
		e = 1022;
	}
	if (e < -1022)
	{
		e = -1022;
	}

	return ldexp(1.0, -e);           // 精确的 2^-e
}

/**
 * 防溢出版：先按 2 的幂缩放两端点，再走 me_1 的加权平均形式。
 *
 * 与 linspace_me_1 的区别只在中间量的量级：缩放是精确的 2 的幂，
 * 正常区间 scaler 恒为 1.0，因此结果与 me_1 逐位相同、不引入新舍入；
 * 而 me_1 会溢出的区间（如 [3e307, 9e307]）能全部救回。
 *
 * 注意：缩放后的端点和分母必须各自先算成独立变量（sa/sb/den），
 * 不能写成一个表达式里的 "scaler*start*..." 再除以 "(last*scaler)"。
 * 否则 -Ofast/-ffast-math 会把 scaler 当成可约因子直接消掉，
 * 防溢出保护就失效了（实测：表达式写法的 -Ofast 版本会重新出现 inf）。
 *
 * @param start 起始值（包含）
 * @param end   结束值（包含）
 * @param n     点的数量
 * @param out   输出数组，调用方保证容量 >= n
 * @return      0 成功；-1 参数错误
 */
int linspace_me_2(double start, double end, uint32_t n, double *out)
{
	if (n > 0 && out == NULL)
	{
		return -1;
	}
	if (n == 0)
	{
		return 0;
	}
	if (n == 1)
	{
		out[0] = start;
		return 0;
	}

	const uint32_t last = n - 1;

	const double scaler = safe_scaler(start, end, last);
	const double sa     = scaler * start;
	const double sb     = scaler * end;
	const double den    = (double)last * scaler;

	for (uint32_t i = 0; i < n; ++i)
	{
		out[i] = (sa * (double)(last - i) + sb * (double)i) / den;
	}

	// 端点强制精确，与 ds_1/ds_2/me_1 的端点约定一致
	out[0]    = start;
	out[last] = end;

	return 0;
}
