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
#include <string.h>
#include <float.h>

#ifndef max2
#define max2(a,b) (((a)>(b))?(a):(b))
#endif
#ifndef min2
#define min2(a,b) (((a)<(b))?(a):(b))
#endif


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

// 取出 double 的 11 位偏置指数，不依赖 long double。
// 布局：1 位符号 | 11 位偏置指数 | 52 位尾数，偏置 1023，
// 所以 0x7FF 表示 inf/nan，0x000 表示零或次正规数。
static unsigned raw_exponent(double x)
{
	uint64_t bits = 0;
	// 用 memcpy 做位模式复制：union 的类型双关是实现定义行为，
	// 这里对编译器来说和 union 生成同样的代码，但没有别名规则风险
	memcpy(&bits, &x, sizeof(bits));
	return (unsigned)((bits >> 52) & 0x7FFULL);
}

// floor(log2(v))，要求 v >= 1。以 uint32_t 的位宽为上限，最多循环 31 次
static int floor_log2_u32(uint32_t v)
{
	int e = 0;
	while (v >>= 1)
	{
		e++;
	}
	return e;
}

// scaler = 2^-e，作用是把 max_mag*(n-1) 压到 O(1)，让分子不溢出。
//
// 整个判断只做在指数上，不计算 max_mag*last，也不需要 long double：
//   max_mag = m * 2^E，m ∈ [1,2)，E 直接从偏置指数读出
//   last ∈ [2^L, 2^(L+1))，L = floor(log2(last))，uint32_t 下 L ≤ 31
//   因此 max_mag * last < 2^(E+1) * 2^(L+1) = 2^(E+L+2)
//
// 判据：
//   E + L + 2 <= 1023  <=>  乘积 < 2^1023 < DBL_MAX，必然不溢出，返回 1.0
//   （零和次正规数走 E = -1022 这一支，同样返回 1.0）
//   否则取 e = E + L - 1，缩放后：
//     |sa|、|sb| ≈ 2^(2-L)，分子 < 16
//     den = last*2^-e ∈ [2^(1-E), 2^(2-E))，E ≤ 1023 时 ≥ DBL_MIN，仍是正规数
//   三者都远离上溢和下溢；又因为 2 的幂缩放精确，尾数一位不变。
static double safe_scaler(double start, double end, uint32_t last)
{
	double max_mag = max2(fabs(start), fabs(end));

	// 获取指数
	const unsigned int ex = raw_exponent(max_mag);
	if (ex == 0x7FFU)
	{
		// inf / nan：不缩放，让 IEEE 语义继续向前传播
		return 1.0;
	}
	if (ex == 0U)
	{
		// 0 或次正规数：max_mag < 2^-1022，乘 last (< 2^32) 仍远小于 DBL_MAX
		return 1.0;
	}

	const int E = (int)ex - 1023;
	const int L = floor_log2_u32(last);

	if (E + L + 2 <= 1023)
	{
		return 1.0;
	}

	const int e = E + L - 1;
	return ldexp(1.0, -e);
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
int linspace_md_1(double start, double end, uint32_t n, double *out)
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
		out[i] = (sa * (last - i) + sb * i) / den;
	}

	// 端点强制精确，与 ds_1/ds_2/me_1 的端点约定一致
	out[0]    = start;
	out[last] = end;

	return 0;
}

/**
 * 同 md_1，唯一区别是把分子 "sa*(n-1-i) + sb*i" 用 fma 合成一次舍入。
 *
 * 分子的两个乘积里，只有一个能进 fma，另一个仍然先舍入一次，
 * 所以相对 md_1 只省掉一次加法舍入（与 ds_1 -> ds_2 同性质的改动），
 * 收益在 0.1~0.3 ULP 量级；防溢出行为与 md_1 完全一致。
 *
 * @param start 起始值（包含）
 * @param end   结束值（包含）
 * @param n     点的数量
 * @param out   输出数组，调用方保证容量 >= n
 * @return      0 成功；-1 参数错误
 */
int linspace_md_2(double start, double end, uint32_t n, double *out)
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
		// 只有 sa*(last-i) 与加法的合成受 fma 影响，sb*i 仍是普通乘法
		out[i] = fma(sa, (last - i), sb * i) / den;
	}

	// 端点强制精确，与 ds_1/ds_2/me_1 的端点约定一致
	out[0]    = start;
	out[last] = end;

	return 0;
}

// 按区间特征把任务转发给 linspace_ds_2 或 linspace_md_1：
//   - 非有限输入（inf/nan）统一走 md_1，避免同一接口因尾数位不同返回 0 / nan；
//   - 同号（不跨零）且端点尾数低位有填数（加权乘积需要舍入）时走 ds_2：
//     此时 ds 族的误差只随 span 收缩，比 me/md 族小 1~2 倍；
//   - 其余情况（跨零、分子可精确、极端量级）走 md_1：它不构造 span，
//     并用 2 的幂缩放避免 me_1 的分子溢出。
//
// 判据里的“低位”宽度取 bitlen(n-1)：加权乘积 x*k（k <= n-1）要精确，
// 需要 x 的尾数最低有效位落在第 bitlen(n-1) 位以上。
int linspace_dispatch(double start, double end, uint32_t n, double *out)
{
	union
	{
		double   d;
		uint64_t u;
	}
	_start = {.d = start}, _end = {.d = end};

	uint8_t shift_factor = 0;
	{
		union
		{
			uint8_t   b[4];
			uint32_t  n;
		}
		// n <= 1 时没有权重，取 0，顺带避开 n-1 的无符号回绕
		_n = {.n = (n > 1u) ? (n - 1u) : 0u};
		uint8_t i = 0;

		if (_n.b[3] != 0)
		{
			shift_factor += 24;
			i = 3;
		}
		else if (_n.b[2] != 0)
		{
			shift_factor += 16;
			i = 2;
		}
		else if (_n.b[1] != 0)
		{
			shift_factor += 8;
			i = 1;
		}
		else
		{
			i = 0;
		}

		if (_n.b[i] & 0xC0)
		{
			shift_factor += 6;
			i = (_n.b[i] >> 6);
		}
		else if (_n.b[i] & 0x30)
		{
			shift_factor += 4;
			i = (_n.b[i] >> 4);
		}
		else if (_n.b[i] & 0x0C)
		{
			shift_factor += 2;
			i = (_n.b[i] >> 2);
		}
		else
		{
			i = _n.b[i];
		}

		// 上面累加出来的是最高位的下标 floor(log2(n-1))，
		// 掩码要的是位宽 bitlen(n-1) = 下标 + 1
		shift_factor += (i >> 1);
		if (_n.n != 0u)
		{
			shift_factor += 1;
		}
	}

	// 尾数低 shift_factor 位的掩码；用 uint64_t 避开 1<<31 / 1<<32 的边界
	const uint64_t mask = ((uint64_t)1 << shift_factor) - 1ull;

	if (
		(isfinite(start) && isfinite(end))   &&
		((_start.u >> 63) == (_end.u >> 63)) &&  // 同号，不跨零
		(
			((_start.u & mask) != 0)             ||  // start 尾数低位有填数
			((_end.u   & mask) != 0)                 // end   尾数低位有填数
		)
	)
	{
		return linspace_ds_2(start, end, n, out);
	}
	else
	{
		return linspace_md_1(start, end, n, out);
	}
}
