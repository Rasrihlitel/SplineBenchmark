#include "splineFunc.h"
#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <fstream>
#include <omp.h>
#include <mkl_lapacke.h>

//Подготовка входных координат
void prepareCoord(std::vector<Real>& x, std::vector<Real>& y) {
	if (x.size() != y.size())
		throw std::invalid_argument("The number of x and y coordinates does not match");
	if (x.size() < 2)
		throw std::invalid_argument("The number of coordinates cannot be less than 2");
	bool isSort = true;
	for (size_t i = 0; i < x.size() - 1; i++) {
		if (x[i + 1] < x[i]) { isSort = false; break; }
	}
	if (isSort) return;
	std::vector<std::pair<Real, Real>> coords(x.size());
	for (size_t i = 0; i < x.size(); i++) {
		coords[i] = { x[i], y[i] };
	}
	std::sort(coords.begin(), coords.end());
	for (size_t i = 0; i < x.size(); i++) {
		x[i] = coords[i].first;
		y[i] = coords[i].second;
	}
}

//Решение трехдиагональной матрицы методом прогонки Томаса
void sweepMethod(
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	SplineWorkspace& ws
) {
	const size_t size = x.size();
	for (size_t i = 1; i < size - 1; ++i) {
		Real A = x[i] - x[i - 1];
		Real B = x[i + 1] - x[i];
		Real C = Real(2) * (A + B);
		Real F = Real(6) * ((y[i + 1] - y[i]) / B
			- (y[i] - y[i - 1]) / A);
		Real denom = Real(1) / (C - ws.alpha[i - 1] * A);
		ws.alpha[i] = B * denom;
		ws.beta[i] = (F - A * ws.beta[i - 1]) * denom;
	}
	for (int i = size - 2; i >= 1; i--)
		ws.coef.c[i] = ws.beta[i] - ws.alpha[i] * ws.coef.c[i + 1];
}

//Решение трехдиагональной матрицы методом циклической редукции
void cyclicReductionParallel(
    std::vector<Real>& a,
    std::vector<Real>& b,
    std::vector<Real>& c,
    std::vector<Real>& d,
    std::vector<Real>& x
) {
	size_t size = b.size() - 2;
    if (size == 0) return;
    if (size == 1) { x[1] = d[0] / b[0]; return; }
    size_t stride = 1;
    size_t num_equations = size;
    while (num_equations > 1) {
        size_t new_num = (num_equations + 1) / 2;
		if (stride < size) {
			Real f = c[0] / b[stride];
			b[0] -= f * a[stride];
			d[0] -= f * d[stride];
			c[0] = -f * c[stride];
		}

		size_t last_idx = (new_num - 1) * 2 * stride;
		size_t mid_end = new_num;

		if (last_idx > 0 && last_idx + stride >= size) {
			Real f = a[last_idx] / b[last_idx - stride];
			b[last_idx] -= f * c[last_idx - stride];
			d[last_idx] -= f * d[last_idx - stride];
			a[last_idx] = -f * a[last_idx - stride];
			mid_end = new_num - 1;
		}

#pragma omp parallel for schedule(static)
        for (int i = 1; i < mid_end; i++) {
            const size_t idx = i * 2 * stride;
            Real fl = a[idx] / b[idx - stride];
            Real fr = c[idx] / b[idx + stride];
            b[idx] -= fl * c[idx - stride] + fr * a[idx + stride];
            d[idx] -= fl * d[idx - stride] + fr * d[idx + stride];
            a[idx] = -fl * a[idx - stride];
            c[idx] = -fr * c[idx + stride];
        }
        stride *= 2;
        num_equations = new_num;
    }
    const size_t last_idx = ((size - 1) / stride) * stride;
    x[1 + last_idx] = d[last_idx] / b[last_idx];
	while (stride > 1) {
		stride /= 2;
		size_t step = 2 * stride;
#pragma omp parallel for schedule(static)
		for (size_t i = stride; i < size; i += step) {
			const Real right = (i + stride < size)
				? c[i] * x[1 + i + stride]
				: Real(0);
			x[1 + i] = (d[i] - a[i] * x[1 + i - stride] - right) / b[i];
		}
		size_t right_edge = ((size - 1) / step) * step + stride;
		if (right_edge < size && right_edge + stride >= size) {
			x[1 + right_edge] = (d[right_edge] -
				a[right_edge] * x[1 + right_edge - stride]) / b[right_edge];
		}
	}
}

//Обертка-подготовка для метода циклической редукции
void cyclicReductionMethod(
    const std::vector<Real>& x,
    const std::vector<Real>& y,
    SplineWorkspace& ws
) {
    const size_t size = x.size();
	//Если меньше 3, то долго будет работать, поэтому выходим
    if (size < 3) {
        ws.coef.c[0] = ws.coef.c[size - 1] = Real(0);
        return;
    }
    const size_t N = size - 2;
    for (size_t k = 0; k < N; ++k) {
        const size_t i = k + 1;
        ws.PCR_a[k] = x[i] - x[i - 1];
		ws.PCR_c[k] = x[i + 1] - x[i];;
        ws.PCR_b[k] = Real(2) * (ws.PCR_a[k] + ws.PCR_c[k]);
        ws.PCR_d[k] = Real(6) * ((y[i + 1] - y[i]) / ws.PCR_c[k]
            - (y[i] - y[i - 1]) / ws.PCR_a[k]);
    }
    cyclicReductionParallel(ws.PCR_a, ws.PCR_b, ws.PCR_c, ws.PCR_d, ws.coef.c);
    ws.coef.c[0] = Real(0);
    ws.coef.c[size - 1] = Real(0);
}

//Блочный метод прогонки - Spike
void sweepBlockThomas(
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	SplineWorkspace& ws,
	int blockInterior
) {
	const size_t size = x.size();
	//Если меньше 3, то сплайн построить нельзя
	if (size < 3) {
		ws.coef.c[0] = ws.coef.c[size - 1] = Real(0);
		return;
	}

	const size_t m = size - 2; //Число неизвестных c{1} ... c{n-1}
	size_t Bint = blockInterior > 0 ? blockInterior : 8192; //Размер каждого блока (количество внутренних точек)
	size_t M = (m + Bint - 1) / Bint; //Число блоков с округлением вверх
	size_t maxM = (size - 1) / 2; //Ограничение сверху, гарантирует, что в каждом блоке есть хотя бы 1 точка
	if (M > maxM) M = maxM;
	if (M < 1) M = 1;
	//Равномерное распределение границ по индексам
	std::vector<size_t> bnd(M + 1); 
	for (size_t b = 0; b <= M; ++b)
		bnd[b] = (b * (size - 1)) / M;
	//len - число внутренних точек блока
	size_t maxLen = 0;
	for (long long b = 0; b < M; ++b)
		maxLen = std::max(maxLen, bnd[b + 1] - bnd[b] - 1);
	//Выражение зависимостей между блоками (коэффициентами перед ними)
	std::vector<Real> lcL(M), lcR(M), lc0(M);
	std::vector<Real> rcL(M), rcR(M), rc0(M);
	const size_t mInt = M - 1;
	//Поддиагональ, диагональ, наддиагональ, правая часть пирведенной системы для границ
	std::vector<Real> P(mInt), Q(mInt), R(mInt), S(mInt);
	//Значения границ блоков
	std::vector<Real> z(M + 1, Real(0));

#pragma omp parallel
	{
		//У каждого потока свои локальные векторы
		std::vector<Real> alpha(maxLen + 2);
		std::vector<Real> beta(maxLen + 2);
		std::vector<Real> dl(maxLen + 2);
#pragma omp for schedule(static)
		for (size_t b = 0; b < M; ++b) {
			const size_t lb = bnd[b] + 1; //Первый внутренний индекс блока
			const size_t rb = bnd[b + 1] - 1; //Последний внутренний индекс блока
			const size_t len = rb - lb + 1; //Количество внутренних точек в блоке
			//Независимая обработка каждого блока 
			for (size_t t = 0; t <= len; ++t) {
				//Подсчет части выражения дл удобства
				const size_t j = lb + t;
				const Real h = x[j] - x[j - 1];
				dl[t] = (y[j] - y[j - 1]) / h;
			}
			Real af = 0, bf = 0, gf = 1; //Коэффициенты для прямого кода
			Real ab = 0, bb = 0, gb = 1; //Коэффициенты для обратного кода
			for (size_t t = 0; t < len; ++t) {
				//Индексы для прямого и обратного ходов
				const size_t iF = lb + t;
				const size_t iB = rb - t;
				//Прямой ход
				const Real AF = x[iF] - x[iF - 1];
				const Real BF = x[iF + 1] - x[iF];
				const Real CF = Real(2) * (AF + BF);
				const Real FF = Real(6) * (dl[t + 1] - dl[t]);
				Real inv = Real(1) / (CF + AF * af);
				af = -BF * inv;
				bf = (FF - AF * bf) * inv;
				gf = -AF * gf * inv;
				//Обратный ход
				if (iB == iF) {
					inv = Real(1) / (CF + BF * ab);
					ab = -AF * inv;
					bb = (FF - BF * bb) * inv;
					gb = -BF * gb * inv;
				}
				else {
					const size_t tB = iB - lb;
					const Real AB = x[iB] - x[iB - 1];
					const Real BB = x[iB + 1] - x[iB];
					const Real CB = Real(2) * (AB + BB);
					const Real FB = Real(6) * (dl[tB + 1] - dl[tB]);

					inv = Real(1) / (CB + BB * ab);
					ab = -AB * inv;
					bb = (FB - BB * bb) * inv;
					gb = -BB * gb * inv;
				}
			}
			rcL[b] = gf; rcR[b] = af; rc0[b] = bf;
			lcL[b] = ab; lcR[b] = gb; lc0[b] = bb;
		}
		//Построение редуцированной системы
#pragma omp for schedule(static)
		for (size_t b = 1; b < M; ++b) {
			const size_t k = bnd[b]; //Индекс границы между блоком b-1 и b
			const Real A = x[k] - x[k - 1];
			const Real B = x[k + 1] - x[k];
			const Real C = Real(2) * (A + B);
			const Real F = Real(6) * ((y[k + 1] - y[k]) / B - (y[k] - y[k - 1]) / A);
			const size_t i = b - 1;
			//Формирование системы для границ
			P[i] = A * rcL[b - 1];
			Q[i] = A * rcR[b - 1] + C + B * lcL[b];
			R[i] = B * lcR[b];
			S[i] = F - A * rc0[b - 1] - B * lc0[b];
		}
		//Метод прогонки Томаса для этой системы (выполняет один поток)
#pragma omp single
		{
			if (mInt > 0) {
				std::vector<Real> cp(mInt), dp(mInt);
				cp[0] = R[0] / Q[0];
				dp[0] = S[0] / Q[0];
				for (size_t i = 1; i < mInt; ++i) {
					const Real den = Q[i] - P[i] * cp[i - 1];
					cp[i] = R[i] / den;
					dp[i] = (S[i] - P[i] * dp[i - 1]) / den;
				}
				z[mInt] = dp[mInt - 1];
				for (long long i = mInt - 2; i >= 0; --i)
					z[i + 1] = dp[i] - cp[i] * z[i + 2];
				for (size_t b = 1; b < M; ++b)
					ws.coef.c[bnd[b]] = z[b];
			}
		}
#pragma omp for schedule(static)
		for (size_t b = 0; b < M; ++b) {
			const size_t lb = bnd[b] + 1;
			const size_t rb = bnd[b + 1] - 1;
			const size_t len = rb - lb + 1;
			for (size_t t = 0; t <= len; ++t) {
				const size_t j = lb + t;
				const Real h = x[j] - x[j - 1];
				dl[t] = (y[j] - y[j - 1]) / h;
			}
			//Известны левая и правая границы
			const Real L = ws.coef.c[bnd[b]];
			const Real Rv = ws.coef.c[bnd[b + 1]];
			//Стандартная прогонка для каждого блока - прямой ход
			Real aPrev = 0, bPrev = 0;
			for (size_t i = lb; i <= rb; ++i) {
				const size_t t = i - lb;
				const Real A = x[i] - x[i - 1];
				const Real B = x[i + 1] - x[i];
				const Real C = Real(2) * (A + B);
				const Real F = Real(6) * (dl[t + 1] - dl[t]);

				const Real inv = Real(1) / (C - A * aPrev);
				const Real ai = B * inv;
				const Real bi = ((i == lb) ? (F - A * L) : (F - A * bPrev)) * inv;
				alpha[t] = ai;
				beta[t] = bi;
				aPrev = ai;
				bPrev = bi;
			}
			//Обратный ход
			Real cNext = Rv;
			for (size_t i = rb; i >= lb; --i) {
				const size_t t = i - lb;
				const Real ci = beta[t] - alpha[t] * cNext;
				ws.coef.c[i] = ci;
				cNext = ci;
			}
		}
	}
	ws.coef.c[0] = Real(0);
	ws.coef.c[size - 1] = Real(0);
}

void sweepMethodMKL(
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	SplineWorkspace& ws
) {
	const size_t size = x.size();
	if (size < 3) {
		ws.coef.c[0] = ws.coef.c[size - 1] = Real(0);
		return;
	}
	const size_t n = size - 2;
	for (size_t k = 0; k < n; ++k) {
		const size_t i = k + 1;
		ws.PCR_c[k] = x[i + 1] - x[i];
		ws.PCR_b[k] = Real(2) * ((x[i] - x[i - 1]) + ws.PCR_c[k]);
		ws.PCR_d[k] = Real(6) * ((y[i + 1] - y[i]) / ws.PCR_c[k]
			- (y[i] - y[i - 1]) / (x[i] - x[i - 1]));
	}
	lapack_int info;
#ifdef USE_FLOAT
	info = LAPACKE_sptsv(LAPACK_COL_MAJOR, (lapack_int)n, 1,
		ws.PCR_b.data(), ws.PCR_c.data(), ws.PCR_d.data(), (lapack_int)n);
#else
	info = LAPACKE_dptsv(LAPACK_COL_MAJOR, (lapack_int)n, 1,
		ws.PCR_b.data(), ws.PCR_c.data(), ws.PCR_d.data(), (lapack_int)n);
#endif
	if (info != 0)
		throw std::runtime_error("LAPACKE_?ptsv failed: matrix is not SPD");
	for (size_t k = 0; k < n; ++k) ws.coef.c[k + 1] = ws.PCR_d[k];
	ws.coef.c[0] = ws.coef.c[size - 1] = Real(0);
}

void computeBD(
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	SplineWorkspace& ws
) {
	const size_t size = x.size();
	for (size_t i = 1; i < size; ++i) {
		Real h = x[i] - x[i - 1];
		ws.coef.d[i] = (ws.coef.c[i] - ws.coef.c[i - 1]) / h;
		ws.coef.b[i] = (h * ws.coef.c[i] / Real(2)) 
			- (h * h * ws.coef.d[i] / Real(6))
			+ (y[i] - y[i - 1]) / h;
	}
}

//Вычисление коэффициентов сплайна
const splineCoeff& createSpline(
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	SplineWorkspace& ws
) {
	const size_t size = x.size();
	ws.resize(size);
#if SPLINE_METHOD == 0
	sweepMethod(x, y, ws);
#elif SPLINE_METHOD == 1
	cyclicReductionMethod(x, y, ws);
#elif SPLINE_METHOD == 2
	sweepBlockThomas(x, y, ws);
#elif SPLINE_METHOD == 3
	sweepMethodMKL(x, y, ws);
#endif
	computeBD(x, y, ws);
	return ws.coef;
}

//Полный цикл вычисления
const splineCoeff& calculateLoop(
	std::vector<Real>& x,
	std::vector<Real>& y,
	SplineWorkspace& ws
) {
	prepareCoord(x, y);
	return createSpline(x, y, ws);
}

//Нахождение интервала
int findInterval(const std::vector<Real>& x, Real xVal) {
	const size_t size = x.size();
	int left = 0, right = size - 1;
	while (left < right - 1) {
		int mid = left + (right - left) / 2;
		if (x[mid] <= xVal) left = mid;
		else right = mid;
	}
	return right;
}

//Вычисление в точке
Real evaluateSpline(
	const splineCoeff& coef,
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	Real xVal
) {
	if (xVal < x.front() || xVal > x.back())
		throw std::out_of_range("Point lies outside the interpolation area");
	int interval = findInterval(x, xVal);
	Real diff = xVal - x[interval];
	return y[interval]
		+ coef.b[interval] * diff
		+ (coef.c[interval] / Real(2)) * diff * diff
		+ (coef.d[interval] / Real(6)) * diff * diff * diff;
}

//Графическое представление сплайна
void exportSplineToCSV(
	const splineCoeff& coef,
	const std::vector<Real>& x,
	const std::vector<Real>& y,
	int numPoints
) {
	if (x.size() < 2)
		throw std::invalid_argument("At least 2 nodes required");
	if (numPoints < 2) numPoints = 2;

	Real step = (x.back() - x.front()) / Real(numPoints - 1);
	std::ofstream file("printSpline.csv");
	if (!file.is_open()) return;

	file << "x;y\n";
	for (int i = 0; i < numPoints; ++i) {
		Real xVal = x.front() + Real(i) * step;
		Real yVal = evaluateSpline(coef, x, y, xVal);
		file << xVal << ";" << yVal << "\n";
	}
	file.close();
}