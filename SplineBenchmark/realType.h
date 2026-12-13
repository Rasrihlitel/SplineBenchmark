#pragma once
#ifndef REALTYPE_H
#define REALTYPE_H

//Выбор типа данных
#define USE_FLOAT

#ifdef USE_FLOAT
	using Real = float;
	constexpr Real TEST_EPS = 1e-3f;
	constexpr int  PRINT_PREC = 4;
#else
	using Real = double;
	constexpr Real TEST_EPS = 1e-10;
	constexpr int  PRINT_PREC = 10;
#endif

//Выбор метода
#ifndef SPLINE_METHOD
#define SPLINE_METHOD 0   //0 = Thomas, 1 = PCR, 2 = BlockThomas, 3 = ThomasMKL
#endif

#endif //REALTYPE_H