#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <gsl/gsl_chebyshev.h>
#include <gsl/gsl_vector.h>
#include "integral.h"
#include "root_solver.h"
#include "grid.h"
#include "series_expansion.h"
#include "solving_integral_equations.h"

using namespace std;


int gsl_vector_size(const gsl_vector * x)
{
    int size = x->size;
    return size;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


IntegralEquationWithOneFunctionExpansion::IntegralEquationWithOneFunctionExpansion(void* auxiliar)
{
	function = ((class IntegralEquationWithOneFunctionExpansion *)(auxiliar))->function;
	parameters = ((class IntegralEquationWithOneFunctionExpansion *)(auxiliar))->parameters;
}


int solveIntegralEquationWithOneFunction(const gsl_vector *X, void *parameters, gsl_vector *F)
{
	const int N = gsl_vector_size(X);

	//create vectors for N-coefficients/variables and N-function evaluations
	vector<double> coeff(N, 0.0);
	vector<double> eq(N, 0.0);

	for (int i = 0; i < N; ++i){ coeff[i] = gsl_vector_get(X,i); }

	//get parameters: xmin and xmax used in the discretization and integral equation
	double xMin = ((struct solveIntegralEquationWithOneFunctionParameters *)(parameters))->xMin;
	double xMax = ((struct solveIntegralEquationWithOneFunctionParameters *)(parameters))->xMax;
	IntegralEquationWithOneFunctionExpansion equation = ((struct solveIntegralEquationWithOneFunctionParameters *)(parameters))->integralEquation;
	
	//create one dimensional grid for collocation method
	OneDimensionalGrid grid(xMin, xMax, N);

	//equations to solve discretized in x
	for (int i = 0; i < N; ++i)
	{	
		double xi = grid.getGridPoint(i);
		eq[i] = equation.evaluate(xi, coeff);
	}
	
	for (int i = 0; i < N; ++i){ gsl_vector_set(F,i,eq[i]); }

	return GSL_SUCCESS;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////


int solveIntegralEquationWith1SeriesExpansion1D(const gsl_vector *X, void *parameters, gsl_vector *F)
{
	//get parameters
	double xMin = ((struct solveIntegralEquationWith1SeriesExpansion1DParameters *)(parameters))->xMin;
	double xMax = ((struct solveIntegralEquationWith1SeriesExpansion1DParameters *)(parameters))->xMax;
	IntegralEquationWith1SeriesExpansion1D equation = ((struct solveIntegralEquationWith1SeriesExpansion1DParameters *)(parameters))->integralEquation;
	

	const int N = gsl_vector_size(X);

	//create vectors for N-coefficients/variables and N-function evaluations
	vector<double> coeff(N, 0.0);
	vector<double> eq(N, 0.0);

	for (int i = 0; i < N; ++i){ coeff[i] = gsl_vector_get(X,i); }

	
	ChebyshevPolynomialsFirstKind seriesSolution(coeff);


	//create one dimensional grid for collocation method
	OneDimensionalGrid grid(xMin, xMax, N);

	//equations to solve discretized in x
	for (int i = 0; i < N; ++i)
	{	
		double xi = grid.getGridPoint(i);
		eq[i] = equation.evaluate(xi, seriesSolution);
	}
	
	for (int i = 0; i < N; ++i){ gsl_vector_set(F,i,eq[i]); }

	return GSL_SUCCESS;
}






