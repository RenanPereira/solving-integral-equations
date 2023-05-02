//Renan Câmara Pereira 2022

#include <cmath>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <tuple>
#include <omp.h>
#include <algorithm>
#include <gsl/gsl_chebyshev.h>
#include "root_solver.h"
#include "integral.h"
#include "grid.h"
#include "series_expansion.h"
#include "solving_integral_equations.h"
#include "integral_equations_examples.h"

using namespace std;

double exampleCPV(double x, void *parameters)
{   	
	double sing = 1;

	double numerator = x*(x-sing);

	double denominator = -1.0 + x - pow(x,2) + pow(x,3);

	if (x==sing)
	{
		return 0.0;
	}

	return numerator/denominator;
}

int main(void)
{

	double integral = 0.0;//integrate_QAGS_PRO("exampleCPV", 0.5, 4, NULL, &exampleCPV, 2000, 1E-8, 1E-8);
	double integralCPV = integrate_QAWC_PRO("exampleCPV", 0.0, 4.0, 1.0, NULL, &exampleCPV, 2000, 1E-8, 1E-8);

	//vector<double> sing = {1.0};
	//double integralQAGP =  integrate_QAGP(0.5, sing, 4.0, NULL, &exampleCPV, 1E-8);

	cout << "result: " << integral << "\n";
	cout << "resultCPV: " << integralCPV << "\n";


/*
	//START COUNTING TIME
    double start_s = omp_get_wtime();

	//STOP CLOCK AND PRINT RUN TIME
    double stop_s = omp_get_wtime();
    double run_time = (stop_s-start_s);
    std::cout << "Run Time: " << run_time << std::endl;
*/



/*
	vector<double> test(8, 1.0);

	//build integral equation with one function expansion
	IntegralEquationExampleParameters exampleParams;
	exampleParams.integrationPrecision = 1E-9;
	exampleParams.lowerIntegrationBound = 0.0;
	exampleParams.upperIntegrationBound = 1.0;

	IntegralEquationWithOneFunctionExpansion equationToSolve(&integralEquationExample1, &exampleParams);
	cout << equationToSolve.evaluate(0.5, test) << "\n";



	IntegralEquationExampleSEParameters exampleParams2;
	exampleParams2.integrationPrecision = 1E-9;
	exampleParams2.lowerIntegrationBound = 0.0;
	exampleParams2.upperIntegrationBound = 1.0;

	IntegralEquationWith1SeriesExpansion1D equationToSolve2(&integralEquationExample1SE, &exampleParams2);
	ChebyshevPolynomialsFirstKind f(test);
	cout << equationToSolve2.evaluate(0.5, f) << "\n";
*/




/////////////////////////////
/*
	//build integral equation with one function expansion
	IntegralEquationExampleParameters exampleParams;
	exampleParams.integrationPrecision = 1E-9;
	exampleParams.lowerIntegrationBound = 0.0;
	exampleParams.upperIntegrationBound = 1.0;
	IntegralEquationWithOneFunctionExpansion equationToSolve(&integralEquationExample4CPFK, &exampleParams);


	solveIntegralEquationWithOneFunctionParameters params;
	params.xMin = 0.0;
	params.xMax = 1.0;
	params.integralEquation = equationToSolve;


	const int dim = 10;
	vector<double> guesses(dim, 0.0);
	guesses[0] = 2.0;
	find_root(dim, 1E-7, &guesses[0], &params, &solveIntegralEquationWithOneFunction, 2);

	for (int i = 0; i < dim; ++i)
	{
		cout << guesses[i] << "\n";
	}
	cout << "\n";




	ChebyshevPolynomialsFirstKind f(guesses);

	int N = 20;
	OneDimensionalGrid grid(params.xMin, params.xMax, N);
	for (int i = 0; i < N; ++i)
	{	
		double x = grid.getGridPoint(i);
		cout << x << "\t" << equationToSolve.evaluate(x, guesses) << "\t" << f.evaluate(x) - integralEquationExample4ExactSolution(x) << "\n";
	}

*/	
/////////////////////////////



/*
	//build integral equation with one function expansion
	IntegralEquationExampleSEParameters exampleParams;
	exampleParams.integrationPrecision = 1E-9;
	exampleParams.lowerIntegrationBound = 0.0;
	exampleParams.upperIntegrationBound = 1.0;
	IntegralEquationWith1SeriesExpansion1D equationToSolve(&integralEquationExample1SE, &exampleParams);


	solveIntegralEquationWith1SeriesExpansion1DParameters params;
	params.seriesDimension = 15;
	params.xMin = 0.0;
	params.xMax = 1.0;
	params.integralEquation = equationToSolve;

	const int dim = 15;
	vector<double> guesses(dim, 0.0);
	guesses[0] = 2.0;
	find_root(dim, 1E-7, &guesses[0], &params, &solveIntegralEquationWith1SeriesExpansion1D, 2);


	cout << "Coefficients: \n";
	for (int i = 0; i < dim; ++i){ cout << guesses[i] << "\n"; }
	cout << "\n";

	
	ChebyshevPolynomialsFirstKind seriesSolution(guesses);
	int N = dim;
	OneDimensionalGrid grid(params.xMin, params.xMax, N);
	for (int i = 0; i < N; ++i)
	{	
		double x = grid.getGridPoint(i);
		cout << x << "\t" << equationToSolve.evaluate(x, seriesSolution) << "\t" << seriesSolution.evaluate(x) - integralEquationExample1ExactSolution(x) << "\n";
	}
*/

	return 0;
}



